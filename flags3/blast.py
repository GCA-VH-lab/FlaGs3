import fcntl
import os
import re
import subprocess
import time
from contextlib import contextmanager
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path
from typing import Optional
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio import Entrez, SeqIO

from flags3 import blastcache
from flags3.blastcache import BlastCache
from flags3.log import debug, note, record_command
from flags3.slots import Ticket
from flags3.tools import Tool, brief

ACCESSION = re.compile(r"^[ANYXW]P_\d+(\.\d+)?$", re.I)
INSDC = re.compile(r"^[A-Z]{3}\d{5,7}(\.\d+)?$")
RESIDUES = set("ACDEFGHIKLMNPQRSTVWYBZXUO*-")
TAXIDS = re.compile(r"^\d+(,\d+)*$")
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
POLL_SECONDS = 60
QUERY_COLUMN = "qseqid"
TASK_OPTION = "-task"
COMBINED_TASKS = ("blastp-fast",)
COMBINED_LIMIT = 50
REQUEST = ".request"
SERVING = ".serving"
GATE = "gate.lock"
POLL_SECONDS = 0.1
TAXONOMY_FILE = "taxonomy4blast.sqlite3"
NO_TAXONOMY = "requires additional data files"
DB_ALIASES = {
	"remote": {"refseq_select": "refseq_select_prot", "refseq_protein": "refseq_protein", "genbank": "nr", "nr": "nr", "swissprot": "swissprot"},
	"local": {"refseq_select": "refseq_select_protein", "refseq_protein": "refseq_protein", "genbank": "nr", "nr": "nr", "swissprot": "swissprot"},
}
LARGE_DATABASE_BYTES = 50 * 10 ** 9
SEQUENCES = ".psq"


def database_bytes(database: str) -> int:
	base = Path(DB_ALIASES["local"].get(database, database))
	if str(base.parent) != ".":
		folders = [base.parent]
	else:
		folders = [Path(folder) for folder in os.environ.get("BLASTDB", "").split(os.pathsep) if folder]
	total = 0
	for folder in folders:
		if folder.is_dir():
			total += sum(path.stat().st_size for path in folder.iterdir()
				if path.name == base.name + SEQUENCES or (path.name.startswith(base.name + ".") and path.name.endswith(SEQUENCES)))
	return total


def large(database: str) -> bool:
	return database_bytes(database) > LARGE_DATABASE_BYTES


class BlastError(RuntimeError):
	pass


@dataclass(frozen=True)
class Query:
	name: str
	sequence: str
	accession: Optional[str]

	@property
	def label(self) -> str:
		return self.accession or self.name


@dataclass(frozen=True)
class BlastHit:
	accession: str
	evalue: float
	bitscore: float
	description: str


def parse_query(lines, source: str) -> Query:
	lines = [ln.strip() for ln in lines if ln.strip()]
	if not lines:
		raise BlastError("{} is empty".format(source))
	if len(lines) == 1 and not lines[0].startswith(">"):
		token = lines[0].split()[0]
		if ACCESSION.match(token) or INSDC.match(token):
			return Query(token, "", token)
	name = "query"
	if lines[0].startswith(">"):
		name = lines[0][1:].split()[0] or "query"
		lines = lines[1:]
	sequence = "".join(lines).replace(" ", "").upper()
	if not sequence:
		raise BlastError("{} has a FASTA header but no sequence".format(source))
	bad = sorted(set(sequence) - RESIDUES)
	if bad:
		raise BlastError("{} is neither a protein accession nor a protein sequence (unexpected: {})".format(source, " ".join(bad)))
	return Query(name, sequence, None)


def parse_taxids(text: str) -> list[str]:
	cleaned = "".join(text.split())
	if not cleaned:
		return []
	if not TAXIDS.match(cleaned):
		raise BlastError("--blast_exclude takes NCBI taxonomy ids separated by commas, such as 2759; got {!r}".format(text))
	return cleaned.split(",")


def accession_in(*texts) -> Optional[str]:
	for token in re.split(r"[|\s]+", " ".join(t or "" for t in texts)):
		if ACCESSION.match(token) or INSDC.match(token):
			return token
	return None


def fetch_sequence(accession: str) -> str:
	handle = Entrez.efetch(db="protein", id=accession, rettype="fasta", retmode="text")
	try:
		return str(SeqIO.read(handle, "fasta").seq)
	finally:
		handle.close()


def _info(text: str, key: str) -> Optional[str]:
	match = re.search(r"^\s*{}\s*=\s*(\S+)".format(key), text, re.M)
	return match.group(1) if match else None


def _human(seconds: float) -> str:
	seconds = int(seconds)
	return "{}s".format(seconds) if seconds < 60 else "{}m{:02d}s".format(seconds // 60, seconds % 60)


class RemoteBlast:
	batched = False

	def __init__(self, database: str, evalue: float, max_hits: int, email: str, max_wait: float, report=print):
		self.database = DB_ALIASES["remote"].get(database, database)
		self.evalue = evalue
		self.max_hits = max_hits
		self.email = email
		self.max_wait = max_wait
		self.report = report

	def search(self, fasta: str) -> list[BlastHit]:
		import Bio.Blast as Blast
		rid, rtoe = self._submit(fasta)
		self.report("NCBI job {}{}; follow it at {}?CMD=Get&RID={}".format(
			rid, ", NCBI estimates {}".format(_human(rtoe)) if rtoe else "", BLAST_URL, rid))
		stream = self._collect(rid, rtoe)
		if not stream.getvalue():
			return []
		record = Blast.read(stream)
		hits = []
		for hit in record:
			accession = accession_in(hit.target.id, hit.target.description)
			if not accession:
				continue
			hsp = hit[0] if len(hit) else None
			hits.append(BlastHit(accession, float(hsp.annotations.get("evalue", 0.0)) if hsp else 0.0,
				float(hsp.annotations.get("bit score", 0.0)) if hsp else 0.0, (hit.target.description or "").strip()))
		return hits

	def _post(self, params: dict):
		if self.email:
			params.setdefault("email", self.email)
		params.setdefault("tool", "flags3")
		request = Request(BLAST_URL, data=urlencode(params).encode(), headers={"User-Agent": "flags3"})
		return urlopen(request, timeout=120)

	def _submit(self, fasta: str) -> tuple[str, float]:
		params = {"CMD": "Put", "PROGRAM": "blastp", "DATABASE": self.database, "QUERY": fasta,
			"EXPECT": str(self.evalue), "HITLIST_SIZE": str(self.max_hits)}
		with self._post(params) as response:
			text = response.read().decode("utf-8", errors="replace")
		rid = _info(text, "RID")
		if not rid:
			raise BlastError("NCBI did not return a job id; the database name {!r} may be unknown to QBLAST".format(self.database))
		try:
			rtoe = float(_info(text, "RTOE") or 0)
		except ValueError:
			rtoe = 0.0
		return rid, rtoe

	def _collect(self, rid: str, rtoe: float) -> BytesIO:
		started = time.time()
		time.sleep(min(max(rtoe, 5), POLL_SECONDS))
		while True:
			with self._post({"CMD": "Get", "RID": rid, "FORMAT_OBJECT": "SearchInfo"}) as response:
				text = response.read().decode("utf-8", errors="replace")
			status = _info(text, "Status") or "UNKNOWN"
			waited = time.time() - started
			debug("blast: {} status={} after {}".format(rid, status, _human(waited)))
			if status == "READY":
				if _info(text, "ThereAreHits") == "no":
					return BytesIO(b"")
				break
			if status == "FAILED":
				raise BlastError("NCBI reports job {} failed; see {}?CMD=Get&RID={}".format(rid, BLAST_URL, rid))
			if status == "UNKNOWN":
				raise BlastError("NCBI no longer knows job {}; it expired or was rejected".format(rid))
			if waited > self.max_wait:
				raise BlastError("still queued at NCBI after {}; the job may yet finish at {}?CMD=Get&RID={}".format(_human(waited), BLAST_URL, rid))
			self.report("still waiting on NCBI, {} elapsed".format(_human(waited)))
			time.sleep(POLL_SECONDS)
		with self._post({"CMD": "Get", "RID": rid, "FORMAT_TYPE": "XML"}) as response:
			return BytesIO(response.read())


class Waiting:
	def __init__(self, directory: Path):
		self.directory = Path(directory)

	def post(self, depth: int, sequences: list[str]) -> Ticket:
		return Ticket(self.directory, REQUEST, "\n".join([str(depth)] + sequences) + "\n")

	def requests(self) -> list[tuple[int, list[str]]]:
		found = []
		for path in Ticket.live(self.directory, REQUEST):
			try:
				lines = path.read_text().split()
				found.append((int(lines[0]), lines[1:]))
			except (OSError, ValueError, IndexError):
				continue
		return found

	def serve(self, keys: list[str]) -> Ticket:
		return Ticket(self.directory, SERVING, "\n".join(keys) + "\n")

	@contextmanager
	def gate(self):
		self.directory.mkdir(parents=True, exist_ok=True)
		descriptor = os.open(self.directory / GATE, os.O_CREAT | os.O_RDWR, 0o666)
		try:
			fcntl.flock(descriptor, fcntl.LOCK_EX)
			yield
		finally:
			os.close(descriptor)

	def served(self) -> set[str]:
		keys: set[str] = set()
		for path in Ticket.live(self.directory, SERVING):
			try:
				keys.update(path.read_text().split())
			except OSError:
				continue
		return keys


class Claim:
	def __init__(self, searcher: "LocalBlast", sequences: list[str]):
		self.searcher = searcher
		self.sequences = sequences
		self.request = None

	def settled(self) -> bool:
		return not self.searcher.missing(self.sequences)

	def parked(self) -> bool:
		return self.searcher.awaited(self.sequences)

	def wait(self) -> None:
		self.request = self.searcher.announce(self.sequences)

	def close(self) -> None:
		if self.request is not None:
			self.request.drop()
			self.request = None


class LocalBlast:
	def __init__(self, tool: Tool, database: str, evalue: float, max_hits: int, threads: int, work: Path,
			exclude: Optional[list[str]] = None, cache_root: Optional[Path] = None, task: str = "",
			waiting_root: Optional[Path] = None):
		if task and TASK_OPTION in tool.command.split():
			raise BlastError("the blastp row of the tools table already sets {}; drop it there or leave out -bt".format(TASK_OPTION))
		self.tool = tool
		self.database = DB_ALIASES["local"].get(database, database)
		self.evalue = evalue
		self.max_hits = max_hits
		self.threads = threads
		self.work = work
		self.exclude = exclude or []
		self.task = task
		self.cache = None
		if cache_root is not None:
			self.cache = BlastCache(cache_root, self.database, [tool.command, repr(float(evalue)), ",".join(sorted(self.exclude)), task])
		self.waiting = None
		if waiting_root is not None and self.cached and self.batched and task in COMBINED_TASKS:
			self.waiting = Waiting(Path(waiting_root) / self.cache.group)

	@property
	def cached(self) -> bool:
		return self.cache is not None and self.cache.usable

	def missing(self, sequences: list[str]) -> list[str]:
		return [sequence for sequence in dict.fromkeys(sequences) if self._stored(sequence) is None]

	def announce(self, sequences: list[str]) -> Optional[Ticket]:
		wanted = self.missing(sequences) if self.waiting else []
		return self.waiting.post(self.max_hits, wanted) if wanted else None

	def awaited(self, sequences: list[str]) -> bool:
		if not self.waiting:
			return False
		wanted = self.missing(sequences)
		return bool(wanted) and {self.cache.key(sequence) for sequence in wanted} <= self.waiting.served()

	def _others(self, own: list[str], served: set[str]) -> tuple[list[str], int]:
		taken = {self.cache.key(sequence) for sequence in own} | served
		extras: list[str] = []
		depth = self.max_hits
		for wanted, sequences in self.waiting.requests():
			for sequence in sequences:
				if len(own) + len(extras) >= COMBINED_LIMIT:
					return extras, depth
				key = self.cache.key(sequence)
				if key in taken or self.cache.get(sequence, wanted) is not None:
					continue
				taken.add(key)
				extras.append(sequence)
				depth = max(depth, wanted)
		return extras, depth

	@property
	def batched(self) -> bool:
		return QUERY_COLUMN in self.tool.command

	def search(self, fasta: str) -> list[BlastHit]:
		sequence = "".join(line.strip() for line in fasta.splitlines() if not line.startswith(">"))
		stored = self._stored(sequence)
		if stored is not None:
			note("BlastP: these hits come from the cache of earlier searches")
			return stored
		if self.waiting:
			return self.search_batch([sequence])[0]
		hits = [hit for _, hit in self._run(fasta)]
		self._store(sequence, hits)
		return hits

	def search_batch(self, sequences: list[str]) -> list[list[BlastHit]]:
		results = [self._stored(sequence) for sequence in sequences]
		missing = [i for i, hits in enumerate(results) if hits is None]
		if len(missing) < len(sequences):
			note("BlastP: hits for {} of {} queries come from the cache of earlier searches".format(
				len(sequences) - len(missing), len(sequences)))
		if not missing:
			return results
		if self.waiting:
			return self._combined(sequences, results, missing)
		names = {"q{}".format(n + 1): i for n, i in enumerate(missing)}
		for i in missing:
			results[i] = []
		for name, hit in self._run("".join(">{}\n{}\n".format(name, sequences[i]) for name, i in names.items())):
			if name in names:
				results[names[name]].append(hit)
		for i in missing:
			self._store(sequences[i], results[i])
		return results

	def _combined(self, sequences: list[str], results: list, missing: list[int]) -> list[list[BlastHit]]:
		with self.waiting.gate():
			served = self.waiting.served()
			mine = [i for i in missing if self.cache.key(sequences[i]) not in served]
			extras, depth = self._others([sequences[i] for i in mine], served)
			keys = [self.cache.key(sequences[i]) for i in mine] + [self.cache.key(sequence) for sequence in extras]
			serving = self.waiting.serve(keys) if keys else None
		try:
			if keys:
				names = {"q{}".format(n + 1): i for n, i in enumerate(mine)}
				others = {"x{}".format(n + 1): sequence for n, sequence in enumerate(extras)}
				found: dict[str, list[BlastHit]] = {name: [] for name in list(names) + list(others)}
				if extras:
					note("BlastP: {} proteins of other waiting runs are searched in the same pass".format(len(extras)))
				fasta = "".join(">{}\n{}\n".format(name, sequences[i]) for name, i in names.items())
				fasta += "".join(">{}\n{}\n".format(name, sequence) for name, sequence in others.items())
				for name, hit in self._run(fasta, depth):
					if name in found:
						found[name].append(hit)
				for name, i in names.items():
					self._store(sequences[i], found[name], depth)
					results[i] = [BlastHit(*row) for row in blastcache.cut(
						[(h.accession, h.evalue, h.bitscore, h.description) for h in found[name]], self.max_hits)]
				for name, sequence in others.items():
					self._store(sequence, found[name], depth)
		finally:
			if serving:
				serving.drop()
		late = [i for i in missing if i not in mine]
		while late:
			for i in list(late):
				results[i] = self._stored(sequences[i])
				if results[i] is not None:
					late.remove(i)
			if late and not {self.cache.key(sequences[i]) for i in late} <= self.waiting.served():
				return self.search_batch(sequences)
			if late:
				time.sleep(POLL_SECONDS)
		return results

	def _stored(self, sequence: str) -> Optional[list[BlastHit]]:
		rows = self.cache.get(sequence, self.max_hits) if self.cache else None
		return None if rows is None else [BlastHit(*row) for row in rows]

	def _store(self, sequence: str, hits: list[BlastHit], depth: int = 0) -> None:
		if self.cache:
			self.cache.put(sequence, depth or self.max_hits, [(h.accession, h.evalue, h.bitscore, h.description) for h in hits])

	def _environment(self) -> dict:
		env = self.tool.environment() or dict(os.environ)
		directory = os.path.dirname(self.database)
		if directory:
			known = [p for p in env.get("BLASTDB", "").split(os.pathsep) if p]
			env["BLASTDB"] = os.pathsep.join([os.path.abspath(directory)] + known)
		return env

	def _run(self, fasta: str, depth: int = 0) -> list[tuple[str, BlastHit]]:
		found, where = self.tool.locate()
		if not found:
			raise BlastError("blastp: {}; flags3 install core sets it up".format(where))
		self.work.mkdir(parents=True, exist_ok=True)
		query = self.work / "query.fasta"
		query.write_text(fasta)
		argv = self.tool.argv(db=self.database, evalue=self.evalue, hits=depth or self.max_hits, **{"in": query})
		if self.threads:
			argv += ["-num_threads", str(self.threads)]
		if self.exclude:
			argv += ["-negative_taxids", ",".join(self.exclude)]
		if self.task:
			argv += [TASK_OPTION, self.task]
		debug("blast: " + " ".join(argv))
		done = subprocess.run(argv, capture_output=True, text=True, env=self._environment())
		record_command(argv, done.returncode, stderr=done.stderr)
		if done.returncode != 0:
			raise BlastError("blastp exited {}: {}".format(done.returncode, brief(done.stderr)))
		if self.exclude and NO_TAXONOMY in done.stderr:
			raise BlastError("blastp could not find {} and excluded nothing; put that file, which comes inside NCBI's database archives, "
				"beside the database".format(TAXONOMY_FILE))
		hits = []
		for line in done.stdout.splitlines():
			parts = line.split("\t")
			name = parts.pop(0).strip() if self.batched and parts else ""
			if len(parts) < 3 or not parts[0].strip():
				continue
			try:
				hits.append((name, BlastHit(parts[0].strip(), float(parts[1]), float(parts[2]), parts[3].strip() if len(parts) > 3 else "")))
			except ValueError:
				continue
		return hits


def dedupe(hits: list[BlastHit]) -> list[BlastHit]:
	seen, out = set(), []
	for hit in hits:
		key = hit.accession.split(".")[0]
		if key not in seen:
			seen.add(key)
			out.append(hit)
	return out
