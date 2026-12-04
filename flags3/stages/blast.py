from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from Bio import Entrez

from flags3 import blast, home, ncbi, slots
from flags3.inputs import InputList
from flags3.log import note
from flags3.schema import Row
from flags3.stage import Stage
from flags3.tools import Tools

ACCESSIONS = "accessions.txt"
WAITING = "blast"


@dataclass(frozen=True)
class HitRow(Row):
	FILE: ClassVar[str] = "hits.tsv"
	query: str
	accession: str
	evalue: float
	bitscore: float
	description: str


def queries_of(run, config) -> list[blast.Query]:
	queries = []
	source = config.path("blast_input")
	if source:
		queries.append(blast.parse_query(source.read_text().splitlines(), str(source)))
	inputs = InputList()
	for name in config.text("inputs").split(","):
		if name:
			inputs.read(run.input_dir / name)
	for text, path, line in inputs.blast:
		queries.append(blast.parse_query([text], "line {} of {}".format(line, path)))
	return queries


class Blast(Stage):
	name = "blast"
	prepared = None

	def wanted(self, config) -> bool:
		return bool(config.text("blast_input")) or config.flag("blast_inline")

	def slot_for(self, config):
		if config.text("blast_mode", "remote") != "local":
			return None
		return slots.HEAVY if blast.large(config.text("blast_db", "refseq_select")) else slots.MODERATE

	def claim(self, run, config, out: Path):
		if config.text("blast_mode", "remote") != "local":
			return None
		try:
			queries, sequences, searcher = self._prepared(run, config, out)
		except Exception:
			return None
		return blast.Claim(searcher, sequences) if searcher.cached else None

	def _prepared(self, run, config, out: Path):
		if self.prepared is None:
			self.prepared = self._prepare(run, config, out)
		return self.prepared

	def _prepare(self, run, config, out: Path):
		queries = queries_of(run, config)
		if not queries:
			raise blast.BlastError("no BLAST query: give -bi, or mark a line of the input list with a tab and BLAST")
		if config.integer("blast_hits", 50) < 2:
			raise blast.BlastError("--blast_hits must be at least 2")
		mode = config.text("blast_mode", "remote")
		email = config.text("user_email")
		if mode == "remote" and not email:
			raise blast.BlastError("remote BLAST needs -u/--user_email")
		if mode == "remote" and blast.parse_taxids(config.text("blast_exclude")):
			raise blast.BlastError("-bx/--blast_exclude works on a local database; add -bm local and -bd")
		if mode == "remote" and config.text("blast_task"):
			raise blast.BlastError("-bt/--blast_task works on a local database; add -bm local and -bd")
		Entrez.email = email
		Entrez.tool = "flags3"
		if ncbi.api_key(config):
			Entrez.api_key = ncbi.api_key(config)
		searcher = self._searcher(mode, config, out)
		sequences = [query.sequence or blast.fetch_sequence(query.accession) for query in queries]
		return queries, sequences, searcher

	def run(self, run, config, out: Path) -> None:
		queries, sequences, searcher = self._prepared(run, config, out)
		mode = config.text("blast_mode", "remote")
		if mode == "local":
			searcher.threads = config.workers()
		database = config.text("blast_db", "refseq_select")
		if searcher.batched and len(queries) > 1:
			note("BlastP ({}) for {} queries in one search against {}".format(mode, len(queries), database))
			found = searcher.search_batch(sequences)
		else:
			found = []
			for query, sequence in zip(queries, sequences):
				note("BlastP ({}) for {} against {}".format(mode, query.label, database))
				if mode == "remote":
					print(">> waiting on NCBI's queue; this often takes several minutes.", flush=True)
				found.append(searcher.search(">{}\n{}\n".format(query.name, sequence)))
		rows, accessions, seen = [], [], set()
		for query, raw in zip(queries, found):
			hits = blast.dedupe(raw)
			if not hits:
				print("Warning: BlastP returned no hits for {}. Try a larger --blast_evalue or a fuller --blast_db.".format(query.label))
			for hit in hits:
				rows.append(HitRow(query.label, hit.accession, hit.evalue, hit.bitscore, hit.description or "-"))
				key = hit.accession.split(".")[0]
				if key not in seen:
					seen.add(key)
					accessions.append(hit.accession)
			note("BlastP: {} hits for {}".format(len(hits), query.label))
		HitRow.write(out / HitRow.FILE, rows)
		with open(out / ACCESSIONS, "w") as handle:
			handle.write("# BlastP hits from {}\n# Reuse with -i to repeat the run without searching again.\n".format(
				", ".join(q.label for q in queries)))
			for accession in accessions:
				handle.write(accession + "\n")
		if not accessions:
			raise blast.BlastError("BlastP returned no hits for any query")

	@staticmethod
	def _searcher(mode: str, config, out: Path):
		database = config.text("blast_db", "refseq_select")
		evalue = config.number("blast_evalue", 1e-5)
		hits = config.integer("blast_hits", 50)
		if mode == "local":
			tools = Tools.load(config.tools_table())
			shared = slots.Slots.from_environment()
			return blast.LocalBlast(tools["blastp"], database, evalue, hits, config.workers(), out / "raw",
				blast.parse_taxids(config.text("blast_exclude")), None if config.flag("no_cache") else home.BLAST_CACHE,
				config.text("blast_task"), shared.directory / WAITING if shared else None)
		return blast.RemoteBlast(database, evalue, hits, config.text("user_email"),
			config.number("blast_wait", 60) * 60, report=lambda m: print(">> " + m, flush=True))
