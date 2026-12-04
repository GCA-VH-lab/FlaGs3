import hashlib
import os
import shutil
import time
from pathlib import Path
from typing import Optional

DEPTH = "#hits"
SUFFIX = ".tsv"


def database_files(database: str) -> list[Path]:
	base = Path(database)
	if not base.parent.is_dir() or str(base.parent) == ".":
		return []
	names = (base.name + ".pal", base.name + ".pin")
	found = [p for p in base.parent.iterdir() if p.name in names or (p.name.startswith(base.name + ".") and p.name.endswith(".pin"))]
	return sorted(found)


def stamp(database: str) -> Optional[str]:
	files = database_files(database)
	if not files:
		return None
	lines = []
	for path in files:
		stat = path.stat()
		lines.append("{}\t{}\t{}".format(path.name, stat.st_size, int(stat.st_mtime)))
	return hashlib.sha256("\n".join(lines).encode()).hexdigest()[:12]


class BlastCache:
	def __init__(self, root: Path, database: str, settings: list[str]):
		self.settings = settings
		self.version = stamp(database)
		slot = hashlib.sha256(os.path.abspath(database).encode()).hexdigest()[:12]
		self.slot = Path(root) / slot
		self.directory = self.slot / (self.version or "")
		self.group = hashlib.sha256("\n".join([slot, self.version or ""] + settings).encode()).hexdigest()[:16]

	@property
	def usable(self) -> bool:
		return self.version is not None

	def key(self, sequence: str) -> str:
		text = "\n".join(["".join(sequence.split()).upper()] + self.settings)
		return hashlib.sha256(text.encode()).hexdigest()

	def path(self, sequence: str) -> Path:
		return self.directory / (self.key(sequence) + SUFFIX)

	def get(self, sequence: str, depth: int) -> Optional[list[tuple[str, float, float, str]]]:
		if not self.usable:
			return None
		path = self.path(sequence)
		try:
			lines = path.read_text().splitlines()
		except OSError:
			return None
		if not lines or not lines[0].startswith(DEPTH + "\t"):
			return None
		try:
			stored = int(lines[0].split("\t")[1])
			rows = [(a, float(e), float(b), d) for a, e, b, d in (line.split("\t") for line in lines[1:])]
		except ValueError:
			return None
		if stored < depth:
			return None
		self._touch(path)
		return cut(rows, depth)

	def put(self, sequence: str, depth: int, rows: list[tuple[str, float, float, str]]) -> None:
		if not self.usable:
			return
		self._retire()
		self.directory.mkdir(parents=True, exist_ok=True)
		path = self.path(sequence)
		scratch = path.with_name("{}.{}.tmp".format(path.name, os.getpid()))
		body = ["{}\t{}".format(DEPTH, depth)] + ["{}\t{!r}\t{!r}\t{}".format(a, e, b, d.replace("\t", " ")) for a, e, b, d in rows]
		scratch.write_text("\n".join(body) + "\n")
		os.replace(scratch, path)

	def _retire(self) -> None:
		if not self.slot.is_dir():
			return
		for other in self.slot.iterdir():
			if other.is_dir() and other.name != self.version:
				shutil.rmtree(other, ignore_errors=True)

	@staticmethod
	def _touch(path: Path) -> None:
		try:
			os.utime(path, (time.time(), path.stat().st_mtime))
		except OSError:
			pass


def cut(rows: list, depth: int) -> list:
	subjects: list[str] = []
	kept = []
	for row in rows:
		if row[0] not in subjects:
			if len(subjects) == depth:
				break
			subjects.append(row[0])
		kept.append(row)
	return kept


def entries(root: Path) -> list[Path]:
	root = Path(root)
	return sorted(root.glob("*/*/*" + SUFFIX)) if root.is_dir() else []
