import fcntl
import os
import time
from pathlib import Path
from typing import Callable, Optional

ENV = "FLAGS3_SLOTS"
TABLE = "slots.tsv"
HEAVY = "heavy"
LIGHT = "light"
NETWORK = "network"
DEFAULTS = {HEAVY: (1, 6), LIGHT: (2, 1), NETWORK: (3, 0)}
BORROWS = {LIGHT: (HEAVY,)}
POLL_SECONDS = 0.1
MAX_BACKLOG_SECONDS = 5.0


class SlotError(Exception):
	pass


class Held:
	def __init__(self, descriptor: int, kind: str, cores: int, waited: float):
		self.descriptor = descriptor
		self.kind = kind
		self.cores = cores
		self.waited = waited

	def release(self) -> None:
		if self.descriptor is not None:
			os.close(self.descriptor)
			self.descriptor = None


class Slots:
	def __init__(self, directory: Path):
		self.directory = Path(directory)
		self.directory.mkdir(parents=True, exist_ok=True)
		self.kinds = dict(DEFAULTS)
		table = self.directory / TABLE
		if table.is_file():
			self._read(table)

	@classmethod
	def from_environment(cls) -> Optional["Slots"]:
		directory = os.environ.get(ENV)
		return cls(Path(directory)) if directory else None

	def _read(self, table: Path) -> None:
		for line in table.read_text().splitlines():
			parts = line.split("\t")
			if not line.strip() or line.startswith("#"):
				continue
			try:
				kind, count, cores = parts[0].strip(), int(parts[1]), int(parts[2])
			except (IndexError, ValueError):
				raise SlotError("{}: expected kind, slots and cores separated by tabs, got {!r}".format(table, line))
			if kind not in DEFAULTS or count < 1 or cores < 0:
				raise SlotError("{}: {!r} is not a slot kind with at least one slot".format(table, line))
			self.kinds[kind] = (count, cores)

	def candidates(self, kind: str) -> list[tuple[Path, str, int]]:
		if kind not in self.kinds:
			raise SlotError("unknown slot kind {!r}".format(kind))
		found = []
		for name in (kind,) + BORROWS.get(kind, ()):
			count, cores = self.kinds[name]
			found += [(self.directory / "{}.{}.lock".format(name, n), name, cores) for n in range(count)]
		return found

	def take(self, kind: str, on_wait: Optional[Callable[[], None]] = None) -> Held:
		candidates = self.candidates(kind)
		started = time.perf_counter()
		told = False
		while True:
			for path, name, cores in candidates:
				descriptor = os.open(path, os.O_CREAT | os.O_RDWR, 0o666)
				try:
					fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
				except OSError:
					os.close(descriptor)
					continue
				return Held(descriptor, name, cores, time.perf_counter() - started if told else 0.0)
			if not told:
				told = True
				if on_wait:
					on_wait()
			time.sleep(POLL_SECONDS)

	def pace_file(self, name: str) -> Path:
		return self.directory / "pace.{}".format(name)


class SharedRateLimiter:
	def __init__(self, rate: float, path: Path):
		self.min_interval = 1.0 / rate if rate > 0 else 0.0
		self.path = path

	def wait(self) -> None:
		if self.min_interval <= 0:
			return
		descriptor = os.open(self.path, os.O_CREAT | os.O_RDWR, 0o666)
		try:
			fcntl.flock(descriptor, fcntl.LOCK_EX)
			raw = os.read(descriptor, 64).decode() or "0"
			now = time.time()
			try:
				booked = float(raw)
			except ValueError:
				booked = 0.0
			start = max(now, min(booked, now + MAX_BACKLOG_SECONDS))
			os.lseek(descriptor, 0, os.SEEK_SET)
			os.ftruncate(descriptor, 0)
			os.write(descriptor, repr(start + self.min_interval).encode())
		finally:
			os.close(descriptor)
		if start > now:
			time.sleep(start - now)
