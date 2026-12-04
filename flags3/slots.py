import fcntl
import os
import threading
import time
from pathlib import Path
from typing import Callable, Optional

ENV = "FLAGS3_SLOTS"
TABLE = "slots.tsv"
QUEUE = "queue"
TICKET = ".ticket"
HEAVY = "heavy"
MODERATE = "moderate"
LIGHT = "light"
NETWORK = "network"
DEFAULTS = {HEAVY: (1, 4), MODERATE: (2, 4), LIGHT: (2, 4), NETWORK: (3, 0)}
BORROWS = {LIGHT: (MODERATE,)}
POLL_SECONDS = 0.1
GRACE_LOOKS = 1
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


class Ticket:
	def __init__(self, directory: Path, suffix: str = TICKET, text: str = ""):
		directory.mkdir(parents=True, exist_ok=True)
		name = "{:020d}.{}.{}".format(time.time_ns(), os.getpid(), threading.get_ident())
		draft = directory / (name + ".new")
		self.path = directory / (name + suffix)
		self.descriptor = os.open(draft, os.O_CREAT | os.O_RDWR, 0o666)
		fcntl.flock(self.descriptor, fcntl.LOCK_EX)
		if text:
			os.write(self.descriptor, text.encode())
		os.rename(draft, self.path)

	def first(self) -> bool:
		return not Ticket.waiting(self.path.parent, self.path.name)

	def drop(self) -> None:
		if self.descriptor is not None:
			try:
				os.unlink(self.path)
			except FileNotFoundError:
				pass
			os.close(self.descriptor)
			self.descriptor = None

	@staticmethod
	def names(directory: Path, suffix: str = TICKET) -> list[str]:
		try:
			return sorted(name for name in os.listdir(directory) if name.endswith(suffix))
		except FileNotFoundError:
			return []

	@staticmethod
	def waiting(directory: Path, before: Optional[str] = None) -> bool:
		return any(Ticket.alive(directory / name) for name in Ticket.names(directory) if before is None or name < before)

	@staticmethod
	def live(directory: Path, suffix: str) -> list[Path]:
		return [directory / name for name in Ticket.names(directory, suffix) if Ticket.alive(directory / name)]

	@staticmethod
	def alive(path: Path) -> bool:
		try:
			descriptor = os.open(path, os.O_RDWR)
		except FileNotFoundError:
			return False
		try:
			fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
		except OSError:
			return True
		else:
			try:
				os.unlink(path)
			except FileNotFoundError:
				pass
			return False
		finally:
			os.close(descriptor)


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

	def queue(self, kind: str) -> Path:
		return self.directory / QUEUE / kind

	def take(self, kind: str, on_wait: Optional[Callable[[], None]] = None, claim=None) -> Held:
		candidates = self.candidates(kind)
		started = time.perf_counter()
		told = False
		looks = 0
		ticket = None
		try:
			while True:
				held = None
				if claim is not None and claim.settled():
					held = Held(None, "", 0, 0.0)
				elif claim is not None and claim.parked():
					if ticket:
						ticket.drop()
						ticket = None
				else:
					ticket = ticket or Ticket(self.queue(kind))
					if ticket.first():
						held = self._free(kind, candidates)
				if held:
					held.waited = time.perf_counter() - started if told else 0.0
					return held
				looks += 1
				if not told and looks > GRACE_LOOKS:
					told = True
					if claim is not None:
						claim.wait()
					if on_wait:
						on_wait()
				time.sleep(POLL_SECONDS)
		finally:
			if ticket:
				ticket.drop()
			if claim is not None:
				claim.close()

	def _free(self, kind: str, candidates: list[tuple[Path, str, int]]) -> Optional[Held]:
		for path, name, cores in candidates:
			if name != kind and Ticket.waiting(self.queue(name)):
				continue
			descriptor = os.open(path, os.O_CREAT | os.O_RDWR, 0o666)
			try:
				fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
			except OSError:
				os.close(descriptor)
				continue
			return Held(descriptor, name, cores, 0.0)
		return None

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
