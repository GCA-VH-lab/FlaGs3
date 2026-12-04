import subprocess
import sys
import threading
import time

import pytest

from flags3 import net, slots
from flags3.run import RunDir, Status
from flags3 import blast
from flags3.slots import HEAVY, LIGHT, MODERATE, NETWORK, SharedRateLimiter, Slots
from flags3.stage import Runner, Stage
from flags3.stages.blast import Blast
from flags3.stages.cluster import Cluster
from flags3.stages.defence import Defence
from flags3.stages.features import Features
from flags3.stages.fetch import Fetch
from flags3.stages.genomad import Genomad
from flags3.stages.plasmidfinder import PlasmidFinder
from flags3.stages.sismis import Sismis
from flags3.stages.tree import Tree

HOLDER = """
import sys, time
from pathlib import Path
from flags3.slots import Slots
held = Slots(Path(sys.argv[1])).take(sys.argv[2])
print("{:.3f}".format(time.time()), flush=True)
time.sleep(float(sys.argv[3]))
print("{:.3f}".format(time.time()), flush=True)
"""


def _until(condition, seconds=60):
	deadline = time.time() + seconds
	while not condition() and time.time() < deadline:
		time.sleep(0.01)
	assert condition()


class Probe(Stage):
	name = "probe"

	def __init__(self, kind):
		self.kind = kind
		self.seen = None

	def slot_for(self, config):
		return self.kind

	def run(self, run, config, out):
		self.seen = config.workers()


def _runner(tmp_path, shared, cpu=8):
	run = RunDir(tmp_path / "out").create("test", "")
	cfg = run.config()
	cfg.update({"cpu": cpu})
	cfg.save()
	return run, Runner(run, cfg, report=lambda m: None, shared=shared)


def test_kinds_counts_and_the_table(tmp_path):
	shared = Slots(tmp_path / "s")
	assert [(p.name, k, c) for p, k, c in shared.candidates(HEAVY)] == [("heavy.0.lock", HEAVY, 4)]
	assert [(p.name, k, c) for p, k, c in shared.candidates(MODERATE)] == [("moderate.0.lock", MODERATE, 4), ("moderate.1.lock", MODERATE, 4)]
	assert [(p.name, k, c) for p, k, c in shared.candidates(LIGHT)] == [
		("light.0.lock", LIGHT, 4), ("light.1.lock", LIGHT, 4), ("moderate.0.lock", MODERATE, 4), ("moderate.1.lock", MODERATE, 4)]
	assert [p.name for p, _, _ in shared.candidates(NETWORK)] == ["network.0.lock", "network.1.lock", "network.2.lock"]
	with pytest.raises(slots.SlotError):
		shared.candidates("gpu")
	(tmp_path / "s" / slots.TABLE).write_text("#kind\tslots\tcores\nheavy\t2\t12\nlight\t1\t2\nmoderate\t1\t6\n")
	tuned = Slots(tmp_path / "s")
	assert tuned.kinds == {HEAVY: (2, 12), MODERATE: (1, 6), LIGHT: (1, 2), NETWORK: (3, 0)}
	assert [(k, c) for _, k, c in tuned.candidates(LIGHT)] == [(LIGHT, 2), (MODERATE, 6)]
	(tmp_path / "s" / slots.TABLE).write_text("heavy\tmany\t6\n")
	with pytest.raises(slots.SlotError):
		Slots(tmp_path / "s")


def test_from_environment(tmp_path, monkeypatch):
	monkeypatch.delenv(slots.ENV, raising=False)
	assert Slots.from_environment() is None
	assert isinstance(net.Downloader(5.0, 2).limiter, net.RateLimiter)
	monkeypatch.setenv(slots.ENV, str(tmp_path / "made"))
	assert Slots.from_environment().directory == tmp_path / "made" and (tmp_path / "made").is_dir()
	limiter = net.Downloader(5.0, 2).limiter
	assert isinstance(limiter, SharedRateLimiter) and limiter.path == tmp_path / "made" / "pace.Downloader"


def test_light_borrows_a_moderate_slot_and_never_the_heavy_one(tmp_path):
	shared = Slots(tmp_path / "s")
	held = [shared.take(LIGHT) for _ in range(4)]
	assert [(h.kind, h.cores, h.waited) for h in held] == [(LIGHT, 4, 0.0), (LIGHT, 4, 0.0), (MODERATE, 4, 0.0), (MODERATE, 4, 0.0)]
	heavy = shared.take(HEAVY)
	assert heavy.kind == HEAVY and heavy.waited == 0.0
	events = []
	taken = []
	thread = threading.Thread(target=lambda: taken.append(shared.take(MODERATE, lambda: events.append("waiting"))))
	thread.start()
	_until(lambda: events == ["waiting"])
	assert thread.is_alive()
	heavy.release()
	held[0].release()
	time.sleep(0.6)
	assert thread.is_alive()
	held[3].release()
	thread.join(timeout=60)
	assert not thread.is_alive() and taken[0].kind == MODERATE and taken[0].waited > 0.5
	fifth = shared.take(LIGHT)
	assert fifth.kind == LIGHT
	for h in (held[1], held[2], fifth, taken[0]):
		h.release()
		h.release()


def test_two_processes_never_hold_one_slot_and_a_dead_holder_frees_it(tmp_path):
	directory = tmp_path / "s"
	jobs = [subprocess.Popen([sys.executable, "-c", HOLDER, str(directory), HEAVY, "0.6"], stdout=subprocess.PIPE, text=True) for _ in range(2)]
	spans = sorted(tuple(float(x) for x in job.communicate(timeout=30)[0].split()) for job in jobs)
	assert spans[0][1] <= spans[1][0] + 0.05
	holder = subprocess.Popen([sys.executable, "-c", HOLDER, str(directory), HEAVY, "60"], stdout=subprocess.PIPE, text=True)
	holder.stdout.readline()
	shared = Slots(directory)
	waited = []
	thread = threading.Thread(target=lambda: waited.append(shared.take(HEAVY)))
	thread.start()
	_until(lambda: _tickets(shared, HEAVY) == 1)
	time.sleep(0.3)
	assert thread.is_alive()
	holder.kill()
	holder.wait()
	thread.join(timeout=60)
	assert not thread.is_alive()
	waited[0].release()


def test_a_stage_runs_with_the_cores_of_its_slot(tmp_path):
	(tmp_path / "s").mkdir()
	(tmp_path / "s" / slots.TABLE).write_text("heavy\t1\t6\nmoderate\t2\t3\nlight\t2\t1\n")
	shared = Slots(tmp_path / "s")
	run, runner = _runner(tmp_path, shared)
	for kind, cores in ((HEAVY, 6), (MODERATE, 3), (LIGHT, 1), (NETWORK, 8), (None, 8)):
		probe = Probe(kind)
		assert runner.execute(probe) and probe.seen == cores
		status = run.status("probe")
		assert status.state == Status.OK and ("waited" in status.values) == (kind is not None)
	holding = [shared.take(LIGHT), shared.take(LIGHT)]
	probe = Probe(LIGHT)
	assert runner.execute(probe) and probe.seen == 3
	for held in holding:
		held.release()
	run, runner = _runner(tmp_path / "small", shared, cpu=2)
	probe = Probe(HEAVY)
	assert runner.execute(probe) and probe.seen == 2
	run, runner = _runner(tmp_path / "plain", None)
	assert runner.slots is None
	probe = Probe(HEAVY)
	assert runner.execute(probe) and probe.seen == 8 and "waited" not in run.status("probe").values


def test_a_waiting_stage_says_so_in_its_status(tmp_path):
	shared = Slots(tmp_path / "s")
	run, _ = _runner(tmp_path, shared)
	said = []
	runner = Runner(run, run.config(), report=said.append, shared=shared)
	held = shared.take(HEAVY)
	probe = Probe(HEAVY)
	thread = threading.Thread(target=lambda: runner.execute(probe))
	thread.start()
	_until(lambda: said == [">> probe: waiting for a free heavy slot"])
	status = run.status("probe")
	assert status.state == Status.WAITING and abs(float(status.values["waiting_since"]) - time.time()) < 60
	time.sleep(0.3)
	held.release()
	thread.join(timeout=60)
	status = run.status("probe")
	assert status.state == Status.OK and float(status.values["waited"]) > 0.3 and "waiting_since" not in status.values
	assert said[1].startswith(">> probe: has a heavy slot after") and said[2] == ">> probe"
	again = shared.take(HEAVY)
	again.release()


def test_a_failing_stage_gives_its_slot_back(tmp_path):
	class Broken(Probe):
		def run(self, run, config, out):
			raise ValueError("no")

	shared = Slots(tmp_path / "s")
	run, runner = _runner(tmp_path, shared)
	with pytest.raises(ValueError):
		runner.execute(Broken(HEAVY))
	shared.take(HEAVY).release()


def test_each_stage_asks_for_its_kind(tmp_path):
	run = RunDir(tmp_path / "out").create("test", "")
	cfg = run.config()
	assert Fetch().slot_for(cfg) == NETWORK
	assert [s().slot_for(cfg) for s in (Genomad, Sismis, Defence)] == [HEAVY, MODERATE, MODERATE]
	assert [s().slot_for(cfg) for s in (Cluster, PlasmidFinder)] == [LIGHT, LIGHT]
	assert Blast().slot_for(cfg) is None and Tree().slot_for(cfg) == LIGHT and Features().slot_for(cfg) is None
	cfg.update({"blast_mode": "local", "iqtree": True, "local_tmhmm": True})
	assert Blast().slot_for(cfg) == MODERATE and Tree().slot_for(cfg) == MODERATE and Features().slot_for(cfg) == MODERATE


def test_blastp_is_heavy_only_on_a_large_database(tmp_path, monkeypatch):
	import os
	for name, size in (("small.psq", 10), ("big.00.psq", 30), ("big.01.psq", 30), ("big.pal", 500), ("bigger.psq", 500), ("big.00.pin", 500)):
		with open(tmp_path / name, "wb") as handle:
			handle.truncate(size)
	assert blast.database_bytes(str(tmp_path / "small")) == 10 and blast.database_bytes(str(tmp_path / "big")) == 60
	assert blast.database_bytes(str(tmp_path / "absent")) == 0 and blast.database_bytes("big") == 0
	monkeypatch.setenv("BLASTDB", os.pathsep.join([str(tmp_path / "nowhere"), str(tmp_path)]))
	assert blast.database_bytes("big") == 60
	assert blast.LARGE_DATABASE_BYTES == 50 * 10 ** 9
	monkeypatch.setattr(blast, "LARGE_DATABASE_BYTES", 50)
	run = RunDir(tmp_path / "out").create("test", "")
	cfg = run.config()
	cfg.update({"blast_mode": "local", "blast_db": str(tmp_path / "big")})
	assert Blast().slot_for(cfg) == HEAVY
	cfg.update({"blast_db": str(tmp_path / "small")})
	assert Blast().slot_for(cfg) == MODERATE
	cfg.update({"blast_db": "big"})
	assert Blast().slot_for(cfg) == HEAVY
	cfg.update({"blast_mode": "remote"})
	assert Blast().slot_for(cfg) is None


def test_pacing_is_shared_between_limiters(tmp_path):
	path = tmp_path / "pace.x"
	one, two = SharedRateLimiter(20.0, path), SharedRateLimiter(20.0, path)
	started = time.time()
	for limiter in (one, two, one, two, one):
		limiter.wait()
	assert time.time() - started >= 0.19
	path.write_text(repr(time.time() + 86400))
	started = time.time()
	SharedRateLimiter(1000.0, path).wait()
	assert time.time() - started < 5.5 and float(path.read_text()) < time.time() + 10
	path.write_text("rubbish")
	SharedRateLimiter(1000.0, path).wait()
	SharedRateLimiter(0.0, path).wait()


def _names(shared, kind):
	return {path.name for path in shared.queue(kind).glob("*.ticket")} if shared.queue(kind).is_dir() else set()


def _tickets(shared, kind):
	return len(_names(shared, kind))


def _queue_up(shared, kind, names, taken, hold=0.05):
	def wait(name):
		held = shared.take(kind)
		taken.append(name)
		time.sleep(hold)
		held.release()
	threads = []
	for name in names:
		before = _names(shared, kind)
		threads.append(threading.Thread(target=wait, args=(name,)))
		threads[-1].start()
		_until(lambda: _names(shared, kind) - before or not threads[-1].is_alive())
	return threads


def test_waiting_stages_are_served_in_the_order_they_came(tmp_path):
	for attempt in range(3):
		shared = Slots(tmp_path / "s{}".format(attempt))
		first = shared.take(HEAVY)
		taken = []
		threads = _queue_up(shared, HEAVY, "abcdef", taken)
		assert taken == [] and len(list(shared.queue(HEAVY).glob("*.ticket"))) == 6
		first.release()
		for thread in threads:
			thread.join(timeout=60)
		assert taken == list("abcdef")
		assert list(shared.queue(HEAVY).iterdir()) == []


def test_the_ticket_of_a_dead_process_does_not_hold_the_queue(tmp_path):
	shared = Slots(tmp_path / "s")
	shared.queue(HEAVY).mkdir(parents=True)
	stale = shared.queue(HEAVY) / "00000000000000000001.1.1.ticket"
	stale.write_text("")
	(shared.queue(HEAVY) / "00000000000000000002.1.1.new").write_text("")
	clock = time.perf_counter()
	held = shared.take(HEAVY)
	assert time.perf_counter() - clock < 20 and held.waited == 0.0 and not stale.exists()
	held.release()
	script = "import sys, time\nfrom pathlib import Path\nfrom flags3.slots import Slots\nSlots(Path(sys.argv[1])).take('heavy')\n"
	holder = shared.take(HEAVY)
	waiter = subprocess.Popen([sys.executable, "-c", script, str(tmp_path / "s")])
	deadline = time.time() + 60
	while not list(shared.queue(HEAVY).glob("*.ticket")) and time.time() < deadline:
		time.sleep(0.05)
	assert len(list(shared.queue(HEAVY).glob("*.ticket"))) == 1
	waiter.kill()
	waiter.wait()
	taken = []
	threads = _queue_up(shared, HEAVY, "a", taken)
	holder.release()
	threads[0].join(timeout=60)
	assert taken == ["a"] and list(shared.queue(HEAVY).glob("*.ticket")) == []


def test_a_borrower_does_not_overtake_the_waiting_owners_of_a_slot(tmp_path):
	shared = Slots(tmp_path / "s")
	lights = [shared.take(LIGHT), shared.take(LIGHT)]
	moderates = [shared.take(MODERATE), shared.take(MODERATE)]
	taken = []
	borrowers = _queue_up(shared, LIGHT, ["light"], taken)
	owners = _queue_up(shared, MODERATE, ["moderate"], taken, hold=0.4)
	moderates[0].release()
	owners[0].join(timeout=60)
	borrowers[0].join(timeout=60)
	assert taken == ["moderate", "light"]
	for held in lights + moderates[1:]:
		held.release()


def test_a_free_slot_is_taken_at_once_and_reported_as_no_wait(tmp_path):
	shared = Slots(tmp_path / "s")
	told = []
	held = shared.take(LIGHT, lambda: told.append(1))
	assert held.waited == 0.0 and told == [] and held.kind == LIGHT
	second = shared.take(LIGHT)
	third = shared.take(LIGHT)
	assert (second.kind, third.kind) == (LIGHT, MODERATE)
	for h in (held, second, third):
		h.release()


def test_order_holds_between_processes(tmp_path):
	shared = Slots(tmp_path / "s")
	first = shared.take(HEAVY)
	waiters = []
	for n in range(4):
		waiters.append(subprocess.Popen([sys.executable, "-c", HOLDER, str(tmp_path / "s"), HEAVY, "0.2"], stdout=subprocess.PIPE, text=True))
		deadline = time.time() + 60
		while len(list(shared.queue(HEAVY).glob("*.ticket"))) <= n and time.time() < deadline:
			time.sleep(0.02)
	first.release()
	spans = [tuple(float(x) for x in waiter.communicate(timeout=20)[0].split()) for waiter in waiters]
	assert spans == sorted(spans)
	assert all(later[0] >= earlier[1] - 0.01 for earlier, later in zip(spans, spans[1:]))
