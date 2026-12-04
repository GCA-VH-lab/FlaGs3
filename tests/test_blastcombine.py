import stat
import threading
import time

import pytest

from flags3 import blast, home, slots
from flags3.run import RunDir
from flags3.slots import Slots, Ticket
from flags3.stage import Runner
from flags3.stages.blast import Blast, HitRow
from flags3.tools import Tool, Tools

NAPPING_BLASTP = """#!/usr/bin/env python3
import os, sys, time
argv = sys.argv
query = argv[argv.index("-query") + 1]
depth = int(argv[argv.index("-max_target_seqs") + 1])
task = argv[argv.index("-task") + 1] if "-task" in argv else "blastp"
names = [line[1:].strip() for line in open(query) if line.startswith(">")]
bodies = [line.strip() for line in open(query) if not line.startswith(">")]
with open(argv[0] + ".calls", "a") as calls:
	calls.write("{} {} {}\\n".format(task, depth, " ".join(bodies)))
nap = open(argv[0] + ".nap").read()
deadline = time.time() + 60
while nap == "hold" and not os.path.exists(argv[0] + ".go") and time.time() < deadline:
	time.sleep(0.02)
if nap != "hold":
	time.sleep(float(nap))
for name, body in zip(names, bodies):
	for n in range(depth):
		print("{}\\tWP_{}{}.1\\t1e-{}\\t{}.0\\thit {} of {}".format(name, body, n, 90 - n, 500 - n, n, body))
"""
FAST = "blastp-fast"


class Bench:
	def __init__(self, tmp_path, monkeypatch, table="moderate\t1\t4\n", nap="hold"):
		self.root = tmp_path
		self.script = tmp_path / "blastp"
		self.script.write_text(NAPPING_BLASTP)
		self.script.chmod(self.script.stat().st_mode | stat.S_IEXEC)
		(tmp_path / "blastp.nap").write_text(str(nap))
		self.table = tmp_path / "tools.tsv"
		self.table.write_text('#name\tcommand\nblastp\t{} -query {{in}} -db {{db}} -outfmt "6 qseqid saccver evalue bitscore stitle" '
			'-evalue {{evalue}} -max_target_seqs {{hits}}\n'.format(self.script))
		folder = tmp_path / "dbs"
		folder.mkdir()
		for suffix in (".pal", ".00.pin", ".00.psq"):
			(folder / ("select" + suffix)).write_text("x")
		self.database = str(folder / "select")
		self.shared = tmp_path / "slots"
		self.shared.mkdir()
		(self.shared / slots.TABLE).write_text(table)
		monkeypatch.setattr(home, "BLAST_CACHE", tmp_path / "cache")
		monkeypatch.setenv(slots.ENV, str(self.shared))
		self.said = {}
		self.runs = {}
		self.threads = []

	def start(self, name, proteins, task=FAST, hits=5, **config):
		run = RunDir(self.root / name).create("test", "")
		(run.input_dir / "list.txt").write_text("".join("{}\tBLAST\n".format(p) for p in proteins))
		cfg = run.config()
		cfg.update({"inputs": "list.txt", "tools": str(self.table), "blast_mode": "local", "blast_db": self.database, "blast_inline": True,
			"blast_hits": hits, "blast_task": task, "cpu": 8, **config})
		cfg.save()
		self.said[name] = []
		self.runs[name] = run
		runner = Runner(run, cfg, report=self.said[name].append)
		thread = threading.Thread(target=lambda: runner.execute(Blast()))
		thread.start()
		self.threads.append(thread)
		return run

	def started(self, count):
		deadline = time.time() + 60
		while time.time() < deadline:
			posted = len(list((self.shared / "blast").glob("*/*" + blast.REQUEST))) if (self.shared / "blast").is_dir() else 0
			if posted >= count:
				return
			time.sleep(0.02)
		raise AssertionError("only {} requests posted".format(posted))

	def release(self):
		(self.root / "blastp.go").write_text("")

	def running(self, count):
		deadline = time.time() + 60
		while len(self.calls()) < count:
			assert time.time() < deadline
			time.sleep(0.02)

	def finish(self):
		self.release()
		for thread in self.threads:
			thread.join(timeout=120)
			assert not thread.is_alive()

	def calls(self):
		path = self.root / "blastp.calls"
		return path.read_text().splitlines() if path.exists() else []

	def hits(self, name):
		return HitRow.read(self.runs[name].stage_file("blast", HitRow.FILE))

	def waited(self, name):
		return float(self.runs[name].status("blast").values["waited"])

	def leftovers(self):
		return [p.name for p in self.shared.rglob("*") if p.suffix in (blast.REQUEST, blast.SERVING, slots.TICKET)]


def test_waiting_fast_searches_are_answered_by_one_pass(tmp_path, monkeypatch):
	bench = Bench(tmp_path, monkeypatch)
	bench.start("a", ["MAAA"])
	bench.running(1)
	bench.start("b", ["MBBB"])
	bench.started(1)
	bench.start("c", ["MCCC"])
	bench.started(2)
	bench.start("d", ["MDDD", "MEEE"], hits=3)
	bench.started(3)
	bench.start("e", ["MBBB"], hits=4)
	bench.started(4)
	bench.finish()
	assert bench.calls() == ["blastp-fast 5 MAAA", "blastp-fast 5 MBBB MCCC MDDD MEEE"]
	assert [h.accession for h in bench.hits("c")] == ["WP_MCCC{}.1".format(n) for n in range(5)]
	assert [h.accession for h in bench.hits("d")] == ["WP_MDDD{}.1".format(n) for n in range(3)] + ["WP_MEEE{}.1".format(n) for n in range(3)]
	assert [h.accession for h in bench.hits("e")] == ["WP_MBBB{}.1".format(n) for n in range(4)]
	assert bench.waited("a") == 0.0 and all(bench.waited(name) > 0.0 for name in "bcde")
	assert any("has a moderate slot after" in line for line in bench.said["b"])
	for name in "cde":
		assert any("answered by another run after" in line for line in bench.said[name])
		assert not any("moderate slot after" in line for line in bench.said[name])
	assert bench.leftovers() == []
	bench.start("again", ["MCCC", "MEEE"])
	bench.finish()
	assert len(bench.calls()) == 2 and bench.waited("again") == 0.0 and len(bench.said["again"]) == 2


def test_the_pass_is_as_deep_as_the_deepest_request_and_capped_in_proteins(tmp_path, monkeypatch):
	monkeypatch.setattr(blast, "COMBINED_LIMIT", 3)
	bench = Bench(tmp_path, monkeypatch)
	bench.start("a", ["MAAA"])
	bench.running(1)
	bench.start("b", ["MBBB"], hits=2)
	bench.started(1)
	bench.start("c", ["MCCC"], hits=7)
	bench.started(2)
	bench.start("d", ["MDDD", "MEEE"], hits=3)
	bench.started(3)
	bench.finish()
	assert bench.calls() == ["blastp-fast 5 MAAA", "blastp-fast 7 MBBB MCCC MDDD", "blastp-fast 3 MEEE"]
	assert len(bench.hits("b")) == 2 and len(bench.hits("c")) == 7 and len(bench.hits("d")) == 6
	assert bench.leftovers() == []


def test_two_free_slots_do_not_search_the_same_waiting_proteins_twice(tmp_path, monkeypatch):
	bench = Bench(tmp_path, monkeypatch, table="moderate\t2\t4\n")
	bench.start("a", ["MAAA"])
	bench.running(1)
	bench.start("b", ["MBBB"])
	bench.running(2)
	for n, (name, protein) in enumerate((("c", "MCCC"), ("d", "MDDD"), ("e", "MEEE"), ("f", "MFFF"), ("g", "MGGG"))):
		bench.start(name, [protein])
		bench.started(n + 1)
	bench.finish()
	searched = " ".join(call.split(" ", 2)[2] for call in bench.calls()).split()
	assert sorted(searched) == ["MAAA", "MBBB", "MCCC", "MDDD", "MEEE", "MFFF", "MGGG"]
	assert len(bench.calls()) <= 4
	assert all(len(bench.hits(name)) == 5 for name in "abcdefg") and bench.leftovers() == []


def test_the_standard_task_takes_turns_but_a_cached_search_needs_no_slot(tmp_path, monkeypatch):
	bench = Bench(tmp_path, monkeypatch, nap=0.3)
	bench.start("a", ["MAAA"], task="")
	bench.running(1)
	bench.start("b", ["MBBB"], task="")
	bench.start("c", ["MCCC"], task="")
	bench.finish()
	assert sorted(bench.calls()) == ["blastp 5 MAAA", "blastp 5 MBBB", "blastp 5 MCCC"]
	assert not (bench.shared / "blast").exists()
	held = Slots(bench.shared).take(slots.MODERATE)
	bench.start("cached", ["MBBB"], task="")
	bench.finish()
	held.release()
	assert len(bench.calls()) == 3 and bench.waited("cached") == 0.0 and len(bench.hits("cached")) == 5


def test_requests_and_passes_of_dead_runs_are_ignored(tmp_path):
	waiting = blast.Waiting(tmp_path / "w")
	live = waiting.post(7, ["MAAA", "MBBB"])
	(tmp_path / "w" / "00000000000000000001.1.1.request").write_text("9\nMDEAD\n")
	(tmp_path / "w" / "00000000000000000002.1.1.serving").write_text("deadkey\n")
	assert waiting.requests() == [(7, ["MAAA", "MBBB"])]
	assert waiting.served() == set()
	serving = waiting.serve(["k1", "k2"])
	assert waiting.served() == {"k1", "k2"}
	serving.drop()
	live.drop()
	assert waiting.served() == set() and waiting.requests() == [] and list((tmp_path / "w").iterdir()) == []


def test_nothing_is_combined_without_slots_a_cache_or_the_fast_task(tmp_path):
	folder = tmp_path / "dbs"
	folder.mkdir()
	for suffix in (".pal", ".00.pin"):
		(folder / ("select" + suffix)).write_text("x")
	tool, plain = Tool("blastp"), Tool("blastp")
	tool.command = 'blastp -query {in} -db {db} -outfmt "6 qseqid saccver evalue bitscore stitle"'
	plain.command = 'blastp -query {in} -db {db} -outfmt "6 saccver evalue bitscore stitle"'
	make = lambda t, **more: blast.LocalBlast(t, str(folder / "select"), 1e-5, 5, 1, tmp_path / "raw", **more)
	assert make(tool, cache_root=tmp_path / "c", task=FAST, waiting_root=tmp_path / "w").waiting is not None
	assert make(tool, cache_root=tmp_path / "c", task=FAST).waiting is None
	assert make(tool, cache_root=tmp_path / "c", task="", waiting_root=tmp_path / "w").waiting is None
	assert make(tool, task=FAST, waiting_root=tmp_path / "w").waiting is None
	assert make(plain, cache_root=tmp_path / "c", task=FAST, waiting_root=tmp_path / "w").waiting is None
	absent = blast.LocalBlast(tool, str(tmp_path / "none" / "db"), 1e-5, 5, 1, tmp_path / "raw", cache_root=tmp_path / "c", task=FAST,
		waiting_root=tmp_path / "w")
	assert absent.waiting is None and not absent.cached
	assert blast.COMBINED_LIMIT == 50 and blast.COMBINED_TASKS == ("blastp-fast",)


def test_a_protein_on_the_list_of_another_pass_is_waited_for_not_searched(tmp_path, monkeypatch):
	bench = Bench(tmp_path, monkeypatch, nap=0)
	tool = Tools.load(bench.table)["blastp"]
	searcher = blast.LocalBlast(tool, bench.database, 1e-5, 2, 1, tmp_path / "raw", cache_root=tmp_path / "cache", task=FAST,
		waiting_root=bench.shared / "blast")
	other = searcher.waiting.serve([searcher.cache.key("MAAA")])

	def answer():
		time.sleep(0.5)
		searcher.cache.put("MAAA", 5, [("WP_9.1", 1e-30, 99.0, "from the other pass"), ("WP_8.1", 1e-20, 80.0, "second"), ("WP_7.1", 1e-9, 40.0, "third")])
		other.drop()

	thread = threading.Thread(target=answer)
	thread.start()
	clock = time.perf_counter()
	found = searcher.search_batch(["MAAA", "MBBB"])
	thread.join()
	assert time.perf_counter() - clock > 0.4
	assert [h.accession for h in found[0]] == ["WP_9.1", "WP_8.1"] and [h.accession for h in found[1]] == ["WP_MBBB0.1", "WP_MBBB1.1"]
	assert bench.calls() == ["blastp-fast 2 MBBB"]
	dying = searcher.waiting.serve([searcher.cache.key("MCCC")])
	threading.Timer(0.4, dying.drop).start()
	assert [h.accession for h in searcher.search_batch(["MCCC"])[0]] == ["WP_MCCC0.1", "WP_MCCC1.1"]
	assert bench.calls() == ["blastp-fast 2 MBBB", "blastp-fast 2 MCCC"]
	(bench.shared / "blast" / searcher.cache.group / "00000000000000000003.1.1.serving").write_text(searcher.cache.key("MDDD") + "\n")
	clock = time.perf_counter()
	assert len(searcher.search(">q\nMDDD\n")) == 2 and time.perf_counter() - clock < 20
	assert bench.calls()[-1] == "blastp-fast 2 MDDD" and bench.leftovers() == []
