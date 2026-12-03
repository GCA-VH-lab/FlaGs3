import os
import stat
import time

from flags3 import blastcache, cli, home
from flags3.blastcache import BlastCache
from flags3.run import RunDir
from flags3.stage import Runner
from flags3.stages.blast import Blast, HitRow

ROWS = [("WP_1.1", 1e-50, 200.0, "first"), ("WP_1.1", 1e-9, 40.0, "first, second match"), ("WP_2.1", 1e-30, 120.5, "second"),
	("WP_3.1", 2e-7, 51.0, "third")]

COUNTING_BLASTP = """#!/usr/bin/env python3
import sys
query = sys.argv[sys.argv.index("-query") + 1]
names = [line[1:].strip() for line in open(query) if line.startswith(">")]
bodies = [line.strip() for line in open(query) if not line.startswith(">")]
with open(sys.argv[0] + ".calls", "a") as calls:
	calls.write(" ".join(bodies) + "\\n")
for name, body in zip(names, bodies):
	for n in range(3):
		print("{}\\tWP_{}{}.1\\t1e-{}0\\t{}.0\\thit {} of {}".format(name, len(body), n, 5 - n, 100 - n, n, body))
"""


def _database(tmp_path, name="refseq"):
	folder = tmp_path / "dbs"
	folder.mkdir(exist_ok=True)
	for suffix in (".pal", ".00.pin", ".01.pin", ".00.psq"):
		if not (folder / (name + suffix)).exists():
			(folder / (name + suffix)).write_text("x")
	return str(folder / name)


def _cache(tmp_path, database, settings=("cmd", "1e-05", "")):
	return BlastCache(tmp_path / "cache", database, list(settings))


def test_a_database_without_files_is_not_cached(tmp_path):
	assert blastcache.stamp("refseq_protein") is None and blastcache.stamp(str(tmp_path / "none" / "db")) is None
	cache = _cache(tmp_path, "refseq_protein")
	cache.put("MKV", 50, ROWS)
	assert not cache.usable and cache.get("MKV", 50) is None and not (tmp_path / "cache").exists()


def test_depth_settings_and_sequence_decide_a_hit(tmp_path):
	database = _database(tmp_path)
	cache = _cache(tmp_path, database)
	assert cache.usable and cache.get("MKV", 50) is None
	cache.put("MKV", 50, ROWS)
	assert cache.get("mkv\n", 50) == ROWS and cache.get("MKV", 3) == ROWS
	assert cache.get("MKV", 2) == ROWS[:3] and cache.get("MKV", 1) == ROWS[:2]
	assert cache.get("MKV", 51) is None and cache.get("MKL", 50) is None
	assert _cache(tmp_path, database, ("cmd", "0.001", "")).get("MKV", 50) is None
	assert _cache(tmp_path, database, ("cmd", "1e-05", "2759")).get("MKV", 50) is None
	assert _cache(tmp_path, database, ("cmd -task blastp-fast", "1e-05", "")).get("MKV", 50) is None
	cache.put("MKV", 10, ROWS[:1])
	assert cache.get("MKV", 10) == ROWS[:1] and cache.get("MKV", 50) is None
	cache.put("EMPTY", 50, [])
	assert cache.get("EMPTY", 50) == []
	assert "MKV" not in "".join(p.read_text() + p.name for p in blastcache.entries(tmp_path / "cache"))


def test_a_changed_database_starts_a_new_cache_and_drops_the_old(tmp_path):
	database = _database(tmp_path)
	old = _cache(tmp_path, database)
	old.put("MKV", 50, ROWS)
	other = _cache(tmp_path, _database(tmp_path, "select"))
	other.put("MKV", 50, ROWS[:1])
	stamp = blastcache.stamp(database)
	future = time.time() + 100
	os.utime(database + ".01.pin", (future, future))
	new = _cache(tmp_path, database)
	assert blastcache.stamp(database) != stamp and new.get("MKV", 50) is None and old.directory.is_dir()
	new.put("MKL", 50, ROWS)
	assert not old.directory.exists() and new.get("MKL", 50) == ROWS
	assert other.get("MKV", 50) == ROWS[:1]


def test_a_hit_touches_access_time_only(tmp_path):
	cache = _cache(tmp_path, _database(tmp_path))
	cache.put("MKV", 50, ROWS)
	path = cache.path("MKV")
	os.utime(path, (1000, 2000))
	assert cache.get("MKV", 50) == ROWS
	assert path.stat().st_mtime == 2000 and path.stat().st_atime > 1000


def _run(tmp_path, name, lines, **config):
	script = tmp_path / "blastp"
	script.write_text(COUNTING_BLASTP)
	script.chmod(script.stat().st_mode | stat.S_IEXEC)
	table = tmp_path / "tools.tsv"
	table.write_text('#name\tcommand\nblastp\t{} -query {{in}} -db {{db}} -outfmt "6 qseqid saccver evalue bitscore stitle"\n'.format(script))
	run = RunDir(tmp_path / name).create("test", "")
	(run.input_dir / "list.txt").write_text("".join("{}\tBLAST\n".format(line) for line in lines))
	cfg = run.config()
	cfg.update({"inputs": "list.txt", "tools": str(table), "blast_mode": "local", "blast_db": _database(tmp_path), "blast_inline": True,
		"blast_hits": 5, "cpu": 1, **config})
	cfg.save()
	return run, Runner(run, cfg, report=lambda m: None)


def _calls(tmp_path):
	path = tmp_path / "blastp.calls"
	return path.read_text().splitlines() if path.exists() else []


def test_a_repeated_local_search_is_not_run_again(tmp_path, monkeypatch):
	monkeypatch.setattr(home, "BLAST_CACHE", tmp_path / "cache")
	run, runner = _run(tmp_path, "one", ["MKVLLAKQ"])
	assert runner.execute(Blast())
	first = HitRow.read(run.stage_file("blast", HitRow.FILE))
	assert _calls(tmp_path) == ["MKVLLAKQ"] and len(blastcache.entries(tmp_path / "cache")) == 1
	run, runner = _run(tmp_path, "two", ["MKVLLAKQ"])
	assert runner.execute(Blast())
	assert _calls(tmp_path) == ["MKVLLAKQ"]
	assert [(h.accession, h.evalue, h.bitscore, h.description) for h in HitRow.read(run.stage_file("blast", HitRow.FILE))] == [
		(h.accession, h.evalue, h.bitscore, h.description) for h in first]
	run, runner = _run(tmp_path, "three", ["MAAAKQ", "MKVLLAKQ", "MGGGGKQ"])
	assert runner.execute(Blast())
	assert _calls(tmp_path) == ["MKVLLAKQ", "MAAAKQ MGGGGKQ"]
	hits = HitRow.read(run.stage_file("blast", HitRow.FILE))
	assert [h.accession for h in hits][::3] == ["WP_60.1", "WP_80.1", "WP_70.1"]
	run, runner = _run(tmp_path, "four", ["MKVLLAKQ"], no_cache=True)
	assert runner.execute(Blast())
	assert _calls(tmp_path)[-1] == "MKVLLAKQ" and len(_calls(tmp_path)) == 3
	run, runner = _run(tmp_path, "five", ["MKVLLAKQ"], blast_exclude="2759")
	assert runner.execute(Blast())
	assert len(_calls(tmp_path)) == 4 and len(blastcache.entries(tmp_path / "cache")) == 4
	for name in ("six", "seven"):
		run, runner = _run(tmp_path, name, ["MKVLLAKQ"], blast_task="blastp-fast")
		assert runner.execute(Blast())
	assert len(_calls(tmp_path)) == 5 and len(blastcache.entries(tmp_path / "cache")) == 5


def test_cache_command_shows_and_prunes_searches(tmp_path, monkeypatch, capsys):
	genomes = tmp_path / "genomes"
	genomes.mkdir()
	monkeypatch.setattr(home, "GENOMES", genomes)
	monkeypatch.setattr(home, "BLAST_CACHE", tmp_path / "cache")
	cache = _cache(tmp_path, _database(tmp_path))
	cache.put("OLD", 50, ROWS)
	cache.put("NEW", 50, ROWS)
	long_ago = time.time() - 40 * 86400
	os.utime(cache.path("OLD"), (long_ago, long_ago))
	assert cli.main(["cache", str(genomes)]) == 0
	assert "2 BlastP searches" in capsys.readouterr().out
	assert cli.main(["cache", str(genomes), "--prune", "30", "--dry-run"]) == 0
	assert "would delete 1 BlastP search," in capsys.readouterr().out and cache.path("OLD").exists()
	assert cli.main(["cache", str(genomes), "--prune", "30"]) == 0
	assert "deleted 1 BlastP search," in capsys.readouterr().out
	assert not cache.path("OLD").exists() and cache.get("NEW", 50) == ROWS
	os.utime(cache.path("NEW"), (long_ago, long_ago))
	assert cli.main(["cache", str(genomes), "--prune", "30"]) == 0
	assert "deleted 1 BlastP search," in capsys.readouterr().out
	assert not (tmp_path / "cache").exists() or not any((tmp_path / "cache").iterdir())
	assert cli.main(["cache", str(tmp_path / "dbs")]) == 0
	assert "BlastP" not in capsys.readouterr().out
