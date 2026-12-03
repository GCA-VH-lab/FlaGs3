import os
from pathlib import Path

HOME = Path(os.environ["FLAGS3_HOME"]).expanduser() if os.environ.get("FLAGS3_HOME") else Path.home() / ".flags3"
GENOMES = HOME / "genomes"
BLAST_CACHE = HOME / "blast_cache"
DB = HOME / "db"
TOOLS = HOME / "tools"
ENVS = HOME / "envs"
USER_TOOLS_TABLE = HOME / "tools_table.tsv"
VERSIONS = HOME / "versions.tsv"
PFAM_HMM = DB / "pfam" / "Pfam-A.hmm"
PFAM_CLANS = DB / "pfam" / "Pfam-A.clans.tsv.gz"
PLASMIDFINDER = DB / "plasmidfinder"
INTERPRO = DB / "interpro" / "interpro_metadata_processed.tsv"


def user_tools_table() -> Path | None:
	return USER_TOOLS_TABLE if USER_TOOLS_TABLE.is_file() else None
