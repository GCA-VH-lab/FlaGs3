# FlaGs3 — Architecture

Developer-facing. Records the decisions the rewrite is built on; the sections
grow as modules are ported. For usage see `User_Guide.md`.

## Why a rewrite

FlaGs3 2.3.0 grew by attaching modules to a two-module pipeline. Its data bus
was the live `NeighborhoodExtractor` object, read by five modules; its
pipeline was a 530-line `main()`; the three band-producing tools were one
module written three times; the renderer drew every layer in one method; and
figures were produced by shelling out to a second script. None of it could be
rerun on an existing output directory.

The rewrite keeps what worked (network access in one module, families as
connected components with pluggable edge-finding, the two configuration
tables) and replaces the glue with three contracts.

## The three contracts

### Identity

- A **row** is one query in one genome: `row_id = query|assembly`.
- A **gene** is identified by its accession (or locus tag for local,
  MGnify and ENA genomes without a `/protein_id`). One protein in five rows is scanned once and drawn five
  times.
- A **bp subject** is `assembly|contig`.

### Coordinate spaces

Exactly two: `bp`, an absolute position on a contig, and `aa`, a residue on a
protein. Nothing stored is row-relative, so a change of window size after the
fact means re-extract and re-render, never rescan. Row-relative offsets exist
only inside the renderer's layout.

### Annotation

Every analytical stage writes one `annotations.tsv` in a single schema:

| column | meaning |
|---|---|
| subject | accession, or `assembly\|contig` for bp |
| space | `aa`, `bp`, or `-` for a whole-gene fact |
| start, end | 1-based inclusive; `-` when space is `-` |
| kind | glyph class: `fill`, `outline`, `band`, `wedge`, `segment`, `triangle` |
| category | what the visualisation table maps to a colour |
| label | text shown in the figure |
| tool | which program made the call |
| score | e-value, probability, or `-` |

`kind` is a closed vocabulary owned by the renderer. Stages emit facts and a
glyph class; colour, opacity, lane and font are rendering decisions made from
`category` at draw time. Clustering fits the same schema (`fill` with
`category = family:N`), so the gene layer is not special.

The extractor's `genes.tsv` and `windows.tsv` are the only other schemas.
Every table is TSV with a plain header line, `-` for missing, `true`/`false`
for booleans. `flags3.schema` holds the dataclasses and does all reading and
writing; no module parses TSV itself.

## Run directory

```
<run>/
    run.tsv        version, start time, command line
    config.tsv     every resolved option as key<TAB>value
    console.log
    input/         copies of the input lists and blast input
    extract/       genes.tsv  windows.tsv  proteins.faa  rna.fna  range_report.tsv
    <stage>/       annotations.tsv  status.tsv  raw/
    figures/
    report/
```

A stage owns its directory and nothing else. Running a stage deletes and
recreates its directory, so a rerun is an overwrite by construction.
`status.tsv` records `status` (`running`, `ok`, `failed`), start time,
seconds, and the error for a failure; `traceback.txt` beside it holds the
full trace. `report/` and `figures/` are derived from the stage directories
and are rebuilt by their own stages.

`config.tsv` is written once by `flags3 run` from the command line. A stage
run later on the directory (`flags3 domains <run>`) reads its options from
there; flags given on that command line override the file for that run only.
Flags remain the interface; the file exists so a rerun needs none.

## Stages

```python
class Stage:
	name = ""
	requires = ()
	optional = False
	def wanted(self, config) -> bool
	def run(self, run, config, out) -> None
```

`requires` names the stages whose `status.tsv` must say `ok`; the runner
refuses to start otherwise rather than guessing. `wanted` is the opt-in
switch, read from config. `optional` decides whether a failure stops the run
or is recorded and stepped over. The runner (`flags3.stage.Runner`) does the
timing, the status file, the directory reset and the console lines, so a
stage body contains only its work.

Stages import `schema`, `run`, `tools` and `log`; never each other. The
pipeline order is one list in the CLI's `run` subcommand. Stages run
in-process; only external tools are subprocesses.

## Package

```
flags3/
    __init__.py     VERSION
    cli.py          subcommands: run, one per stage, redraw, install
    run.py          RunDir, Config, Status
    schema.py       Gene, Window, Annotation
    stage.py        Stage, Runner
    tools.py        external command table
    log.py          console transcript
    stages/         one file per stage
    render/         layout, one function per glyph kind, figure assembly, pdf
    data/           default tools_table.tsv, visualisation_table.tsv, font metrics
```

Python 3.11 or later. Tabs. No docstrings; this file and `User_Guide.md`
carry the explanations.

## Decided, not yet built

- Rendering: a `Layout` is computed once from `genes.tsv` (row → y, bp → x,
  aa → x inside an arrow, clip paths). Each glyph kind is a pure function of
  the layout and its annotations, returning one `<g id="layer-<stage>">`.
- Configuration tables: the package ships defaults; a user copy is merged at
  load time by adding missing rows and never touching existing ones. That
  merge, with `pip install --upgrade`, is the update mechanism.
- Installers: one `flags3 install <tool>` driven by a registry, replacing the
  eight shell scripts.
- Report: new human tables designed around the schema, plus a `legacy/` set
  reproducing the FlaGs2-era files for users who rely on them.
- Output-file compatibility with 2.3.0 is not preserved.

## Fetch and extract

`fetch` turns the input lists into two tables: `genomes.tsv` (assembly,
source, and the four file paths) and `queries.tsv` (query, assembly, the
accessions IPG says the query goes by in that assembly — identical
sequence by IPG's definition, never aligned locally — a status, and `via`:
how the query was placed), plus
`failures.tsv` for everything that went wrong on the way (unreachable IPG
chunks, download errors, remaps, cross-database exclusions). Resolution and
download are one stage because both answer "where are this query's genome
files".

### The genome directory is a cache

2.3.0 had `-tmp` (download here, delete after), `-k` (keep) and `-ul` (look
here, never download here). Rerunnable stages need the genomes to outlive
the run, so there is one directory, `-gd/--genomes`, default
`~/.flags3/genomes`. Fetch looks there first; what is missing is downloaded
into it; nothing is ever deleted. Files are downloaded to a `.part` name and
renamed into place, so two runs can share the directory without a lock: a
half-written file is never visible under its final name. Cached files this
run needs are checked before use (gzip streams are read to the end); a
truncated file is deleted and downloaded again. No checksums are kept.

`--no_cache` sets the run's genome directory to `<run>/genomes/` before
the config is written; fetch and every later stage read that path from
`config.tsv`, so nothing else knows the difference.

Nothing is deleted automatically, but the cache keeps enough to let an
owner prune it. `GenomeCache.files` sets the atime of every cached file it
hands to a run to now, leaving mtime alone (`os.utime(path, (now,
st_mtime))`, errors ignored so a read-only cache still works): atime is
"last used", mtime is "downloaded", and the convention holds whatever the
filesystem's `relatime`/`noatime` mount option. `flags3 cache [DIR]`
(`cache.py`) reads the index back through `GenomeCache`, groups each
genome's slot files, and reports count, size and the age range of last
use; `--prune DAYS` deletes every genome whose newest atime or mtime is
older than DAYS days, all of its slot files together, `--dry-run` only
lists them. Pruning needs no lock against running jobs: a run touches a
genome in `files()` before reading it, so a genome in use is at most
seconds old to the pruner. The web service runs the prune nightly from a
timer; the command-line default is to never prune.

The API key comes from `-api` or, when that is absent, from the
`NCBI_API_KEY` environment variable (`ncbi.api_key(config)`, the one place
all three users of the key ask). The variable exists because a run writes
its command line and options into `run.tsv`, `config.tsv`, the run summary
and the digest, and the command line is visible in the process list: a
service that hands run directories to its users must not put a key there.
The environment value is read at use and never stored in the config.

An invalid `-api` key makes NCBI answer every request with HTTP 400, which
is indistinguishable from a bad accession unless you look for it: the first
400 while a key is set drops the key, warns, and retries without it, so a
mistyped key costs a warning and some speed instead of a whole run's
resolutions.

An IPG lookup carries up to 200 accessions, and NCBI answers the whole
request or none of it — one suppressed or malformed accession returns
HTTP 400 for all 200. A failed chunk is therefore split in half and retried,
recursively, until the failure is isolated to single accessions; only those
are recorded as errors. The cost is paid only when something fails.

### Resolution order

- A bare protein goes to IPG, which chooses the assembly (`-m` many,
  RefSeq first, `-nc` to stay in the protein's own database); then the cache
  is checked for that assembly. 2.3.0's `-ul` did the reverse, taking
  whichever local genome contained the protein, which would let a growing
  cache change an assembly choice between runs. That behaviour is opt-in:
  under `--offline` for everything, or under `-lf/--local_first` for the
  bare queries the directory's protein files contain, the rest still going
  to IPG in the same run.
- A paired query uses its assembly as given. Under `-rm/--remap` IPG is asked
  about it too: if the protein is in that assembly under another accession,
  the alias lands in `queries.tsv` and extract matches on it; if IPG says the
  protein is not in that assembly at all, IPG's first choice replaces it and
  `failures.tsv` records the remap. That is 2.3.0's fetch-extract-fetch
  retry loop done in one pass.
- A version-less assembly (`GCF_000422825`) matches a versioned cache entry
  by prefix and the row is named after the cache entry.

### What gets downloaded

Each stage declares `needs` (`"rna"`, `"genome"`); `run` writes the union
over wanted stages into `config.tsv` as `fetch.slots`. GFF and protein FASTA
are always fetched. Fetch never learns a stage's name, and a stage never
learns how a file arrived. MGnify offers no RNA FASTA; extract cuts RNA
sequences from the genome FASTA when it has one.

`fetch` chooses the client by the accession alone (`Fetch._source`):
`MGYG…` is MGnify, an INSDC sequence or WGS-set accession (`ena.is_ena`)
is ENA, everything else is NCBI. ENA is a third source beside the other
two, not a mirror of NCBI: it serves the INSDC record under the
submitter's annotation and never a RefSeq (`GCF_`, `WP_`) view. One
download per genome — the EMBL flat file from the Browser API, or the
`.dat.gz` set file from the WGS FTP area — carries sequence and features
together, so `ena.EmblRecords` writes all four slots from it at once,
whatever the run asked for, and the flat file is deleted; the cache then
holds `ACC.gff.gz`, `ACC.faa.gz`, `ACC.fna.gz` and `ACC.rna.fna.gz`, which
`GenomeCache` already recognises. A WGS set is cached under its set id
(`CABHOY01`), so a row named by the master accession is renamed to it on
the next run exactly as a version-less `GCF_` is. The GFF is written in
the NCBI shape `genome.GeneTable` reads: one `region` line per record
(`Is_circular` from the ID-line topology), CDS lines with `protein_id`,
`locus_tag`, `product` and `pseudo`, RNA lines by feature type. INSDC
`gene` features are not written at all except for a `/pseudo` gene that
has no CDS or RNA child, which becomes a `gene_biotype=pseudogene` line
so the pseudogene is drawn; those orphan lines go at the very end of the
file, after every record, because `GeneTable` pairs a gene line with
whatever CDS or RNA follows it in the file and sorts by position
afterwards. The protein FASTA is built from `/translation` with the OS
organism in brackets for `ProteinFasta`; the RNA FASTA is always written,
empty when the record annotates no RNA, so that an RNA-less genome is not
refetched on every `-cr` run (an empty gzip file passes `net.intact`).
Only the protein FASTA is withheld, when the record has no translated
CDS, so that the genome is reported unusable rather than silently empty.
Bare ENA accessions in the input list are refused in `fetch._resolve`
before IPG is asked, and `-rm` never sends an ENA-paired query to IPG,
since a remap could only move it to NCBI.

`net.py` holds the rate limiter (5/s, 10/s with an API key), the retrying
session and the atomic download. `ncbi.py` holds IPG, the `XP_` BioProject
path and the partitioned FTP layout; `mgnify.py` the API v2 lookup;
`ena.py` the accession patterns, URLs and the EMBL normaliser. Tests
replace the two network seams (`IpgMapper._fetch_ipg`, `NcbiGenomes.listing`
and `.stream`) with recorded responses and run offline.

`extract` reads those two tables and nothing else. Per assembly it parses the
GFF once (`genome.GeneTable`: genes sorted by contig and start, a running
maximum of gene ends per contig so a bp range can walk left without scanning
the whole contig, and pseudogene/RNA handling inherited from 2.3.0), then cuts
one window per query and writes:

| file | content |
|---|---|
| `genes.tsv` | the neighbourhood, one `Gene` per row and gene |
| `windows.tsv` | per row: neighbourhood span and scan span, both absolute |
| `rows.tsv` | per row: the accession that matched, contig, strand, species |
| `unmatched.tsv` | queries with no row and why |
| `range_report.tsv` | how much contig was available and reached, up and down |
| `proteins.faa`, `queries.faa`, `rna.fna` | sequences; queries keyed by row id |
| `scan_genes.tsv`, `scan_proteins.faa` | genes inside the scan range, when `-sr` is set |

Three changes from 2.3.0, all deliberate:

- `strand` is the gene's true strand. 2.3.0 stored it flipped relative to the
  query so the renderer could ignore strands; that is a layout decision and
  now happens in the layout. `offset` is still query-relative (negative is
  upstream in the query's reading direction), because it is a fact about the
  neighbourhood, not about the drawing.
- The scan span is one per row, from `-sr` plus `-sm`, or the whole contig
  without `-sr`. The per-tool `scan_range` column of the tools table no longer
  changes it; a tool that must see the whole genome reads the genome file.
- RNA sequences are written whenever a source is available. Downloading the
  RNA FASTA is still opt-in at fetch time; extract writes what it finds.

Merging overlapping scan spans across rows of one assembly is the scanning
stage's business, not the extractor's.

## Clustering

A family is a connected component of a graph whose edges mean "these two
sequences are homologous"; only the edge-finding differs between methods,
which is why `cluster.py` has one `connected_components` and three small
`Clusterer` subclasses (jackhmmer and nhmmer through pyhmmer, mmseqs through
the tools table). Components are taken on the symmetrised graph, so a hit in
either direction joins two sequences and a sequence never lands in two
families. The method is a row of the tools table (`-cm`), and every setting
(iterations, inclusion E-value, chunking, mmseqs sensitivity) lives in that
row's `options` column; there is no `-e` or `-n` any more.

The jackhmmer row sets `incE` and `incdomE` to 1e-10, FlaGs2's values. FlaGs3
1.0 to 2.3.0 ran at `incE` 1e-3 with HMMER's default `incdomE` of 0.01, which
admits weak partial hits as family edges and lets marginal domains into the
iterated profile; on the fusion case that raised the question the two
settings gave identical families (every edge below 1e-42), but on promiscuous
domains the looser setting joins families FlaGs2 keeps apart. `-ce` sets
both thresholds together.

jackhmmer calls carry many queries at once (`chunk`, `chunks_per_worker`),
which is the fix for the per-call memory growth that 2.3.0 hit on dense
subfamilies. mmseqs writes its input and hit table under `cluster/raw/`.

Two stages share the code. `cluster` runs on `extract/proteins.faa`;
`cluster_rna` runs on `extract/rna.fna` under `--cluster_rna`, declares
`needs = ("rna",)`, and groups RNAs that have no sequence by product name.
Each writes:

| file | content |
|---|---|
| `families.tsv` | family number, label, size, occurrences across rows, members |
| `hits.tsv` | per accession: its family and the accessions it hit |
| `annotations.tsv` | one `fill` per member of a labelled family, `category = family:N` |

Labels follow 2.3.0: a family is labelled only if its members occur more
than once across rows; labelled families are ordered by occurrence count;
a family holding a query is `Q<n>`, an RNA family `R<n>`, the rest `1, 2, …`.
Within a query family the proteins that were in the input list carry `Q`
and every other member — a homologue met as someone else's flanking gene —
carries `q`; same colour and number, the case says which arrows are queries.
Unlabelled families get no annotation, so the renderer draws them in its
default style without knowing why. Family numbers in `families.tsv` are
ordered by size and are stable identifiers; labels are what the figure shows.

Verified against the 2.3.0 reference run: the same 130 families, the same
label on every gene, and the same hit set for every accession.

## Tree

`tree` aligns `extract/queries.faa` with mafft, trims with trimal (or an
internal gap-threshold trim when trimal is absent and the mode is `gt`),
and builds the tree with VeryFastTree or, under `--iqtree`, IQ-TREE with
ModelFinder and 1000 ultrafast bootstraps. It is wanted under `--tree`,
`--iqtree` or `--tree_order` and is optional: fewer than three queries or a
missing binary is recorded in `tree/status.tsv` and the run continues.

Outputs: `tree.nwk`, `alignment.aln`, `trimmed.aln`, `commands.txt`, and
`leaves.tsv`, the midpoint-rooted, ladderized leaf order as `position`,
`row_id`. Anything that wants rows in tree order reads `leaves.tsv`; nothing
re-parses the Newick to decide an order. Intermediate files live in
`tree/raw/`.

## The home directory

Everything FlaGs3 keeps between runs lives under `~/.flags3/` (`home.py`):

```
~/.flags3/
    genomes/            the genome cache (-gd overrides)
    db/pfam/            Pfam-A.hmm (pressed), Pfam-A.clans.tsv.gz
    db/interpro/        interpro_metadata_processed.tsv(.gz), optional
    tools/              binaries the installer downloads (mmseqs, ...)
    envs/               conda environments the installer creates
    tools_table.tsv     the user's overrides, written by the installer;
                        read by default when it exists (--tools overrides)
```

Defaults that used to be "next to FlaGs3.py" or "./pfam_db" now point here,
so a run behaves the same from any working directory and the package
directory is never written to.

## Domains

`domains` (`-d`) scans `extract/proteins.faa` with pyhmmer against one or
more HMM sources (`-db`, repeatable; a `.hmm` file, pressed or not, or a
directory of `.hmm` files such as DefenseFinder's profiles). Models that
carry a gathering threshold are scored by it; the rest use `-e`.
`-hc` drops hits that cover too little of the protein or of the model, per
source or for all. Profile names with a `__` separator (`Cas__Cas9`) get a
`group` (`Cas`).

Outputs: `domains.tsv` (protein, database, domain, group, Pfam accession,
clan, span, E-value, and the InterPro columns when the metadata table is
present) and `annotations.tsv` with one `wedge` in `aa` space per hit.
`category` is the clan when `-cl` is given, otherwise the group, so the
renderer colours by clan or by domain without knowing which was chosen;
`label` is the profile name; `tool` is the source's name.

The family column 2.3.0 put in `_domains.tsv` is not here: joining families
onto domains is the report stage's job, and this stage does not depend on
clustering.

## Installing tools: `flags3 install`

One command replaces `build.sh` and the eight installer scripts. It manages
what FlaGs3 owns under `~/.flags3/` and nothing else: the Python
environment FlaGs3 itself runs in is the user's (`pip install flags3`).

`flags3 install` lists the components and their state; `flags3 install
core pfam`, `flags3 install --all` (everything downloadable), `flags3 install
signalp ~/signalp-6.tar.gz` (a component that takes a file), `--update`
refreshes installed ones.

A tool already on PATH is used as it is: `core` locates each binary
through its tools-table row and then `shutil.which` before building
anything, which is how a conda environment made from the shipped
`environment.yml`, a Homebrew install or a cluster module are picked up.
What is missing comes from bioconda through micromamba — the one on PATH
if present, otherwise one 18 MB static binary the installer downloads into
`~/.flags3/tools/`; an existing conda is neither used nor touched. Each
built component is one environment under `~/.flags3/envs/`, so components
update independently and a broken one is deleted by removing a directory.
MMseqs2 is the static release binary from GitHub, as in 2.3.0, not a conda
package. On Darwin `DYLD_LIBRARY_PATH` is unset for the installer's
subprocesses, as `build.sh` did; environments are built for the native
platform, and only if that solve fails on an arm64 Mac is the same
command retried with `--platform osx-64`. Databases go under `~/.flags3/db/`. Every component finishes by
writing its rows into `~/.flags3/tools_table.tsv` with absolute binary paths
through `Tools`, so nothing depends on an environment being activated. The
run reads that table by default.

| component | what it does |
|---|---|
| `core` | one env with mafft, trimal, VeryFastTree, IQ-TREE, BLAST+; rewrites their rows |
| `pfam` | Pfam-A.hmm and clans from EBI, pressed with pyhmmer; or from a file you give |
| `interpro` | copies the lab's metadata table into place (not downloadable) |
| `defence-hmm` | DefenseFinder profiles from the latest GitHub release, for `-db` |
| `mmseqs` | MMseqs2 release binary under `~/.flags3/tools/`; rewrites the three mmseqs rows |
| `genomad` | bioconda env pinned to `genomad>=1.11`, plus its database download. geNomad changed Keras major version in 1.9.0; an old geNomad with Keras 3 fails with "Cannot convert 'N' to a shape", a new one with Keras 2 with "cannot import name 'Layer'", and the old recipes lack the upper pin that would stop the solver pairing them — pinning geNomad itself lets its own requirements choose Keras and TensorFlow |
| `padloc` | bioconda env plus its database download |
| `defensefinder` | env with Python 3.10 and hmmer, then `pip install mdmparis-defense-finder` as 2.3.0 did (the bioconda package resolves onto a Python without a working MacSyFinder), then `defense-finder update` |
| `sismis` | env with hmmer, `pip install sismis` |
| `deeptmhmm` | DeepTMHMM2 (MIT, `fteufel/DeepTMHMM2`) in its own env via pip from GitHub, weights fetched by a warm-up prediction; replaces the licensed DeepTMHMM 1.0 package |
| `signalp` | licensed: env built from the package you downloaded |

A component is a class with `installed()`, `install(source)` and
`update()`; the conda-backed ones differ only in package list, binary name
and command template (`CondaTool`). Components that take a file accept it
in place of a download, which is also how the tests install a one-model
Pfam and a two-file DefenseFinder tarball without network.

The geNomad database path goes into the `options` column of its row as
`db=…`, the same place clustering keeps its settings, rather than the
`directory` column 2.3.0 used for it.

Not verified in the sandbox: bioconda package resolution (the sandbox cannot
reach conda channels), the Pfam and DefenseFinder downloads, and whether
Sismis' PyPI package needs more than hmmer beside it. The micromamba
bootstrap itself was run for real.

## Scanning windows: sismis, genomad

Tools that read sequence rather than genes get one window per row, cut from
the genome FASTA. `windows.tsv` carries three spans per row: the
neighbourhood (`lo..hi`), the analysed span (`scan_lo..scan_hi`, the query
plus `-sr`), and the cut span (`cut_lo..cut_hi`, the analysed span plus
`-sm`, so a system straddling the edge is called whole). Overlapping cut
spans on one contig are merged (`windows.merge`), and `windows.Batches`
writes them as FASTA batch files of at most 200 Mb each with records named
`w0, w1, …` and a `cuts.tsv` beside them that maps each record back to
assembly, contig and offsets. A hit in record coordinates is placed with
`Cut.place`, which also decides `full` (inside the analysed span) or
`partial` (reaching into the margin).

Each scanner can have its own span — `-ts tool=SPAN` per run or `span=`
on its row — in bp each side of the query or `contig` for the whole
contig. The stage recomputes that scanner's windows from the query
coordinates in `genes.tsv` (`windows.respan`, the same arithmetic as the
extractor's `scan_span`, with `-sm` as margin) before the ordinary
merge-and-batch path; a tool without a span follows `-sr`. Other contigs
of the assembly are never scanned: geNomad classifies each sequence on
its own, so they would add nothing to the query's contig. Defence has no
span of its own: it follows `-sr` or the neighbourhood, since systems more
than a few genes from the query are not what the figure is about.

`scan.WindowScan` is the stage base: it resolves genome files, cuts and
batches, runs the tool per batch, places the hits, and writes
`annotations.tsv` (`band` in `bp` space, `category` = the called type),
a report table with the tool's own columns passed through under a prefix,
and `diagnostics.tsv` per assembly. A subclass supplies the tool name and
`scan_batch`, which runs the command and parses its output into `Hit`s in
record coordinates. `Sismis` is one such subclass; `Genomad` will be the
second. Each stage cuts its own windows under its own `raw/`; 2.3.0 shared
the cut files between tools, which saved a few seconds and broke the rule
that a stage owns only its directory.

Verified: the 27 cut windows are identical in coordinates and sequence to
the 2.3.0 reference batch, and placing the reference run's two Sismis
clusters through `Cut.place` reproduces their absolute coordinates and
coverage.

## geNomad, defence systems, TM and signal peptides

`genomad` (`-gn`) is a second `WindowScan`: the same cut windows, a
different parser. The band's `category` — hence its code, colour, legend
entry and summary line — is what geNomad called: the last named viral rank
(`Caudoviricetes`) or the plasmid type (`conjugative plasmid (AMR)`), as
in 2.3.0; the coarse kind (`virus`/`plasmid`) is a column of
`mobile_elements.tsv`. Its row carries `batch_mb` (default 50), the size of
each FASTA batch it is called on, and `splits`, passed as geNomad's own
`--splits` to divide the marker search. Batching caps the query-side
memory (translated ORFs, per-thread k-mer tables, prefilter result
buffers); `splits` caps the DB-index side. A 766-window, 89 Mb batch at
22 threads peaked around 20 GB and was killed by the OOM killer on a
laptop with a browser open; 50 Mb is chosen from that measurement, and a
signal-9 death is reported with a pointer to the two options. The
database path is the `db=` option of the genomad row, which
`flags3 install genomad` writes, or `-gdb`.

`defence` (`-df`, `-pl`) runs on genes rather than windows. With `-sr`
set it takes the protein-coding genes of the scan span (`scan_genes.tsv`,
`scan_proteins.faa`), so a system that straddles the edge of the drawn
neighbourhood is called whole, as it is for the sequence scanners; without
`-sr` it uses the neighbourhood genes, as 2.3.0 did. Each row's set
becomes a synthetic replicon `r<n>` in one GFF
and one FASTA under `defence/raw/`, DefenseFinder and PadLoc run on those,
and their calls are mapped back through the `r<n>_<order>` tags to real
accessions and coordinates. A system both tools call on the same genes with
the same name is one row with `called_by = defensefinder,padloc`. Outputs:
`defence.tsv`, `diagnostics.tsv` (one line per tool), and `band`
annotations whose `tool` column carries the caller list.

`features` (`-th`, `-sp`) runs DeepTMHMM and SignalP 6 on the neighbourhood
proteins, on BioLib by default or locally with `-lth`/`-lsp` and the tools
table. On BioLib each tool is one job for up to 2,000 (DeepTMHMM) or 1,000
(SignalP) proteins, submitted with `blocking=False` so both tools queue at
once; 2.3.0 sent batches of 25, each paying a queue wait. Scanners have a
`start`/`finish` pair so a local run and a cloud job share one shape. Both
the cloud app (`DTU/DeepTMHMM2`, arguments `<fasta> results --simplify-io`
as its `biolib/run.sh` expects; `--tmhmm_app DTU/DeepTMHMM` selects the
1.0 app with its `--fasta` syntax) and the local predictor are DeepTMHMM2
with `--simplify-io`, whose 3-line output
uses `S`, `M`, `B` as DeepTMHMM 1.0 did, plus `R` (reentrant), `F`
(interfacial) and `>` (transit peptide), which are not drawn. DeepTMHMM's
own signal-peptide calls are used only when SignalP is not requested. Outputs: `features.tsv` and annotations in `aa` space:
`segment` for a transmembrane region (`category = tm`), `triangle` for a
signal peptide (`category = signal`).

Every optional stage fails softly: a missing binary, database or package is
recorded in the stage's `status.tsv` and the run continues. With all ten
stages registered the pipeline is `fetch, extract, cluster, cluster_rna,
tree, domains, features, sismis, genomad, defence`; `fetch.slots` comes out
as `genome,rna` when the window scanners and RNA clustering are on.

## Figures

`figures` is the last stage and the one `flags3 figures <run>` reruns. It
reads only the run directory: `extract/genes.tsv`, `windows.tsv` and
`rows.tsv` for geometry and labels, `tree/leaves.tsv` and `tree.nwk` for
order and the tree panel, and every `<stage>/annotations.tsv` whose stage
is `ok`. It imports no stage module; a stage that isn't there is a layer
that isn't drawn.

### Layout, once

`render/layout.py` computes, for a figure's rows, everything the layers
share: y per row, x per contig base (`x(row, bp)`), the arrow polygon per
gene, the residue-to-pixel mapping inside an arrow (`x_in_gene`), and one
clip path per arrow. The strand flip lives here: a row whose query is on
`-` is mirrored so the query points right, and `drawn_strand` says what a
gene looks like after the mirror. Rows are in tree order when the figure
carries a tree, else input order (extract keeps input order).

### Layers, one function per glyph kind

`render/layers.py`: `draw_genes` (the arrows, filled from the cluster
layer's `fill` annotations or grey), `draw_bands` (`band`: a hatched
rectangle across the called span drawn behind the genes, 5 px strokes with
5 px gaps in the category colour, written as plain `<line>` elements
inside a clip path rather than as an SVG `<pattern>`, because every
renderer draws clipped lines the same way whereas patterns were rasterised
into a washed-out tile by cairosvg and are outside the vocabulary of the
PDF writer that replaced it; each band stage hatches at its own angle
— sismis 45°, genomad −45°, defence horizontal — so overlapping calls
cross rather than hide each other, and the row height does not grow with
the number of tools; the band codes `S1`, `M1`, `D1` of a row are written
after its last gene in their colours),
`draw_wedges` (`wedge`, clipped to the arrow), `draw_features` (`segment`
hatch and `triangle`), `draw_outlines` (re-stroke arrows that carry
overlays), the label placers, and the row labels. Each returns one
`<g id="layer-<stage>">`, so a layer can be found, hidden or replaced in the
SVG. Z-order is fixed: band hatches, genes, domain wedges, outlines, protein
features, text. Transmembrane hatching is clipped to its arrow; the
signal-peptide triangle is not clipped and is drawn above the outline at
the true N-terminal position, so it is never cut by the arrow's edge. A bp annotation is clipped to its row's neighbourhood span.

Labels above a row (family numbers and domain codes) are laid out in one
line by measured text width: a label that would overlap the previous one
is pushed right until it clears it. The gene area starts where
the longest *label-plus-its-own-genes* row needs it, not where the longest
label ends: a row with a long species name and few upstream genes lets its
label run under the space other rows use for genes, which keeps the figure
narrow.

### Style

`render/style.py` reads `visualisation_table.tsv` (shipped in
`flags3/data`, `-f` overrides): one figure per row, with `layers` (stages
to draw), `mode` (versatile or classic), `tree`, `numbers`, `palette`
(bright, pastel, classic, colourblind, monochrome), `monochrome` (grey gene
fills only, so bands stand out), and geometry columns that fall back to the
mode's defaults. `tree` is `0`, `1` or `optional`: `1` makes the tree part
of what the figure is, so a run without one skips it (`tree` without its
tree would be `classic` again); `optional` draws the tree when there is one
and the same figure in input order when there is not. `all-in-one` is
`optional`, because it is the one figure that holds everything a run asked
for, and a run that asked for no tree asked for the rest all the same.
Nothing else changes for it without a tree: `Layout` already gives the
tree no width when the run has no Newick, and such a figure is split into
parts like any other. A figure is drawn when any of its non-cluster layers has
data; a legend panel lists only the categories that figure (or part)
actually drew. `Colours` assigns each stage's categories — and so the codes `1, 2, …`,
`S1, S2, …` — in order of occurrence count by default (`numbering =
occurrence`; `appearance` restores first-seen order); the `bright` and `pastel` palettes step the hue by the
golden angle rather than sweeping it, so categories numbered next to each
other — which on a domain figure are usually neighbours on the same gene —
get hues far apart, and after seven entries the value drops so the second
lap is told from the first; `colours.tsv` in the run directory (`stage, category,
colour`) overrides single entries, opt-in.

The band stages share one colour sequence. `Figure._band_tables` walks
`BAND_ORDER` over every band stage the run has — not only the ones the
figure draws — and gives each stage's categories the palette entries after
those the earlier stages took (`Colours.assign(stage, annotations,
offset)`). Restarting the palette per stage made `S1`, `M1` and `D1` the
same red, which reads as "the same thing" on a figure that shows them side
by side. Because the walk covers the whole run and not the figure, a system
has one colour in `defence.svg`, `genomad.svg` and `all-in-one.svg` alike.
Family and domain colours are separate sequences as before.

Family numbers come from the cluster layer's labels and are placed above
the arrows in versatile mode, inside them in classic mode; on a figure that
also draws domains, plain numbers get a `G` prefix so they don't collide
with the domain codes. Domains are numbered per category and listed in the
Domains legend panel; bands carry `S1`, `M1`, `D1` codes with their panels.

`-pcl/--protein_clusters_legend` adds a "Protein clusters" legend panel,
drawn first, to a figure that is in versatile mode and prints family
labels (`numbers` true) — the shipped `neighbors` and `all-in-one`. The
rule is the one that makes the panel readable at all: its entries are keyed
by the label printed above the genes, so a figure that prints no labels, or
prints them inside the arrows as classic mode does, has nothing to key on.
`Figure._cluster_entries` groups the figure's own genes by label (a
subfamily is whatever label the cluster stage gave, `2a` and `2b` apart),
counts each product name once per gene drawn, and joins the names by
falling count, ties by name; a label whose genes carry no product says so.
Entries are ordered by label — query family, then by number and subfamily
letter — not by the colour table, whose occurrence order would scatter
them. On a figure that also draws domains the plain numbers take the same
`G` prefix they have above the genes. A part of a split figure lists only
the families in its rows. Legend panels are laid out in columns as wide as
their longest entry; when one entry is wider than the figure, `_legend`
reports the width it needs and `render` widens the SVG, so a long product
line is not cut off at the page edge. The flag is off by default: the
`protein_clusters_legend.txt` companion already holds this and more.

Beside the figures, `figures/` gets companion files written by the same
stage from the same data: `legend.tsv` (stage, code, name, occurrences —
every domain and band code used across the run's figures),
`protein_clusters_legend.txt` and `rna_clusters_legend.txt` (the `_outdesc`
layout: label(occurrences), accession, product per cluster, members ordered
by subcluster letter, then bridges, then `?`, and by occurrence within a
letter), `systems.tsv` (one line
per drawn band: stage, code, system name, assembly, contig, span, the rows
it overlaps, the genes inside it as `accession(label)`, and their
products), and `systems_summary.txt` (per band stage: how many of the
run's neighbourhoods carry a system, then each type with the number of
neighbourhoods and of calls). Codes there are assigned over the whole run with the first
figure's numbering, so they match what the figures show.

Files in `figures/` and `report/` are named with the run's start time
(`RunDir.stamp`, `YYMMDD_HHMMSS`) unless the run was made with `-nt`, in
which case names are plain and stable for scripts. Stage tables are never
stamped; stages address each other by fixed names.

Figures taller than `-fh` are split by rows into SVG parts; a figure with a
tree panel is never split. The PDF of a split figure is one file rendered
from the whole figure, since PDF has no height limit — the limit is the
browser's.

A band is drawn behind its genes with a margin (`band_margin`, 6 px) above
and below the arrow. That margin is all that is visible of a system that
spans exactly its genes, so it is deliberately wider than the gene outline;
a legend entry with no visible band on the page means the band lies
entirely under a gene, not that it failed to render.

### PDF

`--pdf` is written by `render/pdf.py`, a translator from the SVG the
renderer emits to a one-page PDF, with no dependency beyond the standard
library. The renderer uses a closed vocabulary — `g`, `rect`, `polygon`,
`line`, `circle`, `text` and `clipPath`, with `stroke`, `stroke-width` and
`stroke-opacity` inherited from `g` and `fill`, `font-size`, `font-weight`
and `text-anchor` on the element itself — and the writer draws exactly that
and nothing more: rectangles become `re`, polygons `m`/`l`/`h`, circles
four Bézier arcs, clips `q … W n … Q`, stroke opacities one `ExtGState`
each. Text is set in the standard-14 Helvetica and Helvetica-Bold, which
no PDF viewer needs to embed and whose metrics are the `CHAR_WIDTH` table
in `text.py`, so a `text-anchor="middle"` label is centred by the same
arithmetic the layout used. One SVG pixel is one PDF point. Until October
2026 this was cairosvg; it went because `cairocffi` loads a native
`libcairo` at import, which pipx cannot install and macOS does not ship,
so `--pdf` needed `brew install cairo` and often a `DYLD_FALLBACK_LIBRARY_PATH`
on top. Two failure modes are deliberate: an SVG element the writer has no
method for raises, because it means a layer started emitting something new
and the writer must learn it (the tests render every figure kind to PDF, so
this surfaces before a release); a character outside WinAnsi, which the
standard fonts cannot show, is written as `?` with one warning per figure
naming the characters, because that is the user's organism name, not a
defect. The three converters 2.3.0 tried as fallbacks are gone.

## Report

`report` joins the stage tables into what a person reads, and is the only
stage that reads several other stages' outputs. It runs before `figures`
and is rerun with `flags3 report <run>`.

`report/`:

| file | content |
|---|---|
| `neighbourhoods.tsv` | one line per row and gene, with family label, true strand, product and the domain names on that protein |
| `queries.tsv` | one line per input query: assemblies, rows found, status or reason |
| `families.tsv` | protein and RNA families with a representative product |
| `flanking.faa`, `queries.faa`, `all.faa` | sequences under the one header convention: id, space, description |
| `run_summary.txt` | version, command, counts, and each stage's status and seconds |
| `digest.md` | with `-dg`: the whole run as one compact document (below) |

The FASTA convention: the id is the identifier the tables use (accession,
or `query|assembly` for a row); the product or species follows after a
space in the description field. No `|product` suffixes.

### Plasmid replicons

`plasmidfinder` is a `WindowScan` like the others, with two differences. Its
tool row is plain `blastn` against the CGE replicon database, so there is no
PlasmidFinder installation and no kma: the installer clones `plasmidfinder_db`,
concatenates its `.fsa` sets into one `replicons.fsa`, runs `makeblastdb`, and
records the clone's commit and date in `commit.txt`, which becomes the database
version in `versions.tsv`. Its row carries `span=contig`, so it scans the whole
contig each query sits on and nothing else.

The second difference is the glyph kind. A replicon hit locates a rep gene,
which is not the extent of the plasmid, so the hit is emitted with
`kind="verdict"` and read as a statement about the contig. `RunData.placement`
returns `whole` for any `verdict` annotation, which is how the figure, the
report split and the digest all treat it, and `verdict_label` gives the text to
print. geNomad's whole-sequence rows reach the same place by the older route,
the empty `genomad_coordinates` column, and `whole_calls` now returns a map from
that key to the word to print rather than a bare set.

A `verdict` annotation is drawn whenever its layer is on a figure; the `-cv`
gate applies only to geNomad's inferred whole-sequence rows, whose meaning
depends on how much of the contig geNomad saw. A band stage with nothing drawn
no longer leaves an empty legend header, which `plasmidfinder`, never drawing a
band, would otherwise always do. The `plasmids` figure carries the layer on its
own and `all-in-one` includes it.

Those words replaced the `W1`, `W2` codes: the side label is the call itself,
`IncX3` or `plasmid` or `virus`, and the legend panel is written only where the
descriptive name differs from the printed word. A code plus a legend lookup was
two steps to read one fact.

The header parse is the fragile part, and it is deliberately the dumbest rule
that fits the database: the replicon type is everything before the first
underscore, and the whole header is kept verbatim as the `pf_sequence` column
rather than sliced for an accession. The file mixes conventions —
`IncHI2_1__BX664015` separates the accession with two underscores,
`IncHI1B(R27)_1_R27_AF250878` with one, `repUS28_repE(pQY182)_AP013037` carries
no version number, and `repUS25_1_LMIVRS16815(pLMIV)_NZ_CM001470` ends in an
accession that itself contains an underscore — so any rule that parses further
to the right breaks on one of them. No type in the 488 sequences contains an
underscore, which is what makes the first-token rule safe; if that ever changes,
unrelated replicons would silently merge under one name, so the parse is
unit-tested against every header shape the database currently holds.

### Digest

`digest.md`, written by `digest.py` when `-dg` is given, is the run as one
document: a `## Read` block defining every code and column, `## Families`
and `## Systems` as the keys, then per query the genus spread, a
`conserved:` line (which family sits at which offset, in how many
neighbourhoods, and in how many of those on the query's strand), `dev:`
lines, and every neighbourhood as three lines — identity, the genes as
`offset accession(family)strand`, and gaps plus the systems covering them.
It adds no analysis the tables do not already contain; it precomputes the
comparisons across neighbourhoods that are tedious by eye, and states the
products and domains once per family instead of once per gene, which is
what keeps an 81-neighbourhood run near 40 kB.

A `dev:` line is the exception to a pattern the rest follow: a family
holding an offset in at least 75 % of a query's neighbourhoods, a strand
shared by at least 75 % of the neighbourhoods holding it, or a system band
present in at least 75 % or at most 25 %. Each names the odd neighbourhood
and what it holds instead. Both thresholds and the 2-and-25 % floor for
`conserved:` are module constants.

The format was settled by testing: an earlier prose-and-table version was
pasted into several assistants along with a run carrying three planted
anomalies (a eukaryotic domain where a conserved family should be, a
flipped strand, a pseudogene in a restriction-modification system). Without
`dev:` lines no model found more than one, including on the compact form,
although every model decoded the notation correctly; with them, all three
were named. The conclusion the file is built on is that a reader — human or
model — reads what is stated and does not scan 800 gene rows for the one
that differs. The last line of `## Read` records the boundary the document
exists to keep: what FlaGs3 computed, versus what a reader adds.

`report/legacy/<run>_*` reproduces the 2.3.0 files for people and scripts
that depend on them: `_operon.tsv` (with the query-relative strand of old),
`_clusters.tsv`, `_outdesc.txt`, `_speciesInfo.txt`, `_QueryStatus.txt`,
`_flankgene_Report.log`, `_accessionIssues.txt`, `_rangeReport.tsv`, and
the three FASTAs with unwrapped sequences and `accession|product` headers.
Checked against the reference run: byte-identical, except that queries are
listed in input order where 2.3.0 listed paired lines first.

Found while porting: 2.3.0's `_clusters.tsv` listed the RNA families twice
(once from nhmmer, once again from the product-name fallback). The legacy
file lists each family once.

## BLAST expansion

`blast` is the only stage before `fetch`. It is wanted when `-bi` names a
starting point or an input list has a line marked `BLAST`; `run` records
the latter in `config.tsv` as `blast_inline` so the stage can decide
without re-reading the lists. It fetches the sequence of an accession
through Entrez, runs QBLAST (remote) or the tools table's `blastp` row
(local), dedupes hits by version-less accession, and writes `hits.tsv` and
`accessions.txt`. `fetch` reads `accessions.txt` when the stage is `ok` and
appends its accessions as bare queries after the list's own, skipping any
the list already has. Nothing else knows BLAST happened; a rerun of `fetch`
on the directory picks the accessions up again.

`-bh` is per starting point: each query gets its own search with that many
target sequences, and the hits of all searches are merged without
duplicates. A caller that wants a total — the web service allows 50 hits a
job — divides before calling.

`-bx/--blast_exclude` passes `-negative_taxids` to the local `blastp`,
after the tools-table command and beside `-num_threads`, so it is a
property of the run and not of the tool row. It exists for the one database
most people will install, NCBI's `refseq_protein`, a third of which FlaGs3
cannot use: restricting at search time needs no second copy of a
several-hundred-GB database and no alias file (`blastdb_aliastool` can
restrict to a taxid list but not exclude one). The ids are validated as
digits and commas and handed to BLAST unexpanded; BLAST+ from 2.15 resolves
an id above species level through `taxonomy4blast.sqlite3`, earlier
versions do not, which is documented and not worked around. With `-bm
remote` the option is an error, not a no-op: QBLAST would need an Entrez
query instead, and a filter that silently does nothing is worse than none.

BLAST looks for `taxonomy4blast.sqlite3` in the working directory and in the
directories of the `BLASTDB` variable, not beside a database given by path.
Until 3.10.1 FlaGs3 set neither, so with `-bd /path/refseq_protein -bx 2759`
BLAST+ 2.15 and later printed "requires additional data files" on its error
stream, exited 0 and searched everything; the message was only ever recorded
for a failed command, and the exclusion did nothing. `LocalBlast._environment`
now puts the database's directory first in `BLASTDB` (a database named
without a directory is left to the user's own `BLASTDB`), and a search with
an exclusion whose error stream carries that message raises `BlastError`.
The message, not the presence of the file, is the test: an older BLAST or a
species-level id on a database without the file behaves differently, and
what matters is whether BLAST says it could not apply the filter.

## Proviruses and classifications

geNomad reports two kinds of thing, and only one is an element: a provirus
has coordinates inside the scanned sequence; a classification is a verdict
on the whole sequence. The split is made in the report and the figures,
never in the stage — `genomad/mobile_elements.tsv` and
`genomad/annotations.tsv` keep the 3.0.0 format, so a stage rerun or a
reuse of another run's output stays valid. `RunData.whole` recognises a
classification by the empty `genomad_coordinates` column of the stage's own
table, present since 3.0.0, so existing runs split with nothing recomputed.

`figures/systems.tsv` and `systems_summary.txt` are the figures' legends
expanded and list only what is drawn; `report/mobile_elements.tsv` is the
data and lists every call with coordinates, drawn or not. Classifications
are shown only with `-cv`, as a black `W` code beside the row: a band
implies boundaries a verdict does not have, and the separate numbering
keeps `M` meaning "an element here".

## Extract runs per assembly

Extraction is parsing: a gzipped GFF and a gzipped protein FASTA per
assembly, then a few windows cut from the result. Assemblies are
independent, so each one is a job for a process pool sized by `-c`, and the
job returns only what was extracted — a few hundred records and sequences —
never the parsed tables, which would cost more to pickle than to parse. The
parent merges the results in sorted assembly order, which keeps every output
file byte-identical to the serial version; the test for this stage diffs the
two. With one assembly, or `-c 1`, there is no pool.

## Background stages

A stage that mostly waits on the network can declare `background = True`.
The runner starts it in a thread once its requirements are met and goes on
with the next stages; a stage that declares `barrier = True` (report and
figures) makes the runner join every background thread first. Only
`features` is a background stage: DeepTMHMM and SignalP jobs queue on
BioLib while clustering, the tree, domains and the window scanners use the
cores. CPU-bound stages are not run concurrently with each other on
purpose: each already takes all cores, and running two at once would only
add memory pressure. Rerunning a single stage from the command line is
always synchronous.

## Subfamilies

A family is a connected component of "these two align", which is the
sensitive answer and also the one a fusion protein can lie to: one protein
carrying a ThiF domain and a UvrA/ABC pair joins two unrelated families
into one. Rather than cut the graph by shape (articulation points) or by a
community model (Louvain), the cluster stage uses a fact every hit already
carries — how much of each sequence the alignment covers — and asks the
same question twice at two strictnesses.

- The **family** is unchanged: any hit is an edge.
- A **core group** is a connected component of the full-length graph inside
  the family: an edge counts only when the alignment covers at least
  `subcov` (tools-table option, default 0.6; `-sc` overrides, `0` switches
  the whole thing off) of *both* sequences. Groups of one are not cores.
- A core group whose every member is **contained** in at least half of
  another group's members (the alignment covers ≥ `subcov` of the smaller
  protein) is folded into that group: fragments and truncations join what
  they are fragments of instead of forming a group of their own.
- A family with two or more cores after folding is split. Cores are
  lettered by size (`a`, `b`, …); a member's label is its family label plus
  its letters: its own core, plus every other core it *contains* a member
  of — unless 95% or more of its core-mates hold that core too, in which
  case the held group is a fragment of what the whole core shares and the
  letter would say nothing — plus, for a protein in no core, every core
  that contains it. A held core that partitions the holder's core is kept
  on purpose: in the run that raised it, `Q1af` (136) against `Q1a` (18)
  turned out to be ThiF proteins with and without a ~110-residue
  N-terminal extension, which the Pfam scan alone does not show. A
  ThiF–UvrA fusion is therefore `Q1ab`: full-length with the UvrA core and
  holding whole ThiF proteins. A protein with no letters at all is `?` in
  `families.tsv` and keeps the plain family label.

A protein at the end of a contig — every one of its occurrences in the run
is the first or last gene of its contig (`contig_edge` in `genes.tsv`) —
may be incomplete, so in a split family it is labelled `?` regardless of
its alignments; it still helps form the cores. A protein seen mid-contig
anywhere is complete and is labelled normally.

`families.tsv` gains `subfamilies` (`a:29;b:16`) and `bridges`
(`WP_260604591.1:ab`); `hits.tsv` gains `full_hits`. Annotations carry
`category = family:1/a` for core members and `family:1` for bridges, and
the renderer draws subfamilies as luminance steps of the family colour
(`a` the colour, `b` lighter, `c` lighter still), so a figure still reads
"all G1" from a distance and "two kinds" up close.

Verified on the collaborators' run that raised it: family Q1 (232 members,
one fusion) comes out as `a` = 158 ThiF proteins plus 3 fragments, `b` =
the 50 UvrA/ABC proteins plus the 20 unannotated ones, and `WP_260604591.1`
as `Q1ab`; the 46-protein subset gives `a:29`, `b:16`, `Q1ab`.

### Versions

`flags3 install` writes `~/.flags3/versions.tsv` — component, tool version,
database version, date — because a methods section needs those numbers and
digging them out of each environment afterwards is tedious and error-prone.
The tool version comes from asking the binary; the database version from
whatever the tool records (geNomad's `version.txt`, for instance).

geNomad's database and geNomad itself must match: a 1.12 reading a v1.7
database parses the wrong column and dies on a BUSCO identifier. The
installer therefore writes `fetched_by.txt` beside the database with the
geNomad version that downloaded it, and re-downloads when the installed
geNomad differs.

### The user tools table holds locations, not settings

Until 3.0.0rc1 `flags3 install` copied every row of the shipped table into
`~/.flags3/tools_table.tsv`, search options included, so a shipped default
changed later never reached a machine that had installed before — the
jackhmmer thresholds stayed at 1e-3 for one user after they had become
1e-10 in the package, and a 2,571-member family chained through 17 edges in
exactly that band was the symptom. The user table is now a table of
overrides: `write` emits only columns that differ from the shipped table, and
when the installer writes it, only tool commands, directories and the
options the installer itself sets (`db=`); any other option found there is
dropped with a note. Search settings therefore come from the shipped table,
from `-n`/`-ce`/`-sc`, or from a hand edit made after the last install.


## Paths recorded in a run

`config.tsv` records absolute paths — the genome cache, the tools table, the
geNomad database — because a stage rerun must use what the run used. A run
directory copied to another machine would then fail on paths that do not
exist there, so `Config.tools_table()` falls back to the local
`~/.flags3/tools_table.tsv` (and from there to the shipped defaults) with a
warning when the recorded table is missing. An empty value means the same
thing as a missing one. The genome cache and the tool databases are not
guessed at: a scanner that cannot find its database says so, since silently
scanning against a different database would be worse than stopping.

## Home directory

`home.py` resolves the FlaGs3 home once at import: `$FLAGS3_HOME` if set,
otherwise `~/.flags3`. Everything below derives from it, so a server whose
`$HOME` cannot hold a 100 GB cache sets one variable and installs normally.


## Batch

`flags3 batch DIR -o OUT -- options` is deliberately the smallest thing
that removes the by-hand reload: a sorted loop over the files in `DIR`, one
`flags3 run -i file -o OUT/stem -nt options` per file as a subprocess, so a
crash in one run cannot take the loop down. "Done" is `report/status.tsv`
saying `ok`; done runs are skipped, which is what makes a killed batch
restartable with the same command; an incomplete run directory is reported
and redone only with `--retry`, so a batch never silently deletes work. No
parallelism — one run already uses every core — and no daemon: `nohup` or
`tmux` is the daemon.

### Synteny

`synteny` (`-sy`) is a stage after `tree`, not a `WindowScan`: it compares rows
with each other rather than scanning each window for something. It requires
`extract` and `tree`, asks `fetch` for the `genome` slot, and is optional. The
flag implies `--tree_order`, which implies `--tree`; the two implications are
applied in that order in one pass over `IMPLIES`.

The comparison is deliberately linear. Rows are taken in the order of
`tree/leaves.tsv` and only consecutive rows are compared, N-1 pairs for N rows.
All-against-all would be quadratic and would mostly compute blocks that have no
place in the figure, since a ribbon can only be drawn between rows that are
next to each other. That is also why the feature exists only in tree order: in
input order the neighbour of a row is arbitrary.

For each row the stage cuts `Window.lo..hi`, the span of the drawn genes, from
the contig, loading each genome once, and writes it as `raw/<position>.fna`.
Each pair is one run of the `synteny` tool row, `blastn -task blastn -query
-subject`, with no database; the pairs run in a thread pool of `-c` workers,
and the commands are recorded in the log from the main thread afterwards. Hits
below the row's `identity` and `length` options are dropped, coordinates are
shifted back to contig coordinates, and the result is `links.tsv`, one `Link`
per block: `row_a`, `start_a`, `end_a`, `row_b`, `start_b`, `end_b`, `strand`,
`identity`, `length`. Starts are always below ends; `strand` is `-` when the
block is reverse-complemented between the two rows. A row whose assembly has no
genome sequence is left out and its two pairs are skipped.

Rendering: `RunData.links` is loaded when the run has a tree order and a
`synteny` stage. `synteny` is a layer name in the figure table, on the
`all-in-one` row only. `RunData.drawable` is what the figures stage asks to
decide whether a figure has anything beyond clusters, so a run with synteny
and no other annotation still gets its `all-in-one`. A `Figure` takes the links
only when its rows are in tree order, and `draw_synteny` draws only links whose
two rows are adjacent in the figure, so links left over from another order can
never be drawn in the wrong place. A ribbon is a four-point polygon between the
two row centre lines, its corners mapped by `Layout.x`, which already mirrors
rows whose query is on the minus strand; a minus-strand link swaps the corners
on the lower row, so inverted blocks cross and need no special case. The layer
is the first thing in the body, under the bands, which are hatched so that
what lies under them stays visible, and under the genes. Ribbons are opaque
pale blues interpolated between `SYNTENY_SHADES` by identity, longest first so
that short blocks stay on top; opaque because the PDF writer has no fill
transparency. The legend gains a `Synteny` key when at least one ribbon was
drawn.

### Accession versions from a local BlastP

IPG answers with versioned protein accessions, and `IpgMapper._ipg_chunk`
matches its rows to the queries by exact accession, so an accession without a
version resolves to nothing. BLAST's `sacc` column drops the version and
`saccver` keeps it; the `blastp` tool row uses `saccver` (3.9.0). The row is
copied into the user's tools table by the installer, so an existing
installation takes the change from `flags3 install core --update`. A query IPG
lists no assembly for is written to `fetch/failures.tsv`, which the error
message of an all-unresolved run points at; before 3.9.0 only IPG errors and
dropped assemblies were, and the file could be empty.

### Accessions without a version

A query written without a version (`WP_053886483`) stands for any version.
Three lookups honour that, each only for a query with no dot in it, so a
versioned query still matches exactly: `IpgMapper._ipg_chunk` files an IPG row
under the unversioned query when the row's accession without its version
equals it; `GeneTable.find` keeps a second index by unversioned accession for
paired queries; `GenomeCache.by_protein` does the same over the protein files
of the genome directory. The query keeps the spelling the user gave it in row
ids and tables; the versioned accession found in the genome is in the
`accessions` column of `fetch/queries.tsv` and the `accession` column of the
rows table.

### Several BlastP queries in one local search

`blastp` takes a multi-FASTA query and scans the database once for the batch,
so `LocalBlast.search_batch` writes all starting proteins into one query file
under the ids `q1`, `q2`, … (the users' names may repeat or contain anything)
and splits the hits back by the first output column. That column is `qseqid`
in the `blastp` tool row, and `LocalBlast.batched` is simply whether the row's
command contains it: the row, not the code, decides, so a user table written
by an older installer keeps working one protein at a time until `flags3
install core --update` rewrites it. `-max_target_seqs` is per query in BLAST,
so `-bh` means the same in both paths. The stage fetches every query sequence
first, then searches; `RemoteBlast` has `batched = False` and keeps one NCBI
job per protein, each with its own job id to follow.

### Synteny is shown as the nucleotide similarity graph

From 3.10.0 the feature is named for what it measures, pairwise nucleotide
similarity, since synteny proper is about gene order. Only what a user reads
changed: the option (`-ns/--nucleotide_similarity`, with `-sy/--synteny` as
further option strings of the same argparse entry, `dest="synteny"`; the old
long name is written last because the config key is taken from the last
option string), its
help, the legend title in `STAGE_TITLES` and the documents. The config key,
the stage name, the run folder, the layer name in the figure table and the
tools-table row are all still `synteny`, so runs made by 3.8.0 and 3.9.0,
figure tables written for them and installed tools tables need no change.

### The cache of local BlastP searches

A local search of a large database is the slowest thing FlaGs3 does (minutes
for `refseq_protein`, which is read from disk in full for every search), and
on a shared service most searches repeat a few sequences. `blastcache.py`
therefore keeps the hits of every local search under `home.BLAST_CACHE`
(`<home>/blast_cache`), as `<database>/<stamp>/<key>.tsv`.

`<database>` is a hash of the database's absolute path. `<stamp>` is a hash
of the name, size and modification time of its `.pal` and `.pin` files, the
small index files every volume has; it is the database's identity, so an
update, which rewrites them, starts a new folder, and the first entry written
there removes the folders of earlier stamps of the same database ("cleanup on
update" without a separate command). A database named without a directory, to
be found through the user's own `BLASTDB`, has no files FlaGs3 can see and is
not cached. `<key>` is a hash of the query sequence and of everything that
changes the hits and is not the database: the tool row's command (so another
`-task` or matrix is another entry), the E-value and the excluded ids. The
thread count is not part of it. The sequence itself is not stored, only its
hash as the file name, and the file holds the hits.

The number of hits is not in the key but in the file's first line. An entry
answers a request for as many subjects or fewer, by keeping the rows of the
first N subjects; a request for more is a miss and replaces the entry. BLAST
applies `-max_target_seqs` early, so the first N of a deeper search are at
least as good as a search limited to N. This is what lets the web service,
which gives each of several starting proteins a share of a fixed total, reuse
one entry whatever the share.

`LocalBlast` consults the cache per sequence in both entry points: `search`,
and `search_batch`, which then puts only the missing sequences into the one
`blastp` call and fills the rest from the cache. Entries are written to a
temporary name and renamed, so two runs storing the same search cannot leave
half a file. A hit sets the access time and leaves the modification time, as
for genomes, and `flags3 cache --prune DAYS` applies the same unused-for rule
to both caches when it is run on the default genome directory; given another
directory it handles genomes only, since the search cache has one place.
`--no_cache` passes no cache to `LocalBlast`. Remote searches are not cached:
NCBI's databases change without a stamp FlaGs3 could read.

### Slots: several runs sharing a machine

`slots.py` lets independent `flags3` processes share cores, the disk and the
network without a daemon. It is switched on by the environment variable
`FLAGS3_SLOTS`, a directory; without it `Slots.from_environment()` is `None`
and the runner behaves as before.

A slot is a file `<kind>.<n>.lock` in that directory, held by an exclusive
`flock` on an open descriptor. The kernel drops such a lock when the process
exits for any reason, so a killed run cannot leave a slot taken; this is why
it is not a file whose existence means "taken", as the whole-run lock of 2.x
was. There are four kinds, with defaults in `DEFAULTS` and overrides read
from `slots.tsv`: `heavy` (1 slot, 4 cores), `moderate` (2 slots, 4 cores),
`light` (2 slots, 4 cores) and `network` (3 slots, no core limit). A stage
states its kind through `Stage.slot`, `light` unless it says otherwise, or
through `slot_for(config)` when it depends on the options: `blast` takes no
slot for a remote search, `tree` is moderate only with IQ-TREE, `features`
only when a predictor runs locally. `None` means the stage waits for nobody.

Heavy and moderate were one kind in 3.12.0. They were split because their
stages differ by two orders of magnitude: on the lab server a standard
`blastp` search of the whole of RefSeq (160 GB of sequence) took 7 to 25
minutes for one protein, 1.1 to 1.7 s per residue, while DefenseFinder with
PADLOC took one minute and Sismis 15 s, and those waited behind it. Heavy is
now what takes many minutes: geNomad, and BlastP on a large database
whatever the task, because every such search reads the whole database from
the disk and two at once share the disk and gain nothing. "Large" is
`blast.large`: more than `LARGE_DATABASE_BYTES` (50 GB) of `.psq` files,
summed by `blast.database_bytes` over the volumes beside the database or,
for a bare name, in the directories of `BLASTDB`. A database it cannot find
counts as small. The threshold is a constant because the two databases it
has to tell apart are 24 and 160 GB and nothing in between has been met.
The heavy slot has fewer cores than the moderate ones together on purpose:
the long searches are the user's choice and are partly waiting for the disk.

`Slots.take` tries the candidate files in order with a non-blocking lock and
sleeps `POLL_SECONDS` between rounds. The candidates of a kind are its own
slots and then those of the kinds in `BORROWS`: a light stage may take a
moderate slot. This is what keeps cores busy when only light work is queued,
and it costs a moderate stage at most the remainder of one light stage.
Nothing borrows the heavy slot, so the slow lane delays only itself. A single
pool of core tokens was rejected: a stage needing six tokens can be starved
indefinitely by stages needing one. Polling, not blocking, because a stage
has several candidate files and a blocking lock can wait on only one. A
stage counts as waiting, with all that follows from it (the report, the
status, a posted request), only after `GRACE_LOOKS` failed looks: two runs
started in the same instant are each other's predecessor in the queue for
one look although a slot is free for each.

The waiting are served in the order they came. 3.12.0 had no order, on the
argument that a queue is shared state that must survive crashes; on the lab
server a one-minute stage then lost four draws in a row to stages that had
arrived after it and waited 45 minutes. The order is kept with the same
device as the slots, so it needs no cleaning up either: before it looks at
any slot, `take` puts a `Ticket` into `queue/<kind>/`, a file named by the
time in nanoseconds, the process and the thread, on which it holds an
exclusive `flock` until it has a slot. A stage may take a free slot only
when no live ticket of its kind has an earlier name (`Ticket.first`). Whether
a ticket is live is asked of the kernel: if its lock can be taken, its owner
is gone and the file is removed (`Ticket.alive`), so a killed run leaves the
queue as it leaves a slot. The ticket is written under another name and
renamed once locked, because a ticket seen before its lock is held would be
taken for dead. A borrower respects the owners: it passes over a slot of
another kind while that kind has anyone waiting (`Slots._free`).

`Runner.execute` takes the slot before the stage starts and releases it in a
`finally`, so a failing stage gives it back. If it had to wait it writes
`status = waiting` and `waiting_since` (epoch seconds) to the stage's
`status.tsv` and reports the wait; afterwards the status carries `waited`,
the seconds spent waiting. A service that limits the run time of a job can
subtract these, and can see a wait in progress. The stage receives
`config.limited(cores)`, a shallow copy whose `workers()` is the smaller of
`-c` and the slot's cores, so no stage needed changing to respect the limit.
A background stage takes its slot in its own thread like any other.

The same directory carries request pacing. `Downloader` replaces its
per-process `RateLimiter` by `SharedRateLimiter` when slots are on: one file
per downloader class holds the time of the next free request; a caller locks
it, books the slot after the later of now and that time, unlocks and sleeps
until its turn. A stored time more than `MAX_BACKLOG_SECONDS` ahead is taken
for stale and cut. IPG lookups go through Biopython's own pacing and are not
shared; they are bounded by the three network slots instead.

### Waiting BlastP searches are answered by one pass

Measured on the lab server (6 threads, `blastp-fast`, 50 hits a protein): one
pass over RefSeq Select took 21 s for one protein, 26 s for five and 60 s for
twenty; over the whole of RefSeq 3 min 17 s, 4 min 3 s and 6 min 57 s. With
the standard task twenty proteins took 14 min 42 s on RefSeq Select against
1 min 16 s for one, which is no better than searching them in turn. So when
several runs wait for the slot with fast searches, the first to get it
should search for all of them; and since every finished search is in the
cache, the others need no result passed to them, only to look there.

`blast.Waiting` is a directory per kind of search,
`<FLAGS3_SLOTS>/blast/<group>/`, where the group (`BlastCache.group`) hashes
the database, its stamp and the settings that also key the cache, so that
only searches whose answers are interchangeable meet. It holds two sorts of
file, both `slots.Ticket`s, that is, locked by their owner for as long as
they mean anything and ignored and removed once the owner is gone:

- a request, written by a run when it starts to wait, with the depth it
  needs and its uncached sequences;
- a serving list, written by a run for the duration of its pass, with the
  cache keys of everything in that pass.

The stage and the slot code meet in one small interface. `Stage.claim`
returns an object or nothing; `Blast.claim` returns a `blast.Claim` for a
local search with a usable cache. `Slots.take` asks it three things while it
waits: `settled()`, whether every sequence is in the cache at the depth
wanted, in which case `take` returns without a slot (a `Held` of no kind),
the stage runs and reads its hits; `parked()`, whether all it lacks is on a
live serving list, in which case it gives up its place in the queue so that
it does not take a slot it has no use for nor hold up those behind it, and
queues again at the back if that pass dies; and `wait()`, called once when
it first has to wait, which posts the request. `take` closes the claim on
the way out, so a run that gets a slot withdraws its request before it
searches. `settled()` is asked before anything else, which is also what lets
a cached search of any task through without a slot.

`LocalBlast.search_batch`, when it has a `Waiting`, adds to its own missing
sequences those of the live requests that are neither cached at the depth
their owner wants nor on a serving list, oldest request first, until
`COMBINED_LIMIT` (50) proteins are in the pass; runs with `-max_target_seqs`
at the deepest depth among them; posts the serving list before and drops it
after; and stores every result at that depth. Its own hits are cut back to
its own depth with the same rule the cache uses when it serves a shallower
request (`blastcache.cut`). A request left partly unanswered by the limit
stays, and its owner or the next pass takes the rest.

Two runs can hold the two moderate slots at the same moment, and neither
must search what the other has taken. Choosing what goes into a pass and
posting the serving list is therefore done under one lock per group
(`Waiting.gate`, a blocking `flock` held for those few file reads), so the
second run sees the list of the first. A run can also get its slot in the
instant after another run has put its proteins on a list; it then leaves
them out of its own pass, which may be empty, and waits for them to appear
in the cache, searching them itself only if that list dies first
(`LocalBlast._combined`).

It is on with `FLAGS3_SLOTS` when the cache is usable, the tools-table row
reports the query (`qseqid`) and the task is in `COMBINED_TASKS`
(`blastp-fast`). The stage builds its searcher and fetches the sequences of
accession queries once, in `claim` or in `run`, whichever comes first
(`Blast._prepared`), so the sequences are known before the wait and are not
fetched twice; the thread count is set again in `run`, when the slot's
cores are known. A handler in the tools table in place of `blastp` was
considered and dropped: the stage holds the slot before it calls the tool,
so a replacement command never sees more than one search waiting.

### The blastp task

`-bt/--blast_task` appends `-task` to the local `blastp` call, like `-bx`
after the tools-table command, and is part of the cache key. It is an option
and not a second tool row because it is a property of one search, which a web
form offers per job. A tools-table command that already carries `-task` and
`-bt` together are refused when the searcher is built, since BLAST rejects a
repeated option only after the run has been set up. With `-bm remote` the
option is an error, as `-bx` is. Measured on `refseq_protein` (170 billion
residues, 8 threads, storage at about 0.9 GB/s): 3 min 11 s with the default
task at 569% CPU, 2 min 41 s with `blastp-fast` at 297%; the search is then
waiting for the disk, which is why the gain in time is small there.
