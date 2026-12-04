# FlaGs3 User Guide

This guide is written to be followed top to bottom the first time. Every
command in it is meant to be pasted as is.

## 1. Installing

FlaGs3 needs Python 3.11 or later. The recommended way is pipx, which
installs the `flags3` command into its own environment and puts it on your
PATH once and for all:

```
git clone https://github.com/GCA-VH-lab/FlaGs3.git
pipx install ./FlaGs3
flags3 --version
```

pipx itself comes from your package manager (`pacman -S python-pipx`,
`apt install pipx`, `brew install pipx`; then `pipx ensurepath` once).
**Upgrading.** How depends on how it was installed:

```
# from a clone (the usual route)
cd FlaGs3 && git pull && pipx install --force ./FlaGs3

# straight from GitHub, no clone to keep
pipx install --force "git+https://github.com/GCA-VH-lab/FlaGs3.git"
pipx upgrade flags3                      # works for this route: pipx re-fetches the repository

# a venv or any pip installation
cd FlaGs3 && git pull && pip install --force-reinstall --no-deps .

# the conda environment from environment.yml
cd FlaGs3 && git pull && conda activate flags3 && pip install --force-reinstall --no-deps .
```

`pipx upgrade flags3` only does something when the source is a URL: for a
local path it reinstalls from that directory as it is now, and it skips the
work entirely when the version number has not changed, which is why
`--force` appears above. `flags3 --version` says what is installed.

Upgrading FlaGs3 never touches `~/.flags3/`: the tools, databases and cached
genomes stay. `flags3 install --update` refreshes the databases;
`flags3 install` with no arguments lists every component with its version
and the version of its database, which is also written to
`~/.flags3/versions.tsv` for a methods section.

Without pipx, a virtual environment does the same job, except that it
must be activated (`source .venv/bin/activate`) in every new terminal
before `flags3` is found:

```
cd FlaGs3
python -m venv .venv
source .venv/bin/activate
pip install .
```

Developers working on the code use `pip install -e ".[test]"` in
that environment so edits take effect without reinstalling.

If you live in conda, the third route is one environment with FlaGs3 and
the core tools together:

```
cd FlaGs3
conda env create -f environment.yml
conda activate flags3
flags3 --version
```

That brings mafft, trimal, VeryFastTree, IQ-TREE, BLAST+ and MMseqs2
with it, so `flags3 install core` and `flags3 install mmseqs` find
them on PATH and build nothing. The environment must be activated in every
terminal, as any conda environment.

Whichever route, everything else — external tools, databases, downloaded
genomes — lives under `~/.flags3/`. On a machine where the home directory
is small, point that somewhere roomier before installing anything:

```
export FLAGS3_HOME=/var/www/flags3     # in ~/.bashrc; the cache can reach 100 GB
```

Every FlaGs3 path (cache, tool environments, databases, tools table)
follows it; `-gd` still overrides the cache alone.

### External tools: `flags3 install`

Nothing beyond Python is needed for the basic run: genome download,
neighbourhood extraction, clustering (jackhmmer runs inside Python) and the
figures. Everything else is installed on demand:

```
flags3 install                 # list components and whether they are installed
flags3 install core            # mafft, trimal, VeryFastTree, IQ-TREE, BLAST+   (for --tree)
flags3 install pfam            # Pfam-A HMMs and clans, ~1.5 GB               (for --domains)
flags3 install mmseqs          # MMseqs2                                       (for -cm mmseqs_cluster)
flags3 install sismis          # Sismis                                        (for --sismis)
flags3 install genomad         # geNomad and its 1.6 GB database              (for --genomad)
flags3 install defensefinder   # DefenseFinder and its models                  (for --defensefinder)
flags3 install padloc          # PadLoc and its database                       (for --padloc)
flags3 install defence-hmm     # DefenseFinder HMM profiles alone              (for --domains -db)
flags3 install deeptmhmm       # DeepTMHMM2, local and licence-free            (for --tmhmm -lth)
flags3 install --all           # all of the above that are not yet installed
flags3 install --update        # refresh the databases of what is installed
flags3 install --force pfam    # reinstall one from scratch
```

One component is licensed and needs a package you download yourself from
DTU, then hand to the installer:

```
flags3 install signalp ~/Downloads/signalp-6.0h.fast.tar.gz
```

And one is a file that is not downloadable at all — the InterPro metadata
table used to annotate domains. If you have it:

```
flags3 install interpro /path/to/interpro_metadata_processed.tsv
```

The installer first looks for each tool on your PATH and uses it if it is
there — from conda, Homebrew, a cluster module, wherever. What is missing
it builds in its own environment under `~/.flags3/envs/` with micromamba,
using the one on your PATH if you have it and otherwise downloading a
single binary into `~/.flags3/tools/`. It never uses or changes a conda
installation of yours. MMseqs2 comes as the static release binary. After
each install the tool's location is written into
`~/.flags3/tools_table.tsv`, which every run reads. To remove a component,
delete its directory under `~/.flags3/envs/`, `~/.flags3/tools/` or
`~/.flags3/db/`.

Without `-lth`/`-lsp`, `--tmhmm` and `--signalp` run on the BioLib cloud:
one job per tool (up to 2,000 proteins for DeepTMHMM and 1,000 for SignalP
per job), both submitted at once, with a link printed for each so you can
watch it on biolib.com. A run's wait is one queue wait, not one per batch.

## 2. The genome directory

Genomes are downloaded once into `~/.flags3/genomes/` and reused by every
later run. Nothing is ever deleted from it. Three flags change that:

```
-gd DIR       use this directory instead: looked in first, downloaded into
--offline     use the directory only; never contact NCBI, ENA or MGnify
-lf           look bare queries up in the directory before asking NCBI
--no_cache    leave the caches alone: download into <run>/genomes/ instead,
              and always run a local BlastP search
```

`-gd` is how you point a run at genomes you already have — a colleague's
cache when reproducing their run, a folder on shared storage, or your own
assemblies that are in no database. Files there are recognised by name:
`X_genomic.gff` (or `.gff3`, gzipped or not) and `X_protein.faa` sharing
the basename `X`, plus optionally `X_genomic.fna` for the sequence
scanners and `X_rna_from_genomic.fna` for RNA clustering. A query paired
with `X` in the input list uses those files without any network access.
With `--offline`, bare queries are looked up in the directory's protein
files instead of at NCBI, and nothing is downloaded. With `-lf`
(`--local_first`) they are looked up there first and only the ones not
found go to IPG, so one list can mix your own assemblies with NCBI
queries in an online run.

`--no_cache` is for a run whose genomes you don't want kept: a download
test, or a one-off on hundreds of assemblies. They still land in
`<run>/genomes/`, so every stage can be rerun; deleting the run directory
deletes them.

The cache is never emptied on its own. `flags3 cache` shows what is in it
(genomes, size, how long ago each was last used); `flags3 cache --prune 30`
deletes every genome no run has used for 30 days, `--dry-run` first lists
what that would be. A genome counts as used every time a run takes it from
the cache, so what you work on regularly stays and what you fetched once
goes. Give the directory as an argument when it is not the default
(`flags3 cache /shared/genomes --prune 90`). On the default directory the
same command also shows the stored local BlastP searches (section 3) and
prunes them by the same rule.

## 3. The input list

A text file, one query per line:

```
WP_005328829.1
NP_416433.1	GCF_000005845.2
MGYG000454827_00001	MGYG000454827
AAC73113.1	U00096
# comments and blank lines are ignored
```

- A bare protein accession is resolved through NCBI's IPG to the assembly
  that carries it (RefSeq first). `-m 3` takes up to three assemblies,
  `-nc` keeps RefSeq proteins in RefSeq assemblies only. An IPG — Identical
  Protein Group — is NCBI's record of accessions with 100% identical
  sequence, so when `fetch/queries.tsv` lists another accession for your
  query in that assembly (`WP_014343435.1,YP_005229063.1`), it is the same
  protein under the assembly's own name; FlaGs3 does no alignment of its
  own for this. The `via` column says how each query was placed: `ipg`,
  `paired` (you named the assembly), `local` (found in the genome
  directory), `blast`.
- An accession may be written without its version: `WP_005328829` means
  whatever version NCBI or the genome carries, `WP_005328829.1` only that
  one.
- A tab and an assembly accession pin the genome. Add `-rm` if a paired
  query might be annotated under a different accession in that assembly;
  IPG is then asked, and the query is matched under whatever name it has
  there.
- MGnify genome accessions (`MGYG…`) are recognised and fetched from the
  MGnify catalogue; their proteins are named by locus tag.
- ENA sequence accessions are recognised and fetched from the European
  Nucleotide Archive: a chromosome or plasmid record (`U00096`,
  `CP003200.1`), a WGS set (`CABHOY01` or its master `CABHOY010000000`) or
  one WGS contig (`CABHOY010000012`). The line is `PROTEIN<tab>ACCESSION`
  with the protein named as it is in that record (`/protein_id`, or the
  locus tag when there is none); a bare sequence accession on a line of
  its own is reported as unresolved. ENA serves the INSDC record as the
  submitter annotated it, so the gene names and products are the
  submitter's, not RefSeq's, and an unannotated record yields no genome.
  These lines need no `-u`.
- Several lists can be given: `-i a.txt -i b.txt`.

### Starting from one protein: BlastP

Instead of, or in addition to, a list, give one starting point and let
BlastP find its homologues, which then become the queries:

```
flags3 run -bi start.txt -u you@example.org -o myrun
```

`start.txt` holds either one accession or a protein sequence (FASTA or
bare residues). The same can be done inside the list: a line with a tab
and `BLAST` after an accession or a sequence is expanded in place.

```
WP_005328829.1	BLAST
MKVLLAKQRTV...	BLAST
```

```
-bm remote      NCBI QBLAST, nothing to install, minutes per search (default)
-bm local       blastp from flags3 install core; -bd is then a local database path
-bd refseq_select   or refseq_protein, genbank, swissprot
-be 1e-5        E-value cutoff
-bh 50          hits carried forward as queries, per starting point; each is a
                genome and a row
-bt blastp-fast local only: the faster and less sensitive blastp task
-bx 2759        local only: leave these taxonomy ids, and everything below
                them, out of the search (2759 = eukaryotes)
-bw 60          minutes to wait on NCBI's queue
```

Several starting points are searched together against a local database, in
one `blastp` call that reads the database once; at NCBI each is its own
job, one after another.

The hits of a search against a local database are kept in
`~/.flags3/blast_cache`, so the same protein searched again with the same
settings is answered at once, in any run. An entry is used when the
database, the E-value, the excluded ids and the `blastp` command of the
tools table are the same and it was searched for at least as many hits as
are asked for now; a larger `-bh` searches again and replaces it. Only the
hits are stored, under a name derived from the sequence, not the sequence
itself. When the database's files change (an update), its stored searches
are dropped. `--no_cache` searches regardless, and `flags3 cache` lists and
prunes the stored searches together with the genomes (section 2).

The hits go to `blast/hits.tsv` with E-values and descriptions, and
`blast/accessions.txt` is a ready input list for repeating the run without
searching again.

A local search of all of `refseq_protein` reads the whole database from
disk every time, minutes per search on fast storage, because it is larger
than the memory of most machines. Two things make it faster. NCBI's
`refseq_select_prot` is a representative subset about a sixth of the size,
which stays in the file cache after the first search. And `-bt blastp-fast`
does less than half the computing of the default task at some cost in
sensitivity for distant homologues; it helps where computing is the limit
and little where reading the database is.

A local database is one of NCBI's preformatted ones, fetched with the
`update_blastdb.pl` that comes with BLAST+ (`update_blastdb.pl --decompress
refseq_protein` in an empty directory; hundreds of GB), or your own from
`makeblastdb`. `-bd` is then the path without extension, for example
`-bd /data/blastdb/refseq_protein`. FlaGs3 can only use hits whose genomes
it can fetch, so a search of all of RefSeq spends most of its hits on
bacteria and archaea anyway; `-bx 2759` makes that explicit and keeps
eukaryotic proteins from taking the places. For an id above species level
such as 2759, `-bx` needs BLAST+ 2.15 or newer and the taxonomy file NCBI
ships inside its database archives, `taxonomy4blast.sqlite3`, in the same
directory as the database; `update_blastdb.pl` puts it there. FlaGs3 tells
BLAST to look in that directory, which BLAST does not do by itself. If
BLAST still reports that it cannot find the file, the search has excluded
nothing and FlaGs3 stops with an error instead of using the hits. For a
database of your own, copy the file from any NCBI database directory.

## 4. Running

```
flags3 run -i list.txt -u you@example.org -o myrun
```

`-u` is your email address, which NCBI requires. `-o` names the run
directory; a timestamp is appended unless you add `-nt`. The run prints one
line as each stage starts and finishes, more with `-vb`.

An NCBI API key doubles the request rate. Give it as `-api KEY`, or put it
in the environment as `NCBI_API_KEY` and leave `-api` out. A run records
its command line and options (`run.tsv`, `config.tsv`, the run summary,
the digest), so a key given as `-api` is written there and shows in the
machine's process list while the run lasts; a key in the environment
appears in neither. Use the variable on shared machines and for anything
whose run directory you hand to someone else.

### What to analyse

```
-g 4            flanking genes on each side of the query (default 4)
-r 5000         instead of -g: every gene within 5000 bp of the query
-sr 20000       span each side of the query handed to the sequence scanners
                (Sismis, geNomad); without it they see the query's whole contig
-ts genomad=100000,sismis=contig
                a span per scanner, overriding -sr: bp each side of the query,
                or contig for the whole contig. A geNomad span of 100 kb with
                defence on the neighbourhood is the usual pairing; span= on the
                tool's row makes it permanent
-sm 10000       extra sequence beyond -sr so a system at the edge is called whole
```

### Clustering

```
-cm jackhmmer   the method: a row of the tools table (default jackhmmer;
                mmseqs_cluster or mmseqs_cluster_exhaustive after
                flags3 install mmseqs)
-cr             cluster flanking non-coding RNA too (nhmmer; RNAs without a
                sequence are grouped by product name)
```

Thresholds, iterations and sensitivity live in the tools table (section 9);
two of them can be overridden for a run:

```
-n 5            jackhmmer/nhmmer iterations (table default 3)
-ce 1e-5        inclusion E-value for clustering hits (table default 1e-10, as in FlaGs2)
-sc 0.6         split a family into subfamilies where alignments cover this
                fraction of both sequences; a fusion joining two subfamilies
                is labelled with both letters (Q1ab); 0 switches it off
```

Subfamilies are drawn as lighter shades of the family colour and listed in
`report/families.tsv` (`subfamilies`, `bridges`).

### Tree

```
-t              mafft → trimal → VeryFastTree on the query proteins
-iq             IQ-TREE with ModelFinder and 1000 ultrafast bootstraps instead
-to             order rows in figures and tables by the tree
-ns             nucleotide similarity graph: compare the DNA of each row with
                the next row in tree order and draw the shared blocks in
                the all-in-one figure
-tm gt -tv 0.1  trimal mode and value (also cons, st, gappyout, strict, …)
```

### Domains and protein features

```
-d              scan flanking proteins against Pfam-A (from flags3 install pfam)
-db NAME=PATH   another HMM source: a .hmm file, or a directory of profiles;
                repeat for several, e.g. -db defensefinder=~/.flags3/db/defensefinder/profiles
-hc NAME=Q,H    minimum fraction of the protein (Q) and of the model (H) a hit
                must cover; without NAME= it applies to every source
-e 1e-3         E-value for models without a gathering threshold
-cl FILE        Pfam-A.clans.tsv(.gz): colour domains by clan instead of family
-ip FILE        an InterPro metadata table, if you have one
-th             transmembrane regions with DeepTMHMM2, on the BioLib cloud or,
                with -lth, locally from flags3 install deeptmhmm (no queue, no
                licence, but slower on a CPU); --tmhmm_app DTU/DeepTMHMM picks
                the 1.0 model on the cloud
-sp             signal peptides (SignalP 6 on BioLib); -lsp runs the licensed
                local SignalP from flags3 install signalp
```

### Sequence and system scanners

```
-ss             secretion systems (Sismis)
-gn             proviruses and plasmids (geNomad); -gdb DIR for another database.
                geNomad is memory-hungry: windows are handed to it in batches of
                batch_mb megabases (tools table, default 50); if it is killed with
                signal 9, lower batch_mb or raise splits on its row
-df             anti-phage defence systems (DefenseFinder)
-pl             anti-phage defence systems (PadLoc); with -df, agreed calls are drawn once
                Both are called on the genes inside the -sr span when it is given,
                so a system reaching past the drawn neighbourhood is still found;
                without -sr, on the neighbourhood genes only
```

### Figures and output

```
-f FILE         your own figure table (section 8)
-nf             no figures; draw later with flags3 figures
-fh 16383       split a figure into parts above this height in pixels
-no             classic style: leave the number out of a gene too small for it
-pcl            a "Protein clusters" legend panel in the neighbors and
                all-in-one figures: one line per subfamily with its product names
-pdf            a PDF beside every SVG; a figure split into SVG parts is one PDF
-c 8            worker threads (default: all cores)
--tools FILE    a tool table other than ~/.flags3/tools_table.tsv
```

### A full example

```
flags3 run -i list.txt -u you@example.org -g 4 -sr 20000 -cr -t -to -d -ss -gn -df -pdf -o myrun -nt
```

### Several runs on one machine: slots

By default every run uses all the cores it is given, which is right for one
run at a time and wrong for a server where runs start whenever users submit
them. Setting the environment variable `FLAGS3_SLOTS` to a directory makes
all runs that share it take turns by kind of work:

```
export FLAGS3_SLOTS=/var/lib/flags3/slots
```

| kind | stages | default |
|---|---|---|
| heavy | local BlastP on a database of more than 50 GB of sequence, geNomad | 1 at a time, 4 cores |
| moderate | local BlastP on a smaller database, Sismis, DefenseFinder and PADLOC, IQ-TREE, local DeepTMHMM and SignalP | 2 at a time, 4 cores each |
| light | extraction, clustering, the tree, domains, nucleotide similarity, PlasmidFinder, report, figures | 2 at a time, 4 cores each |
| network | genome retrieval | 3 at a time |
| none | remote BlastP, DeepTMHMM and SignalP on the BioLib servers | not limited |

A stage waits until a slot of its kind is free, says so (`>> blast: waiting
for a free heavy slot`), and then runs with that slot's cores, or with `-c`
if that is smaller. Stages waiting for the same kind of slot are served in
the order they came. The heavy kind is for work that takes many minutes, so
that a stage of a minute never waits behind it: a search of a large database
reads all of it from the disk, and two of them at once only slow each other
down. The size is that of the database's `.psq` files; it is found when the
database is given with its directory or lies in a directory of `BLASTDB`. A
light stage also takes a moderate slot when both light slots are busy and no
moderate stage is waiting; nothing borrows the heavy slot. With every slot
busy the defaults add up to 20 cores, which suits a machine of that size or
a service that caps the total by other means; on a smaller machine give
fewer in `slots.tsv`.

To change the numbers, put a `slots.tsv` in that directory, one line per
kind with the number of slots and the cores of each, separated by tabs:

```
heavy	1	8
moderate	1	4
light	2	2
network	3	0
```

A kind that is not in the file keeps its default.

Local BlastP searches of runs that share the directory help each other. A
search whose answer is already in the cache takes no slot at all. And with
`-bt blastp-fast`, the run that gets the slot searches in the same pass for
the proteins of the runs waiting behind it, up to 50 proteins a pass, and
those runs take their hits from the cache without searching (`>> blast:
answered by another run after 41.0 s`). One pass over a database costs
little more for twenty proteins than for one with that task; with the
standard task each protein costs nearly a full search, so those are not
combined and take turns. This needs the cache: `--no_cache` searches alone.

Requests to NCBI, ENA and MGnify are paced across all runs that share the
directory, so several runs together stay within the request rate one run
would keep. The waiting time of every stage is in its `status.tsv`
(`waited`, in seconds). Without `FLAGS3_SLOTS` nothing of this applies.

## 5. The run directory

```
myrun/
    run.tsv           version, start time, command line
    config.tsv        every option, resolved; a rerun of a stage reads it
    console.log       everything printed, plus every external command and its output
    input/            copies of the input lists
    blast/            hits.tsv, accessions.txt (only with -bi or a BLAST line)
    fetch/            genomes.tsv (which files were used), queries.tsv, failures.tsv
    extract/          genes.tsv, windows.tsv, rows.tsv, unmatched.tsv, range_report.tsv,
                      proteins.faa, queries.faa, rna.fna
    cluster/          families.tsv, hits.tsv, annotations.tsv
    cluster_rna/      the same for non-coding RNA
    tree/             tree.nwk, alignment.aln, trimmed.aln, leaves.tsv, commands.txt
    synteny/          links.tsv, raw/ (the nucleotide similarity graph, only with -ns)
    domains/          domains.tsv, annotations.tsv
    features/         features.tsv, annotations.tsv
    sismis/           secretion.tsv, diagnostics.tsv, annotations.tsv, raw/
    genomad/          mobile_elements.tsv, diagnostics.tsv, annotations.tsv, raw/
    defence/          defence.tsv, diagnostics.tsv, annotations.tsv, raw/
    report/           the tables for reading (section 6)
    figures/          the SVGs and PDFs (section 7)
```

Every stage directory has a `status.tsv` saying `ok` or `failed`, with the
time it took and the error if any. An optional stage that fails (a tool not
installed, no queries for a tree) is recorded there and the run continues;
`report/run_summary.txt` lists them all.

### Rerunning a stage

Every stage is a subcommand that takes a run directory and re-does only its
own part, reading the options the run was made with, plus any you give:

```
flags3 figures myrun -f figures.tsv        # redraw
flags3 cluster myrun -cm mmseqs_cluster    # recluster, then: flags3 report myrun; flags3 figures myrun
flags3 cluster_rna myrun -cr               # RNA clustering is its own stage; for real RNA sequences do
                                           # flags3 fetch myrun -cr && flags3 extract myrun first
flags3 domains myrun -db defensefinder=~/.flags3/db/defensefinder/profiles -hc defensefinder=0.7,0.5
flags3 extract myrun -g 8                  # then cluster, tree, domains …, report, figures
flags3 tree myrun -iq
```

A stage that needs files the run never fetched — the genome FASTA for
`-ss`/`-gn` after a run without them, the RNA FASTA for `-cr` — gets them
with `flags3 fetch myrun -gn` (or `-ss`, `-cr`), which downloads only what
is missing into the genome directory; then run the stage.

`flags3 run --until fetch` stops after a named stage and leaves the run
ready to continue with `flags3 <stage> <run>`. On a cluster whose compute
nodes have no network, the pattern is `--until fetch` on the login node and
the rest in the job.

A flag the run had on can be switched off for the rerun with `--no-<option>`,
e.g. `flags3 features myrun -lth --no-signalp` reruns only the local
transmembrane prediction.

A stage deletes and rewrites its own directory only. Stages that read it
(`report`, `figures`, and after `extract` all analysis stages) are not
rerun automatically; run them yourself in that order.

## 6. Reading the results

`report/neighbourhoods.tsv` is the main table: one line per gene per row.

| column | meaning |
|---|---|
| row_id | `query|assembly` |
| offset | position relative to the query in the query's reading direction; negative is upstream |
| accession | protein accession, or `pseudogene*` |
| family | the family label, as on the figure: `Q1` is a protein that was in your input list, `q1` another member of the same cluster found as a flanking gene (same colour, same number), `R1` is an RNA family, plain numbers are shared flanking families, `-` is a singleton. A family joined only through a fusion or a shared domain is split into subfamilies of full-length homologues, `Q1a`, `Q1b`; the bridging protein gets both letters, `Q1ab`; a protein only ever seen at the end of a contig gets `Q1?`, since it may be incomplete |
| contig_edge | `true` when the gene is the first or last on its contig |
| strand | the gene's strand on the contig (the figure flips rows so the query points right) |
| domains | domain names on the protein, in order, when `-d` was on |

`report/queries.tsv` says what happened to every input query: the
assemblies it was resolved to, how many rows it produced, and why none if
none. `report/families.tsv` lists every family with a representative
product. `flanking.faa`, `queries.faa` and `all.faa` carry the sequences;
every FASTA id is the identifier used in the tables and the product or
species follows after a space.

`-pf` types plasmid replicons. It takes the contig each query sits on, blasts
it against the PlasmidFinder database from CGE, and prints the replicon names
beside the row: `IncX3`, or several when a contig carries several, which is
common. `flags3 install plasmidfinder` clones the database and indexes it with
the BLAST+ already in the core environment; no other tool is needed. A replicon
hit marks a rep gene, not the extent of a plasmid, so it is recorded as a call
on the whole contig rather than a band over part of it, and `report/replicons.tsv`
keeps the coordinates, identity and coverage of every hit. The database is built
mostly from Enterobacteriaceae plus a set of Gram-positive replicons, so outside
those groups it usually finds nothing, and finding nothing is not evidence that
a contig is not a plasmid. Where a draft assembly has split a plasmid, the rep
gene may sit on a different contig from the query, and then nothing is reported
for the query's contig either.

Replicon names appear on the `plasmids` and `all-in-one` figures without any
further flag. Whole-contig calls now print their own name rather than a `W`
code: `IncX3` from `-pf`, `plasmid` or `virus` from geNomad with `-cv` (geNomad's
whole-sequence calls still need `-cv`, because they describe the window when
geNomad scanned windows). geNomad and PlasmidFinder
answer different questions and are not reconciled: if geNomad calls a contig
chromosomal while a replicon sits on it, both are shown and the disagreement is
yours to judge.

`-dg` adds `report/digest.md`: the whole run as one compact document, meant
to be read straight through or pasted somewhere whole. It opens with what
every code and column means, then lists every family with its product and
domains, every system with its code, and for each query the genera it was
found in, which family sits at which offset in how many neighbourhoods, the
neighbourhoods that break those patterns, and every neighbourhood as one
line of `offset accession(family)strand` with its gaps and systems beneath.
Nothing in it is new analysis — every number comes from the same tables as
the files above — but the comparisons are already made, which is the part
that is tedious by eye on a large run. It also makes a readable thing to
paste into an AI assistant; what such an assistant then adds is its own
interpretation, not a FlaGs3 result, and the file says so.

`report/legacy/` holds the FlaGs2-era files with the same names and formats
as before (`<run>_operon.tsv`, `_outdesc.txt`, `_speciesInfo.txt`,
`_QueryStatus.txt`, `_flankgene_Report.log`, `_clusters.tsv`,
`_rangeReport.tsv`, `_accessionIssues.txt` and the three FASTAs) for
scripts that depend on them.

The stage tables are one level down. `cluster/hits.tsv` says which
sequences each protein hit; `domains/domains.tsv` has every hit with
E-value, clan and InterPro fields; `sismis/secretion.tsv`,
`genomad/mobile_elements.tsv` and `defence/defence.tsv` give every called
system with absolute contig coordinates, the rows it overlaps, and the
tool's own columns.

## 7. Reading the figures

Each row is one query in one genome. The query is drawn pointing right,
with a black outline; the row is mirrored when the query is on the minus
strand. Genes are coloured by family and labelled with the family label
above them; grey genes belong to no shared family. Non-coding RNA has a green
outline, pseudogenes a blue one.

| figure | what it shows |
|---|---|
| `neighbors` | the neighbourhoods |
| `tree` | the neighbourhoods aligned to the tree of the queries, bootstrap values in red, in the classic look |
| `domains` | domain wedges inside the genes, numbered; TM regions as red hatching, signal peptides as a black triangle; family numbers prefixed `G` so they don't clash with domain numbers |
| `sismis`, `genomad`, `defence` | genes in grey, the called systems as coloured bands under the row with codes `S1`, `M1`, `D1` |
| `all-in-one` | everything, one band lane per tool; on the tree when the run has one, in input order without it; with `-ns`, nucleotide similarity ribbons between the rows |
| `classic` | the original FlaGs look; add a row with `tree` set to `1` for a classic tree figure |

A figure is drawn only when a stage it shows produced something, and a
figure whose `tree` column is `1` only when the run built a tree; `optional`
there, as `all-in-one` has, draws the figure either way. Every
figure has a legend panel per layer; a domain panel can be long. Systems are
coloured from one sequence that runs through all kinds, so `S1`, `M1` and
`D1` never share a colour, and a system keeps its colour in every figure of
the run.

`-pcl` adds a "Protein clusters" panel to the figures that print family
labels above the genes (`neighbors` and `all-in-one`; not `classic`, `tree`
or the figures without labels). It has one line per subfamily, keyed by the
label drawn in the figure and in the cluster's colour: `Q1a. protein-export
chaperone SecB / chaperone / hypothetical protein` — the product names of
that subfamily's genes in the figure, each once, the most common first. The
query's family comes first, then the others by number. A subfamily with many
differently named members makes a long line, and the figure is widened to
hold it.

Three or four files sit beside the figures: `legend.tsv` (every domain and
band code with its name), `protein_clusters_legend.txt` and, with `-cr`,
`rna_clusters_legend.txt` (each cluster's members in subcluster order with
their labels and products, the old `_outdesc` layout), `systems.tsv`
(each drawn defence, secretion or mobile-element system with the genes
inside it and the clusters they belong to), and `systems_summary.txt`
(how many neighbourhoods carry each kind of system, by type). These are
the figures' legends expanded: they list what is drawn and nothing else.

geNomad answers two different questions, and `report/` keeps them apart.
A **provirus** is found inside the scanned sequence and has coordinates:
`report/mobile_elements.tsv` lists every one — including those far from any
query, with `on_query` and `gap_to_query` saying where it sits — and the
figures draw them. A **classification** applies to the whole scanned
sequence with no coordinates of its own ("this contig is a plasmid", "this
is viral"): `report/contig_verdicts.tsv` lists those, and the figures leave
them out unless asked. `-cv` shows them as a black `W1`, `W2` code beside
the row — a code, not a band, since a verdict has no boundaries to draw —
numbered separately from the `M` codes.

A classification only means what it says when geNomad scanned the whole
contig (`-ts genomad=contig`). On a window it describes that window: a
100 kb slice of a chromosome scoring "plasmid" means the slice looks
plasmid-like, and the verdict changes with the window size. FlaGs3 warns
when `-cv` is used on a run whose geNomad span was not the contig. The
geNomad stage itself is unchanged: `genomad/mobile_elements.tsv` holds both
kinds exactly as before, and the split is made when the report and figures
are written, so it costs nothing to redo.

Every file in `figures/` and `report/` carries the run's start time in its
name (`neighbors_261006_093847.svg`, `neighbourhoods_261006_093847.tsv`),
so a figure and its legend from one run match by name when several runs
are open. A run made with `-nt` has no timestamp anywhere — plain,
predictable names for scripts. The stage tables (`extract/genes.tsv`, …)
are never stamped.

### Nucleotide similarity graph

`-ns` (`--nucleotide_similarity`; `-sy/--synteny` is its older name) shows
how much of two neighbourhoods is the same DNA, not only which genes they
share. Rows are put in tree order (`-ns` switches on `-to` and the tree), and each row is compared with the row under it: the two
neighbourhoods, from the first drawn gene to the last, are cut from the
genome sequences and aligned with `blastn`. Only rows next to each other are
compared, so a run of N rows costs N-1 small searches, a second or two in
all.

In the `all-in-one` figure every aligned block is a pale blue ribbon from one row
to the next, drawn under the genes and the hatched system bands. The darker
the ribbon, the higher the nucleotide identity; a ribbon that crosses itself
is a block inverted between the two rows. Other figures do not change.
`synteny/links.tsv` lists the blocks with their coordinates on both contigs,
strand, identity and length.

Nucleotide similarity fades much faster than protein similarity: rows from
the same genus are usually joined along the whole neighbourhood, rows from
different families often by nothing or by a conserved gene or two, even when
the tree and the family colours say the genes are homologous. No ribbon
means no DNA-level match above the thresholds, not no homology. The
thresholds are the options of the `synteny` row in the tools table: `evalue`
(1e-5), `identity` (0.6, as a fraction) and `length` (100 bases); the
command there uses `-task blastn`, more sensitive than BLAST's megablast
default.

## 8. Your own figures

Figures are rows of a table. Copy the shipped one and edit it:

```
python -c "import flags3.data, importlib.resources as r; print(r.files(flags3.data) / 'visualisation_table.tsv')"
cp <that path> figures.tsv
flags3 figures myrun -f figures.tsv
```

Columns:

| column | values |
|---|---|
| name | file name of the figure |
| layers | stages to draw, comma-separated: `cluster`, `cluster_rna`, `domains`, `features`, `sismis`, `genomad`, `defence` |
| mode | `versatile` (default look) or `classic` (FlaGs) |
| tree | `1` to add the tree panel and order rows by it |
| numbers | `true` to label genes with their family |
| palette | `bright`, `pastel`, `classic`, `colourblind`, `monochrome` |
| monochrome | `true` to grey the gene fills so bands stand out |
| numbering | `occurrence` (default): domain and band codes numbered by how often they occur; `appearance`: by first appearance |
| font_size, row_height, gene_height, bases_per_pixel, pad, domain_height, label_step, arrow_head, min_gene_width, band_opacity, band_margin, tree_width | geometry; empty means the mode's default |

To pin single colours, put a `colours.tsv` in the run directory:

```
#stage	category	colour
cluster	family:3	#d40000
sismis	T3SS	#0066cc
```

Categories are the values in each stage's `annotations.tsv`.

## 9. The tools table

External programs and clustering settings are rows of a tab-separated
table. The shipped one is the default; `flags3 install` writes your
machine's paths into `~/.flags3/tools_table.tsv`, which is read
automatically; `--tools FILE` points at another.

```
#name	command	directory	scan_range	engine	options
jackhmmer				jackhmmer	iterations=3;incE=1e-3;chunk=100;chunks_per_worker=16
mmseqs_cluster	/home/me/.flags3/envs/mmseqs/bin/mmseqs easy-search {in} {in} {out} {tmp} ...		mmseqs	sensitivity=7.5;coverage=0.5
sismis	/home/me/.flags3/envs/sismis/bin/sismis run -g {in} -o {out}
```

To change a clustering threshold, edit the `options` of its row; to use a
tool installed elsewhere, put its absolute path in `command`. Rows can be
edited but not invented: the set of tool names is fixed by the package.

## 10. When something goes wrong

- **"no query could be resolved"**: check `fetch/queries.tsv` for the
  reason per query and `fetch/failures.tsv` for network errors. IPG needs
  a valid email in `-u`.
- **A stage says failed**: `<stage>/status.tsv` has the error and
  `<stage>/traceback.txt` the full trace. Most often the tool is not
  installed: `flags3 install <name>`.
- **A genome file is broken** (an interrupted download): it is detected
  and downloaded again on the next run. To force it, delete the file from
  `~/.flags3/genomes/`.
- **Figures look wrong after rerunning a stage**: `report` and `figures`
  read the other stages' tables and need rerunning too.
- **Everything printed** is in `console.log`, including every external
  command and what it wrote to stderr.
