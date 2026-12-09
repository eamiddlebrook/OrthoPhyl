# OrthoPhyl Pipeline Wrapper v2

## Quick Navigation

📚 **[Jump to Detailed Documentation](#detailed-documentation)** | 🚀 **[Quick Start](#quick-start)** | 🔍 **[Troubleshooting](readmes/README_TROUBLESHOOTING.md)**

---

## Table of Contents

1. [Overview](#overview)
2. [Architecture](#architecture)
3. [Quick Start](#quick-start)
4. [Common Usage Examples](#common-usage-examples)
5. [Essential Configuration](#essential-configuration)
6. [Common Issues & Solutions](#common-issues--solutions)
7. [Performance Considerations](#performance-considerations)
8. [Detailed Documentation](#detailed-documentation)
9. [Citation & Support](#citation--support)

---

## Overview

The **OrthoPhyl Pipeline Wrapper v2** (`orthophyl_pipeline_wrapper.py`) is an automated orchestration system that intelligently routes genome assemblies to the appropriate phylogenetic placement pipeline. It seamlessly integrates two complementary approaches:

- **ReLeaf Route**: For assemblies matching existing databases (fast, adds to pre-computed phylogenies)
- **OrthoPhyl Route**: For novel taxa requiring new phylogenetic analyses (comprehensive, creates new databases)

### Key Features

✅ **Intelligent Routing**: Automatically determines the best pipeline for each assembly  
✅ **Database Management**: Creates and versions hierarchical taxonomy databases  
✅ **Checkpoint/Resume**: Robust recovery from interruptions  
✅ **Quality Control**: Integrated genome filtering with CheckM1 (gPlace), CheckM2, or bbmap  
✅ **Batch Processing**: Handles multiple assemblies efficiently  
✅ **Flexible Configuration**: Supports various tree methods and data types  

### What It Does

1. **Routes** assemblies by querying multiple taxonomy databases
2. **Executes** ReLeaf for assemblies matching existing databases
3. **Downloads** related genomes for novel taxa from NCBI
4. **Runs** OrthoPhyl to create comprehensive phylogenies for novel taxa
5. **Creates** new database entries for future use
6. **Aggregates** all results into a unified output structure

---

## Architecture

### Workflow Diagram

```
INPUT: assemblies.tsv (assembly_path, taxonomy, [id])
  │
  ├─► PHASE 1: INITIALIZATION
  │   ├─ Create directory structure
  │   ├─ Validate dependencies
  │   └─ Load/create databases
  │
  ├─► PHASE 2: ASSEMBLY ROUTING
  │   └─ assembly_router.py  (--placement subclade|backbone, default subclade)
  │       ├─ Query all databases
  │       ├─ Find best taxonomic match
  │       │   └─ Megatree ties (backbone + its subclades share one taxonomy)
  │       │       are broken by --placement, then MASH distance
  │       └─ Generate routing decisions
  │           ├─► ReLeaf batch (matched, built)
  │           ├─► OrthoPhyl batch (novel taxon)
  │           └─► Subclade-build batch (matched an unbuilt --megatree-lazy
  │                                      subclade; build it, then ReLeaf)
  │
  ├─► PHASE 3A: RELEAF ROUTE (Matched Databases)
  │   └─ For each database:
  │       ├─ ReLeaf.sh
  │       │   ├─ Add genomes to existing phylogeny
  │       │   └─ Generate updated trees
  │       └─ add_releaf_version.py
  │           └─ Create new database version
  │
  ├─► PHASE 3B: ORTHOPHYL ROUTE (Novel Taxa)
  │   └─ For each taxon:
  │       ├─ gather_filter_asms.sh --download-only
  │       │   ├─ Download raw genomes from NCBI (pre-QC)
  │       │   └─ Stage query genomes into the raw set
  │       ├─ subsample_genomes.py   (default, if raw count > --max-tree-genomes)
  │       │   └─ Diverse MASH subsample down to --subsample-size (one tree)
  │       ├─ subclade_partition.py + megatree_graft.py   (opt-in: --megatree)
  │       │   ├─ MASH-partition raw set into <Taxon>_1, <Taxon>_2, …
  │       │   ├─ Build a full tree per subclade + a backbone tree
  │       │   │   (or, with --megatree-lazy, only build subclades holding a
  │       │   │    query; register the rest as built=false placeholders)
  │       │   └─ Graft subclade trees onto backbone → one merged megatree
  │       ├─ gather_filter_asms.sh --qc-only   (per subclade)
  │       │   ├─ Run CheckM1/CheckM2/bbmap QC (subclade members + queries)
  │       │   └─ Filter by quality; abort if a required genome fails
  │       ├─ OrthoPhyl.sh
  │       │   ├─ Annotate genomes
  │       │   ├─ Run OrthoFinder
  │       │   ├─ Build alignments
  │       │   └─ Infer phylogeny
  │       └─ OP_database_tool.py
  │           └─ Create new database entry
  │
  ├─► PHASE 3C: SUBCLADE-BUILD ROUTE (Lazy Subclades, --megatree-lazy only)
  │   └─ For each unbuilt subclade a query matched:
  │       ├─ QC + OrthoPhyl.sh on the subclade's own raw members (no query)
  │       ├─ OP_database_tool.py --force
  │       │   └─ Promote the built=false placeholder to built=true
  │       └─ ReLeaf.sh the waiting query assemblies onto the new tree
  │
  └─► PHASE 4: RESULTS AGGREGATION
      ├─ Collect all trees
      ├─ Generate summary report
      └─ Create unified output structure

OUTPUT: results/03_results/
  ├─ trees/
  │   ├─ releaf/
  │   └─ orthophyl/
  └─ pipeline_summary.txt
```

**📖 For detailed phase descriptions, see [Pipeline Phases Documentation](readmes/README_PIPELINE_PHASES.md)**

---

## Quick Start

### Prerequisites

- Python 3.9+
- The OrthoPhyl toolchain, either via the **Apptainer/Singularity image** (recommended) or a **conda/mamba environment** (see [Installation](#installation) below)
- Access to taxonomy databases (or `orthophyl_runs.tsv` for initial setup)

### Installation

The wrapper orchestrates `OrthoPhyl.sh` and `ReLeaf.sh`, so it needs the full OrthoPhyl toolchain (OrthoFinder, IQ-TREE, MAFFT, HMMER, Prodigal, trimal, etc.). You have two options. The full walkthrough — including per-tool versions, ASTRAL/catfasta2phyml/Alignment_Assessment setup, and `control_file.paths` editing — lives in the [OrthoPhyl & ReLeaf Guide](README_OrthoPhyl_ReLeaf.md#GettingStarted); container specifics (building the image yourself, bind-mount semantics, moving databases between host and container) live in [readmes/README_APPTAINER.md](readmes/README_APPTAINER.md).

**Option A — Apptainer/Singularity (recommended, avoids dependency management)**

Grab the prebuilt container (~2.7 GB; `apptainer` and `singularity` are drop-in replacements for each other in every command below):

```bash
singularity_images=~/singularity_images/
mkdir -p ${singularity_images}
cd ${singularity_images}
apptainer pull library://earlyevol/default/orthophyl
mv orthophyl_latest.sif OrthoPhyl.v3.3.sif
```

Verify the image runs (writes 12 trees under `FINAL_SPECIES_TREES/`; `-s` output dir is **required**). Note the default `%runscript` just drops you into a shell — `exec` the script directly, don't `run` the image with pipeline args:

```bash
apptainer exec ${singularity_images}/OrthoPhyl.v3.3.sif \
    bash /opt/gits/OrthoPhyl/OrthoPhyl.sh -T TESTER_fasttest -s ./tester_fasttest_output -t 4
```

**Option B — conda/mamba environment**

Clone the repo (this pulls large test files, so it takes a minute) and create the `orthophyl` environment from the versioned spec file (replace `XXX` with the current version present in the repo, e.g. `orthophyl_env.2.2.1.yml`):

```bash
git clone https://github.com/eamiddlebrook/OrthoPhyl.git
cd OrthoPhyl

# mamba recommended; conda works with identical commands
mamba env create -n orthophyl -f orthophyl_env.XXX.yml
mamba activate orthophyl
```

A few external tools (ASTRAL, catfasta2phyml, Alignment_Assessment) are installed separately and pointed to via `control_file.paths` — see the [Manual Install section](README_OrthoPhyl_ReLeaf.md#ManualInstall) for those steps and troubleshooting (R, GNU parallel, `libnsl`, conda init).

**Genome downloading/QC environment.** `--taxon`/`--input` runs that download genomes from NCBI, and any `--genome-dir` run that QCs them (the default, unless `--skip-qc` is given), shell out to `utils/gather_filter_asms.sh`, which needs a *separate* `gather_genomes` conda env — CheckM2's DIAMOND/lightgbm deps conflict with the main `orthophyl` env. Only skip this if you pass both `--skip-download` and `--skip-qc`.

```bash
conda create -n gather_genomes \
    -c bioconda -c conda-forge \
    checkm2 bbmap entrez-direct ncbi-datasets-cli

# Download the CheckM2 DIAMOND reference database once (~2.9 GB)
conda activate gather_genomes
checkm2 database --download
```

`checkm2 database --download` records the DB path in a file inside the
`gather_genomes` env itself, so a normal fresh install doesn't need anything
further. Set the `CHECKM2DB` environment variable explicitly if you want to
point at an *existing* downloaded copy instead of re-downloading — e.g.
reusing one across environments/hosts, or (what OrthoPhyl's own Apptainer
image does) staging a pre-downloaded `.dmnd` file at build time instead of
downloading it fresh:

```bash
export CHECKM2DB=/path/to/CheckM2_database/uniref100.KO.1.dmnd
```

`CHECKM2DB`, if set, always takes priority over the recorded path.

To also use `--qc-tool checkm1` (the wrapper's default QC engine — no DIAMOND
step, so it avoids the OOM failure mode described in [Issue 3](#3-out-of-memory-during-genome-qc)
below), add CheckM 1.4.0 + gPlace + `mash` to the same env. `gtdb-gplace` is
already a dependency of `checkm-genome>=1.4.0`, so it doesn't need to be
listed separately; `mash` is what powers `--checkm-marker-set reps`/`auto`
(see below) and needs listing explicitly. CheckM 1.4.0 also needs Python
3.12+, which matters differently depending on whether you're upgrading an
existing env or creating a fresh one:

```bash
# Upgrading an EXISTING gather_genomes env: use classic `conda install`, not
# `mamba install` -- mamba's (libmamba) solver segfaults here because it
# can't cleanly reconcile checkm-genome 1.4.0's python>=3.12 requirement
# against the env's existing, older python. conda's classic solver handles
# it fine (just slower). Add the python bump explicitly so it's resolved
# together with everything else, not left implicit:
conda install -n gather_genomes -c bioconda -c conda-forge \
    "checkm-genome=1.4.0" "python=3.12" mash

# Creating a FRESH gather_genomes env instead: mamba works fine here -- there's
# no pre-existing python pin for the solver to fight with:
mamba create -n gather_genomes -c bioconda -c conda-forge \
    "checkm-genome=1.4.0" "python=3.12" mash bbmap entrez-direct ncbi-datasets-cli

# Recommended either way: pin a current openjdk explicitly for security
# patches, rather than relying on whatever transitive version satisfies
# checkm-genome's Java dependency (can be an old patch release):
mamba install -n gather_genomes -c conda-forge "openjdk=25"
```

**CheckM1 marker-set selection (`--checkm-marker-set`).** `checkm lineage_wf`'s
memory-hungry step is placing *every* genome in CheckM's reference tree
(gPlace) -- but that placement only ever feeds one decision, which marker
set to score the genome against, and genomes from the same taxon almost
always land on the same set. `--checkm-marker-set auto` (the default)
exploits this: it places a handful of MASH-diverse representatives instead
of every genome, and if they all agree on one marker set, applies it to
everyone (rescuing any genome that scores suspiciously low under the
borrowed set by re-placing it for real). If the representatives *disagree* —
the deep/heterogeneous-clade case, e.g. a class like Alphaproteobacteria
containing distinct lineages such as Rickettsiales — `auto` falls back to
placing every genome, exactly like today's behavior, rather than risk
assigning the wrong set. `--checkm-marker-set reps` always takes the
representative-based path (no disagreement fallback); `lineage` is today's
behavior verbatim; `taxon` instead runs CheckM's coarser named-taxon
`taxonomy_wf`, explicit opt-in only. None of this applies under
`--qc-tool checkm2`, which has no marker-set-selection concept.

No manual reference-data step is needed: `checkm-genome`'s own post-link hook
downloads its ~1.8 GB reference data tarball from Zenodo and runs `checkm data
setRoot` automatically the first time it's installed into an env. To avoid
that network fetch (e.g. on an air-gapped build host), pre-stage a local copy
of `checkm_data_2015_01_16.tar.gz` and export `CHECKM_DATA_PATH=/path/to/that/tarball`
before running `conda install`/`mamba create` — the post-link hook copies from
there instead of fetching it.

Inside the Apptainer/Singularity container, `gather_genomes` is already on `PATH`
and includes both CheckM2 and CheckM1 — see [readmes/README_APPTAINER.md](readmes/README_APPTAINER.md).
Because `--qc-tool auto` (the default) picks CheckM1 whenever a `checkm` binary
is on `PATH`, this means **the container's default QC engine is CheckM1**, not
CheckM2; pass `--qc-tool checkm2` explicitly if you want the old DIAMOND-based
behavior instead.

### Basic Usage

```bash
# Simple run with existing databases
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --threads 32

# With genome downloading for novel taxa
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --gather-script utils/gather_filter_asms.sh \
    --threads 32

# Initial setup (create databases from scratch)
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --orthophyl-runs orthophyl_runs.tsv \
    --threads 32

# Build a database from genomes already on disk (QC runs by default)
python orthophyl_pipeline_wrapper.py \
    --genome-dir /data/my_isolates/ \
    --clade-name MyIsolates \
    --database-dir databases/ \
    --output-dir results/ \
    --threads 32
```

### Input File Format

**assemblies.tsv** (tab-separated):
```
/path/to/genome1.fnad__Bacteria;p__Actinomycetota;c__Thermoleophilia;o__Gaiellales;f__Gaiellaceae;g__VAXT01;s__genome1_id
/path/to/genome2.fnad__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia_coligenome2_id
```

Columns:
1. **assembly_path**: Full path to genome FASTA file
2. **taxonomy**: GTDB-format taxonomy string
3. **assembly_id** (optional): Identifier (defaults to filename stem)

---

## Common Usage Examples

### Example 1: Standard Run with Existing Databases

```bash
python orthophyl_pipeline_wrapper.py \
    --input my_assemblies.tsv \
    --database-dir /data/phylo_databases/ \
    --output-dir /results/my_project/ \
    --threads 32
```

**Use case**: You have pre-built databases and want to place new assemblies

### Example 2: Enable Genome Downloading for Novel Taxa

```bash
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --gather-script utils/gather_filter_asms.sh \
    --threads 32
```

**Use case**: Assemblies may include novel taxa requiring NCBI genome downloads

### Example 3: Resume from Checkpoint

```bash
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --resume \
    --threads 32
```

**Use case**: Pipeline was interrupted; resume from last checkpoint

### Example 4: Low-Memory Mode

```bash
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --gather-script utils/gather_filter_asms.sh \
    --low-ram --use-bbmap \
    --threads 16
```

**Use case**: Running on systems with limited RAM (<64 GB)

### Example 5: Build a Database from Genomes Already on Disk

```bash
python orthophyl_pipeline_wrapper.py \
    --genome-dir /data/my_isolates/ \
    --clade-name Pseudomonas \
    --database-dir databases/ \
    --output-dir results/ \
    --gather-script utils/gather_filter_asms.sh \
    --threads 32
```

**Use case**: You have your own assemblies (unpublished isolates, a curated set) and want
a searchable, routable OrthoPhyl database out of them, without going through NCBI. See
**[readmes/README_USAGE.md](readmes/README_USAGE.md)** for QC-skipping, naming clades
that aren't formally assigned by NCBI, and taxonomy-routability details.

**📝 For worked examples across all three modes (batch/taxon/local-genome), see
[readmes/README_USAGE.md](readmes/README_USAGE.md)**

---

## Essential Configuration

Flags are grouped below by subject, matching `--help`'s layout.

### Mode selection (mutually exclusive, one required)

| Argument | Description | Default |
|----------|-------------|---------|
| `--input` | Input TSV: assembly_path, taxonomy, [id]. Batch mode. | - |
| `--taxon` | Taxon name for NCBI auto-gather mode (e.g. "Methylorubrum"). | - |
| `--genome-dir` | Directory of genomes already on disk (local mode; requires `--clade-name`). | - |

### Core

| Argument | Description | Default |
|----------|-------------|---------|
| `--database-dir` | Directory containing `*_db` databases (required) | - |
| `--output-dir` | Output directory for all results | `<database-dir>/.pipeline_runs/<taxon>_<timestamp>` |

### Run control

| Argument | Description | Default |
|----------|-------------|---------|
| `--resume` | Resume from last checkpoint | False |
| `--dry-run` | Show what would be executed without running anything | False |
| `--skip-download` | Skip genome downloading (use existing genomes) | False |
| `--update-existing` | Update existing database with new assemblies (taxon mode only) | False |

### Performance

| Argument | Description | Default |
|----------|-------------|---------|
| `--threads` | Number of threads | 8 |
| `--low-ram` | Reduced-memory CheckM2 mode (`--lowmem`); no effect under `--qc-tool checkm1` | False |
| `--use-bbmap` | Use bbmap instead of CheckM1/CheckM2 for genome stats (faster, less RAM, no completeness/contamination filtering) | False |
| `--ani-shortlist` | OrthoFinder MASH-shortlist size (`-n`); forced so small databases still get HMMs built | 20 |

### Tree building

Applies to OrthoPhyl builds only (`--taxon`, `--genome-dir`, megatree subclade/backbone
builds, novel-taxon builds in batch mode) -- ReLeaf placement onto an existing tree is
unaffected.

| Argument | Description | Default |
|----------|-------------|---------|
| `--tree-method` | `iqtree`, `fasttree`, or `both`. FastTree is much faster but ReLeaf cannot yet extend a FastTree species tree -- use `both` if you need a ReLeaf-compatible tree too | `iqtree` |
| `--iqtree-model` | Fix the substitution model (e.g. `GTR+F+G4`) instead of running ModelFinder -- the single biggest IQ-TREE speedup on large alignments. Mutually exclusive with `--iqtree-mset` | None (ModelFinder/MFP) |
| `--iqtree-mset` | Restrict ModelFinder to this comma-separated model set (e.g. `GTR` or `HKY,GTR`) instead of testing everything | None |
| `--iqtree-fast` | Pass IQ-TREE's `--fast` (reduced-search quick mode). IQ-TREE refuses `--fast` together with UltraFast Bootstrap (`-B`/`-bb`), and the default options always include `-B 1000` -- so this also requires `--iqtree-options` without `-B`/`-bb` | False |
| `--iqtree-options` | Replace the default IQ-TREE species-tree argument string (`--lmap 2000 --symtest -B 1000 -t PARS --ninit 2`) outright, e.g. to drop `--symtest`/`-B 1000` | None |

```bash
# Skip ModelFinder entirely with a fixed model -- fastest IQ-TREE option
python orthophyl_pipeline_wrapper.py --taxon Methylorubrum \
  --database-dir databases/ --output-dir results/ --threads 32 \
  --iqtree-model GTR+F+G4

# FastTree instead of IQ-TREE -- fastest overall, but not ReLeaf-able
python orthophyl_pipeline_wrapper.py --taxon Methylorubrum \
  --database-dir databases/ --output-dir results/ --threads 32 \
  --tree-method fasttree

# Keep ModelFinder but restrict the search space, and drop bootstrapping
python orthophyl_pipeline_wrapper.py --taxon Methylorubrum \
  --database-dir databases/ --output-dir results/ --threads 32 \
  --iqtree-mset GTR --iqtree-options "-t PARS --ninit 2"

# --iqtree-fast requires dropping -B 1000 via --iqtree-options (IQ-TREE
# rejects --fast + UltraFast Bootstrap together)
python orthophyl_pipeline_wrapper.py --taxon Methylorubrum \
  --database-dir databases/ --output-dir results/ --threads 32 \
  --iqtree-fast --iqtree-options "--symtest --lmap 2000 -t PARS --ninit 2"
```

### Gather / QC

| Argument | Description | Default |
|----------|-------------|---------|
| `--gather-script` | Path to genome download script | `utils/gather_filter_asms.sh` (next to the wrapper) |
| `--orthophyl-runs` | TSV for initial database creation | None |
| `--must-keep` | Accessions that must survive QC, or the run aborts with a per-metric report | None |
| `--keep-failing-query` | Let a failing query genome through with a warning instead of aborting | False |
| `--skip-qc` | Skip genome QC (CheckM1/CheckM2) on `--genome-dir` genomes | False |
| `--qc-tool` | `checkm1` (no DIAMOND, slower, restores a real `duplication_ratio`), `checkm2` (DIAMOND-based, faster, hardcodes `duplication_ratio`=0.00), or `auto` (picks `checkm1` if a `checkm` binary is on PATH, else `checkm2`) | `auto` |
| `--gplace-max-memory` | Soft RAM hint for `checkm1`'s gPlace step (e.g. `3G`) -- empirically not a hard cap (~2.9x overshoot observed); batching is what actually bounds memory. Rejected together with `--qc-tool checkm2` | auto-sized |
| `--checkm-marker-set` | `checkm1`-only: how each genome's marker set is chosen -- `auto` (places a few MASH reps instead of every genome; falls back to `lineage` if the reps disagree, e.g. across a deep/heterogeneous clade), `reps` (always places only reps, rescuing any genome that scores low under its borrowed set), `lineage` (today's behavior -- real `lineage_wf`, i.e. gPlace, on every genome), or `taxon` (named-taxon `taxonomy_wf`, coarser, explicit opt-in). Rejected together with `--qc-tool checkm2` / `--use-bbmap` | `auto` |
| `--checkm-reps` | `reps`/`auto` marker-set modes only: how many diverse MASH representatives to place with real `lineage_wf` | `10` |
| `--checkm-taxon-min-genomes` | `taxon` marker-set mode only: minimum genome count a named CheckM `taxon_list` entry must have to qualify; falls back to `auto` if none qualify | `20` |

### Taxon mode (`--taxon`)

| Argument | Description | Default |
|----------|-------------|---------|
| `--taxon-rank` | Taxonomic rank for the `--taxon` query (species/genus/family/order/class/phylum) | auto-detect |

### Local genome-ingest mode (`--genome-dir`)

| Argument | Description | Default |
|----------|-------------|---------|
| `--clade-name` | Names the clade/database (required with `--genome-dir`) | - |
| `--clade-taxonomy` | Full GTDB taxonomy string, used verbatim, for clades that don't resolve against NCBI | None |
| `--clade-rank` | GTDB rank letter (`d`..`s`) an unresolvable `--clade-name` is attached at | `g` (genus) |

### Large-taxon handling

| Argument | Description | Default |
|----------|-------------|---------|
| `--max-tree-genomes` | Single-tree ceiling before diverse subsampling (or `--megatree`) kicks in | 2000 |
| `--subsample-size` | Target genome count for the diverse MASH subsample | 500 |
| `--max-total-genomes` | Guardrail for the opt-in megatree partitioner (O(n²) distance array) | 25000 |

### Megatree (opt-in, `--megatree`)

| Argument | Description | Default |
|----------|-------------|---------|
| `--megatree` | Partition an oversized taxon into subclades + a backbone instead of subsampling to one tree. Supported with `--genome-dir` (not combinable with `--skip-qc`). | False |
| `--backbone-reps` | Diverse representatives each subclade contributes to the backbone | 5 |
| `--subclade-size` | Per-subclade genome ceiling | 150 |
| `--conflict-min-support` | Support threshold for flagging a backbone/subclade bipartition conflict | 90 |
| `--megatree-lazy` | Defer building subclades with no query at partition time; build on demand later. Implies `--megatree`. | False |
| `--megatree-hmm-reuse` | Give every subclade the backbone's orthogroup HMMs instead of its own OrthoFinder run. Implies `--megatree`. | False |
| `--megatree-hmm-reuse-skip-leftover` | With `--megatree-hmm-reuse`, drop genes unmatched by the backbone's HMMs instead of clustering them. Implies `--megatree`. | False |
| `--placement` | Tie-break for a query matching both a subclade and the backbone (`subclade`/`backbone`) | `subclade` |

### Geographic figures (opt-in, `--geo`)

Auto-generates a country-annotated tree, a world map of sample origins, and
lines joining the top-K closest cross-country genome pairs by patristic
distance after each published tree, landing under `<results-dir>/figures/`.
Routed queries (batch mode) or `--geo-highlight`-listed genomes are
highlighted on the figures with their own nearest-neighbor map and TSVs.
Figure generation is non-fatal; a missing `matplotlib` is checked fatally at
startup. `--genome-dir` mode has no NCBI location metadata, so `--geo-tsv
genome_id<TAB>location` is required there.

| Argument | Description | Default |
|----------|-------------|---------|
| `--geo` | Generate the geo tree + map figures after each published tree. | False |
| `--geo-tsv` | `genome_id<TAB>location` TSV, merged on top of (or substituting for) NCBI `geo_loc_name` metadata. Implies `--geo`. | - |
| `--geo-top-k` | Number of closest cross-country genome pairs to draw lines for. | 100 |
| `--geo-format` | Output image format (`png`/`svg`/`pdf`). | `png` |
| `--geo-highlight` | Extra genomes to highlight (comma list or file). Implies `--geo`. | - |
| `--geo-query-top-k` | Nearest-neighbor lines per highlighted genome on the query map. | 25 |

**🔧 For the full writeup (query highlighting, all outputs, per-flag details), see
[Advanced Features § Geographic Figures](readmes/README_ADVANCED_FEATURES.md#12-geographic-figures---geo)**

### Low importance

| Argument | Description | Default |
|----------|-------------|---------|
| `-v`, `--verbose` | `-v` shows subprocess stdout, `-vv` shows stdout and stderr | 0 |

**🔧 For complete configuration reference, see [Technical Reference](readmes/README_TECHNICAL_REFERENCE.md#configuration-options)**

---

## Common Issues & Solutions

### 1. "No databases found" Error

**Problem**: Pipeline cannot find any database directories

**Solution**:
```bash
# Check database directory structure
ls -la databases/
# Should contain *_db directories with database_config.json files

# If empty, initialize with orthophyl_runs.tsv
python orthophyl_pipeline_wrapper.py \
    --input assemblies.tsv \
    --database-dir databases/ \
    --output-dir results/ \
    --orthophyl-runs orthophyl_runs.tsv
```

### 2. Checkpoint Resume Not Working

**Problem**: `--resume` flag doesn't skip completed phases

**Solution**:
```bash
# If you passed --output-dir explicitly, check it has checkpoint files
ls results/checkpoints/

# If missing, checkpoints may have been deleted
# Re-run without --resume to start fresh
```

If `--output-dir` was omitted on the original run, `--resume` alone (still
without `--output-dir`) automatically reuses the newest matching prior run
dir under `<database-dir>/.pipeline_runs/<taxon>_<timestamp>/` -- no need to
dig up the exact timestamped path. If no matching run is found, it logs a
warning and starts a fresh run instead of resuming nothing. Pass
`--output-dir` explicitly to pin down a specific run.

### 3. Out of Memory During Genome QC

**Problem**: CheckM2 fails with memory errors. Its internal `diamond blastp`
step has RSS that varies wildly block-to-block regardless of thread count,
`--block-size`, or `--lowmem` -- it can OOM-kill even at a conservative
thread count.

**Solution**:
```bash
# Option A: switch to CheckM1 + gPlace -- no DIAMOND step. Auto-selected if a
# 'checkm' binary is on PATH (--qc-tool auto, the default), or force it
# explicitly. Slower (~46s/genome in testing) and restores a real
# duplication_ratio metric that CheckM2 hardcoded to 0.00, so existing
# --max-dup/--max-contam thresholds may newly flag genomes that used to pass.
python orthophyl_pipeline_wrapper.py \
    --qc-tool checkm1 \
    --threads 16

# --gplace-max-memory lowers CheckM1's soft RAM hint, but it is NOT an
# enforced cap (~2.9x overshoot observed empirically). Memory is actually
# bounded by batching, not this flag.

# Option A.1: --checkm-marker-set auto (CheckM1's own default) goes further --
# it places only a handful of MASH-diverse representatives instead of every
# genome, which is what actually drives gPlace's memory use, and applies
# their marker set to everyone else (falling back to placing every genome
# if the representatives disagree, e.g. for a deep/heterogeneous clade).
# No flag needed to opt in; --checkm-marker-set lineage opts back out.

# Option B: stay on CheckM2 but reduce its RAM use, or skip QC entirely
python orthophyl_pipeline_wrapper.py \
    --low-ram --use-bbmap \
    --threads 16  # Reduce threads
```

### 4. NCBI Download Failures

**Problem**: Genome downloads timeout or fail

**Solution**:
- Check internet connection
- NCBI servers may be temporarily down
- Use `--resume` to retry failed downloads
- Consider downloading genomes manually

### 5. ReLeaf Fails with "HMM profiles not found"

**Problem**: Database missing HMM profiles

**Solution**:
```bash
# Check database structure
ls databases/MyDatabase_db/orthophyl_run/OG_alignmentsToHMM/hmms_final/

# If missing, database may be incomplete
# Rebuild database from OrthoPhyl output
```

**🔍 For comprehensive troubleshooting, see [Troubleshooting Guide](readmes/README_TROUBLESHOOTING.md)**

---

## Performance Considerations

### Resource Requirements

**Minimum**:
- 16 GB RAM
- 8 CPU cores
- 100 GB disk space

**Recommended**:
- 64 GB RAM
- 32 CPU cores
- 500 GB disk space (for large datasets)

### Optimization Tips

1. **Thread Allocation**:
   ```bash
   # Use 80% of available cores
   --threads 32  # on 40-core system
   ```

2. **Low-Memory Systems**:
   ```bash
   # Switch genome QC off DIAMOND-based CheckM2 entirely (recommended first)
   --qc-tool checkm1

   # Or reduce CheckM2's own RAM use / skip QC stats
   --low-ram --use-bbmap
   ```

3. **Large Datasets** (>100 assemblies):
   - Split input into batches
   - Process sequentially
   - Merge results manually

4. **Network Optimization**:
   - Run downloads during off-peak hours
   - Use local genome cache if available

### Runtime Estimates

| Dataset Size | ReLeaf Route | OrthoPhyl Route (with download) |
|--------------|--------------|----------------------------------|
| 1-10 assemblies | 1-3 hours | 6-12 hours |
| 10-50 assemblies | 3-8 hours | 12-24 hours |
| 50-100 assemblies | 8-16 hours | 24-48 hours |

*Estimates based on 32-core system with 64 GB RAM*

---

## Detailed Documentation

### 🧬 Core Pipelines (OrthoPhyl & ReLeaf)

- **[OrthoPhyl & ReLeaf Guide](README_OrthoPhyl_ReLeaf.md)** - Full documentation for the underlying pipelines the wrapper orchestrates
  - Installation (Singularity & manual/conda)
  - Running OrthoPhyl and ReLeaf directly
  - Command-line reference and examples
  - Notes, known errors, and citation

### 📖 Understanding the Pipeline

- **[Pipeline Phases](readmes/README_PIPELINE_PHASES.md)** - Detailed walkthrough of all pipeline phases
  - Phase 1: Initialization
  - Phase 2: Assembly Routing
  - Phase 3a: ReLeaf Route (Matched Databases)
  - Phase 3b: OrthoPhyl Route (Novel Taxa)
  - Phase 3c: Subclade-Build Route (Lazy Subclades)
  - Phase 4: Results Aggregation
  - Routing Workflow Diagram: flowchart of `--taxon` create vs. `--input` query
    routing across taxon scale (subsample / `--megatree` / `--megatree-lazy` / `--placement`)

- **[Technical Reference](readmes/README_TECHNICAL_REFERENCE.md)** - Comprehensive technical documentation
  - Architecture & Component Interaction
  - Script Dependencies
  - Input/Output Specifications
  - Configuration Options
  - Checkpoint System
  - File Format Specifications

### 🚀 Running & Configuring

- **[Usage Guide](readmes/README_USAGE.md)** - Worked examples for all three modes
  - Batch mode: standard runs, initial setup, resume, low-memory, QC requirements
  - Taxon mode: create/update databases directly from a taxon name
  - Local genome-ingest mode: build a database from genomes already on disk, QC
    by default (`--skip-qc` to opt out), naming a clade NCBI doesn't recognize
    (`--clade-name`, `--clade-taxonomy`), taxonomy provenance and routability

- **[Advanced Features](readmes/README_ADVANCED_FEATURES.md)** - Power user features
  - Custom routing logic
  - Database versioning
  - Parallel batch processing
  - Custom quality filters
  - Integration with HPC schedulers
  - Performance tuning
  - Debugging modes

### 🐳 Containers & Testing

- **[Apptainer/Singularity Containers](readmes/README_APPTAINER.md)** - Container usage guide
  - Pulling from Sylabs Cloud, or building the image yourself
  - Bind-mount semantics (identity binds) and moving databases between host and container
  - Running in containers, including the test suite
  - HPC integration

### 🔍 Reference & Recovery

- **[Troubleshooting Guide](readmes/README_TROUBLESHOOTING.md)** - Comprehensive problem-solving
  - Common errors and solutions
  - Database issues
  - Memory problems
  - Network failures
  - Checkpoint recovery
  - Log file analysis
  - Debug mode usage

---

## Citation & Support

### Citation

If you use OrthoPhyl in your research, please cite:

> Earl A Middlebrook, Robab Katani, Jeanne M Fair, OrthoPhyl—streamlining large-scale, orthology-based phylogenomic studies of bacteria at broad evolutionary scales, *G3 Genes|Genomes|Genetics*, Volume 14, Issue 8, August 2024, jkae119, https://doi.org/10.1093/g3journal/jkae119

### Support

- **Issues**: Report bugs via GitHub Issues
- **Questions**: Contact the development team
- **Documentation**: See detailed guides in `readmes/` directory

### License

OrthoPhyl is distributed under the GNU General Public License v3.0. See [GPLv3.pdf](GPLv3.pdf) for details.

---

**📚 [Back to Top](#orthophyl-pipeline-wrapper-v2)** | **🚀 [Quick Start](#quick-start)** | **📖 [Detailed Documentation](#detailed-documentation)**
