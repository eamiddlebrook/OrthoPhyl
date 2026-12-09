#!/bin/bash
# USAGE:
# utils/gather_genomes.X.sh taxID_# PATH_TO/output_dir_name

#checkM2 needs its own conda ENV (DIAMOND/lightgbm deps conflict with the base)
# Inside a Singularity/Docker container the gather_genomes env is already on
#   PATH (see the container %environment section), and $HOME maps to the host
#   home -- sourcing the host .bash_profile and running `conda activate` there
#   would (wrongly) put the *host* checkm2 on PATH, which cannot execute inside
#   the container ("required file not found"). So only activate the env when
#   NOT in a container, matching the guard in OrthoPhyl.sh.
if [[ -z ${SINGULARITY_CONTAINER+x} ]] && [[ -z ${DOCKER+x} ]] && [[ -z ${APPTAINER_CONTAINER+x} ]]
then
	source ~/.bash_profile
	echo "To create conda env use
conda create -n gather_genomes \
-c bioconda -c conda-forge \
checkm2 bbmap entrez-direct ncbi-datasets-cli
then download the CheckM2 DIAMOND database once with:
checkm2 database --download

For CheckM1 (gPlace-based, --qc-tool checkm1) add checkm-genome>=1.4.0,
gtdb-gplace, and mash to the same env (mamba, not conda, is needed for a
clean solve -- conda's solver wants to downgrade an unrelated openjdk pin),
then point it at reference data once with:
checkm data setRoot /path/to/checkm_data

mash is only needed for --checkm-marker-set reps/auto (the default); it is
unused under lineage/taxon and under --qc-tool checkm2.
"
	conda activate gather_genomes || exit
fi


# Resolve the repo root from this script's own location (utils/), so the helper
#   python scripts can be found regardless of the caller's cwd. Resolved before
#   any `cd` happens below. Deliberately NOT named $script_home -- that variable
#   belongs to OrthoPhyl.sh/ReLeaf.sh and this script is exec'd, not sourced.
gather_script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
gather_repo_root="$(dirname "$gather_script_dir")"
metadata_parser="${gather_repo_root}/python_scripts/parse_asm_metadata.py"
if [ ! -f "$metadata_parser" ]; then
	echo "ERROR: helper not found: $metadata_parser" >&2
	echo "  (expected at <repo>/python_scripts/ relative to $gather_script_dir)" >&2
	exit 1
fi
redundancy_filter="${gather_repo_root}/python_scripts/filter_redundant_genomes.py"
if [ ! -f "$redundancy_filter" ]; then
	echo "ERROR: helper not found: $redundancy_filter" >&2
	echo "  (expected at <repo>/python_scripts/ relative to $gather_script_dir)" >&2
	exit 1
fi
geo_provenance_tool="${gather_repo_root}/python_scripts/geo_provenance.py"
if [ ! -f "$geo_provenance_tool" ]; then
	echo "ERROR: helper not found: $geo_provenance_tool" >&2
	echo "  (expected at <repo>/python_scripts/ relative to $gather_script_dir)" >&2
	exit 1
fi
# Used only by CheckM1's --checkm-marker-set reps/auto/taxon modes (see
#   get_stats_with_checkM1 below); checked up front for the same fail-fast
#   reason as the helpers above.
checkm1_marker_sets_tool="${gather_repo_root}/python_scripts/checkm1_marker_sets.py"
if [ ! -f "$checkm1_marker_sets_tool" ]; then
	echo "ERROR: helper not found: $checkm1_marker_sets_tool" >&2
	echo "  (expected at <repo>/python_scripts/ relative to $gather_script_dir)" >&2
	exit 1
fi
subsample_genomes_tool="${gather_repo_root}/python_scripts/subsample_genomes.py"
if [ ! -f "$subsample_genomes_tool" ]; then
	echo "ERROR: helper not found: $subsample_genomes_tool" >&2
	echo "  (expected at <repo>/python_scripts/ relative to $gather_script_dir)" >&2
	exit 1
fi

export taxon="$1"
# deal with WD below
threads=$3

# NCBI Entrez query term used by the esearch metadata steps below.
#   The "txid" prefix is only valid for a numeric taxID; a taxon *name*
#   must be used bare (e.g. "Gloeotrichia[organism]"). The wrapper may pass
#   either form, so pick the right one here instead of hardcoding "txid".
if [[ "$taxon" =~ ^[0-9]+$ ]]; then
	export entrez_query="txid${taxon}[organism]"
else
	export entrez_query="${taxon}[organism]"
fi

# Filesystem-safe form of the taxon for use in output filenames. A binomial
#   like "Pseudomonas aeruginosa" contains a space, which would word-split or
#   cause "ambiguous redirect" errors if used bare in a filename/redirect.
#   Only used for naming; the real $taxon (spaces intact, quoted) is passed to
#   NCBI tools.
export taxon_safe="${taxon// /_}"

# Low-memory / stats-engine flags.
#   CheckM2 replaces the old CheckM1 pplacer/reference-tree design (which
#   OOM-killed even with --reduced_tree) with DIAMOND + pretrained ML models.
#   Its --lowmem flag halves DIAMOND's RAM use at the cost of runtime. The
#   legacy --reduced_tree flag is accepted as an alias for --lowmem so old
#   invocations (and the wrapper) keep working.
lowmem_flag=""
use_bbmap=false

# Which completeness/contamination engine to use. "auto" (the default) picks
#   CheckM1 1.4.0+gPlace (checkm lineage_wf) if a `checkm` binary is on PATH,
#   else falls back to CheckM2 -- this keeps a container built with CheckM2
#   only (no recipe change yet for CheckM1) working unchanged. CheckM1 removed
#   DIAMOND's unbounded per-block memory spikes entirely (see
#   calc_gplace_max_memory below) at the cost of being much slower and of
#   restoring a real duplication_ratio metric that CheckM2 could not compute
#   (CheckM2 always wrote a 0.00 placeholder) -- existing MAX_dup/MAX_contam
#   thresholds now actually bind under CheckM1, which can flag genomes CheckM2
#   never would. An explicit --qc-tool value whose binary is missing is a
#   hard error rather than a silent fallback.
qc_tool="auto"

# Explicit override for the thread count passed to CheckM2's internal DIAMOND
#   call, or to CheckM1's `checkm lineage_wf -t` (see calc_checkm_threads /
#   calc_checkm1_threads below). Empty means auto-size (CheckM2: from RAM;
#   CheckM1: just the general pipeline thread count).
checkm_threads_override=""

# Explicit override for CheckM1's --gplace_max_memory (see
#   calc_gplace_max_memory below). Empty means auto-size from RAM. Ignored
#   under CheckM2.
gplace_max_memory_override=""

# CheckM1 marker-set selection mode (CheckM1 only -- ignored under CheckM2,
#   with a warning). See get_stats_with_checkM1 below for the full mechanics:
#     lineage: today's behavior, full `lineage_wf` placement for every genome.
#     reps:    place only --checkm-reps diverse (MASH max-min) representatives,
#              then borrow each rep's marker-set chain for every genome
#              assigned to it by nearest-MASH-distance, with a rescue pass
#              (real lineage_wf) for any genome that scores low under its
#              borrowed set.
#     auto:    like reps, but only trusts the borrowed sets if all reps agree
#              on one selected marker set (the shallow/homogeneous-clade case);
#              falls back to full lineage_wf if they disagree (a deep or
#              heterogeneous clade may need different sets for different
#              subclades) or if mash is unavailable or N is too small to
#              bother sampling. This is the default.
#     taxon:   use CheckM's named taxonomic marker set (`taxonomy_wf`) instead
#              of a tree-placement set. Coarser than the others (see
#              checkm_taxon_min_genomes below) -- explicit opt-in only.
checkm_marker_set="auto"

# --checkm-reps: how many diverse representatives to place under reps/auto.
#   Empty means the default (10), applied once parsing is done so --checkm-reps
#   is not required to precede --checkm-marker-set on the command line.
checkm_reps_override=""

# --checkm-taxon: "rank:Name;rank:Name;..." candidates for --checkm-marker-set
#   taxon, most specific first (e.g. "species:Bacillus anthracis;genus:Bacillus").
#   Required when checkm_marker_set=taxon; unused otherwise.
checkm_taxon_arg=""

# --checkm-taxon-min-genomes: floor on the genome count (per `checkm
#   taxon_list`) a candidate taxon must have been built from to qualify, so
#   taxon mode doesn't pick an undersized/unreliable named set. Default 20.
checkm_taxon_min_genomes=20

# Pick the thread count to pass to CheckM2's internal DIAMOND call.
#   DIAMOND's memory scales heavily with thread count, separately from
#   --lowmem's block-size reduction -- confirmed empirically: --threads 10
#   drove DIAMOND's RSS past 10.5GB and still climbing toward OOM against the
#   ~3GB uniref100 DB even with --lowmem, while --threads 2 plateaued stable
#   at ~4.3GB. The general pipeline $threads value is tuned for
#   Prodigal/OrthoFinder/etc., which don't share this profile, so size this
#   independently: --checkm-threads overrides outright; otherwise budget from
#   /proc/meminfo's MemAvailable using a ~3GB base (DB + --lowmem block-size
#   index) + ~1GB per thread, at 80% of available RAM to leave headroom for
#   the rest of the pipeline and any other processes on the host. Never
#   exceeds the general pipeline thread count.
#
#   CheckM2-only -- do NOT reuse for CheckM1 (see calc_checkm1_threads below).
#   This formula is deliberately pessimistic about per-thread memory because
#   DIAMOND's is; applying it to CheckM1 throttles it for no reason (e.g. it
#   collapses to 1 thread on a host with <8GB MemAvailable, regardless of
#   --threads) since CheckM1's marker-ID step doesn't share that profile.
calc_checkm_threads () {
	if [ -n "$checkm_threads_override" ]; then
		echo "$checkm_threads_override"
		return
	fi
	local mem_avail_kb
	mem_avail_kb=$(awk '/MemAvailable:/{print $2}' /proc/meminfo 2>/dev/null)
	if [ -z "$mem_avail_kb" ]; then
		# /proc/meminfo unavailable (e.g. some container/VM setups) -- fall
		#   back to the general pipeline thread count rather than guessing.
		echo "$threads"
		return
	fi
	local mem_avail_gb=$(( mem_avail_kb / 1024 / 1024 ))
	local budget_gb=$(( mem_avail_gb * 80 / 100 ))
	local auto_threads=$(( (budget_gb - 3) / 1 ))
	[ "$auto_threads" -lt 1 ] && auto_threads=1
	[ "$auto_threads" -gt "$threads" ] && auto_threads=$threads
	echo "$auto_threads"
}

# Pick the thread count to pass to CheckM1's `checkm lineage_wf -t`.
#   Unlike CheckM2/DIAMOND, CheckM1's marker-ID step (pyhmmer) is memory-flat
#   regardless of thread count (~1.8GB RSS observed in prototype testing,
#   independent of -t), and gPlace's memory is governed separately by
#   --gplace_max_memory + get_stats_with_checkM1's batching -- so there is no
#   DIAMOND-style memory-per-thread tradeoff to budget against here. Just use
#   the general pipeline thread count (or the explicit override); CheckM1 is
#   CPU-bound and slow (~46s/genome at 4 threads in testing), so throttling it
#   below $threads only makes that worse for no memory benefit.
calc_checkm1_threads () {
	if [ -n "$checkm_threads_override" ]; then
		echo "$checkm_threads_override"
		return
	fi
	echo "$threads"
}

# Pick the --gplace_max_memory value for CheckM1's `checkm lineage_wf` call.
#   Empirically (prototype test, 250 genomes / 4 threads, 15GB-RAM host),
#   --gplace_max_memory is a SOFT hint, not an enforced cap: a 6G cap peaked
#   at 12.5GB (OOM-killed by an external watchdog) and a 3G cap peaked at
#   8.68GB (survived) -- roughly a 2.9x overshoot in both trials. There is no
#   way to bound gPlace's actual peak directly, so this picks a cap well
#   below available RAM (dividing by that same ~3x overshoot factor) and
#   relies on get_stats_with_checkM1's batching (below) to additionally bound
#   how much input gPlace ever sees in one call -- the 3G/250-genome
#   combination is the only one actually verified.
calc_gplace_max_memory () {
	if [ -n "$gplace_max_memory_override" ]; then
		echo "$gplace_max_memory_override"
		return
	fi
	local mem_avail_kb
	mem_avail_kb=$(awk '/MemAvailable:/{print $2}' /proc/meminfo 2>/dev/null)
	if [ -z "$mem_avail_kb" ]; then
		# /proc/meminfo unavailable -- fall back to the value verified empirically
		#   on the 15GB test host rather than guessing higher.
		echo "3G"
		return
	fi
	local mem_avail_gb=$(( mem_avail_kb / 1024 / 1024 ))
	local budget_gb=$(( mem_avail_gb * 80 / 100 ))
	local cap_gb=$(( budget_gb / 3 ))
	[ "$cap_gb" -lt 1 ] && cap_gb=1
	echo "${cap_gb}G"
}

# Genome-retention controls (see stage_query_genomes / enforce_must_keep below).
#   query_genomes_arg : comma-separated local FASTA paths supplied by the wrapper
#                       that are QC'd alongside the downloads.
#   must_keep_arg     : comma-separated accessions OR a path to a file with one
#                       accession per line; these MUST survive QC or the run aborts.
#   keep_failing_query: if true, a query genome that fails QC is kept with a loud
#                       warning instead of aborting.
query_genomes_arg=""
must_keep_arg=""
keep_failing_query=false

# Phase gating for the subclade-partitioning workflow. By default the script runs
#   the full download+QC pipeline (both flags false). The wrapper can split the two
#   halves so it can MASH-partition the raw download set BEFORE the (expensive) QC
#   pass and then QC only the subclade(s) it actually builds:
#     --download-only : run download/dedup/metadata/aggregate/stage_query, then STOP
#                       before QC. Leaves raw genomes in $wd/assemblies_all.TMP/*.fna.
#     --qc-only       : skip all download steps; assume $wd/assemblies_all.TMP/*.fna
#                       already exists (pre-staged by the caller) and run only the
#                       stats -> threshold -> must-keep -> redundancy -> genomes_to_keep
#                       QC steps.
#   The two are mutually exclusive.
download_only=false
qc_only=false

# Opt-in network lookup (ROR API) of the submitter org's own coordinates,
#   used by annotate_geo_provenance to compute submitter_km/latlon_vs_submitter.
#   Off by default: it's an extra network dependency for a flag-only check.
ror_lookup=false

# Parse optional flags. --query-genomes and --must-keep take a value, given either
#   as the next token ("--must-keep GCF_x,GCF_y") or inline ("--must-keep=GCF_x,...").
prev_flag=""
for arg in "$@"; do
    case "$prev_flag" in
        --query-genomes)        query_genomes_arg="$arg";          prev_flag=""; continue ;;
        --must-keep)            must_keep_arg="$arg";              prev_flag=""; continue ;;
        --checkm-threads)       checkm_threads_override="$arg";    prev_flag=""; continue ;;
        --qc-tool)               qc_tool="$arg";                    prev_flag=""; continue ;;
        --gplace-max-memory)    gplace_max_memory_override="$arg"; prev_flag=""; continue ;;
        --checkm-marker-set)    checkm_marker_set="$arg";          prev_flag=""; continue ;;
        --checkm-reps)          checkm_reps_override="$arg";       prev_flag=""; continue ;;
        --checkm-taxon)         checkm_taxon_arg="$arg";           prev_flag=""; continue ;;
        --checkm-taxon-min-genomes) checkm_taxon_min_genomes="$arg"; prev_flag=""; continue ;;
    esac
    case "$arg" in
        --lowmem|--reduced_tree)
            lowmem_flag="--lowmem"
            echo "Low RAM mode enabled: passing --lowmem to CheckM2" ;;
        --use-bbmap)
            use_bbmap=true
            echo "Using bbmap statswrapper instead of CheckM2 for genome statistics" ;;
        --keep-failing-query)
            keep_failing_query=true
            echo "Query genomes that fail QC will be kept with a warning (not aborted)" ;;
        --download-only)
            download_only=true
            echo "Download-only mode: will stop before QC (raw genomes left in assemblies_all.TMP/)" ;;
        --qc-only)
            qc_only=true
            echo "QC-only mode: skipping download, QC-ing pre-staged assemblies_all.TMP/" ;;
        --ror-lookup)
            ror_lookup=true
            echo "ROR lookup enabled: geo-provenance annotation will look up" \
                "submitter org coordinates via the ROR API" ;;
        --query-genomes=*)      query_genomes_arg="${arg#*=}" ;;
        --must-keep=*)          must_keep_arg="${arg#*=}" ;;
        --checkm-threads=*)     checkm_threads_override="${arg#*=}" ;;
        --qc-tool=*)            qc_tool="${arg#*=}" ;;
        --gplace-max-memory=*)  gplace_max_memory_override="${arg#*=}" ;;
        --checkm-marker-set=*)  checkm_marker_set="${arg#*=}" ;;
        --checkm-reps=*)        checkm_reps_override="${arg#*=}" ;;
        --checkm-taxon=*)       checkm_taxon_arg="${arg#*=}" ;;
        --checkm-taxon-min-genomes=*) checkm_taxon_min_genomes="${arg#*=}" ;;
        --query-genomes|--must-keep|--checkm-threads|--qc-tool|--gplace-max-memory|--checkm-marker-set|--checkm-reps|--checkm-taxon|--checkm-taxon-min-genomes) prev_flag="$arg" ;;
    esac
done

if [ -n "$checkm_threads_override" ]; then
    echo "CheckM thread override: using $checkm_threads_override thread(s) for CheckM's internal search (CheckM2 DIAMOND or CheckM1 marker-ID)"
fi

if [ "$download_only" = true ] && [ "$qc_only" = true ]; then
    echo "ERROR: --download-only and --qc-only are mutually exclusive" >&2
    exit 1
fi

# Resolve --qc-tool now (not lazily inside get_stats_with_checkM/1) so a bad
#   explicit value fails fast rather than after the (slow) download phase.
case "$qc_tool" in
    auto)
        if command -v checkm >/dev/null 2>&1; then
            qc_tool="checkm1"
            echo "QC tool: auto-selected CheckM1 (gPlace) -- 'checkm' found on PATH"
        else
            qc_tool="checkm2"
            echo "QC tool: auto-selected CheckM2 -- no 'checkm' (CheckM1) binary on PATH"
        fi
        ;;
    checkm1)
        command -v checkm >/dev/null 2>&1 || {
            echo "ERROR: --qc-tool checkm1 requested but 'checkm' is not on PATH." >&2
            echo "       Install checkm-genome>=1.4.0 + gtdb-gplace in this env, or" >&2
            echo "       drop --qc-tool to auto-select, or pass --qc-tool checkm2." >&2
            exit 1
        }
        echo "QC tool: CheckM1 (gPlace), explicitly requested" ;;
    checkm2)
        command -v checkm2 >/dev/null 2>&1 || {
            echo "ERROR: --qc-tool checkm2 requested but 'checkm2' is not on PATH." >&2
            exit 1
        }
        echo "QC tool: CheckM2, explicitly requested" ;;
    *)
        echo "ERROR: unknown --qc-tool '$qc_tool' (expected: auto, checkm1, checkm2)" >&2
        exit 1 ;;
esac
if [[ -n "$lowmem_flag" && "$qc_tool" == "checkm1" ]]; then
    echo "NOTE: --lowmem/--reduced_tree has no effect under --qc-tool checkm1" \
        "(CheckM2-only flag); use --gplace-max-memory instead."
fi

# Resolve --checkm-marker-set now, for the same fail-fast reason as --qc-tool
#   above. Only meaningful under CheckM1 -- warn and ignore otherwise rather
#   than erroring, since the wrapper may pass these through unconditionally.
if [ "$qc_tool" != "checkm1" ]; then
    if [ "$checkm_marker_set" != "auto" ] || [ -n "$checkm_reps_override" ] \
        || [ -n "$checkm_taxon_arg" ]; then
        echo "NOTE: --checkm-marker-set/--checkm-reps/--checkm-taxon have no effect" \
            "under --qc-tool $qc_tool (CheckM1-only); ignoring."
    fi
    checkm_marker_set="auto"
else
    case "$checkm_marker_set" in
        auto|reps|lineage|taxon) ;;
        *)
            echo "ERROR: unknown --checkm-marker-set '$checkm_marker_set'" \
                "(expected: auto, reps, lineage, taxon)" >&2
            exit 1 ;;
    esac
    if ! [[ "$checkm_taxon_min_genomes" =~ ^[0-9]+$ ]]; then
        echo "ERROR: --checkm-taxon-min-genomes must be a non-negative integer," \
            "got '$checkm_taxon_min_genomes'" >&2
        exit 1
    fi
    if [ "$checkm_marker_set" = "taxon" ] && [ -z "$checkm_taxon_arg" ]; then
        echo "ERROR: --checkm-marker-set taxon requires --checkm-taxon" \
            "'rank:Name;rank:Name;...' (most specific first)" >&2
        exit 1
    fi
    checkm_reps=${checkm_reps_override:-10}
    if ! [[ "$checkm_reps" =~ ^[0-9]+$ ]] || [ "$checkm_reps" -lt 1 ]; then
        echo "ERROR: --checkm-reps must be a positive integer, got '$checkm_reps'" >&2
        exit 1
    fi
    if [[ "$checkm_marker_set" == "reps" || "$checkm_marker_set" == "auto" ]] \
        && ! command -v mash >/dev/null 2>&1; then
        if [ "$checkm_marker_set" = "auto" ]; then
            echo "NOTE: --checkm-marker-set auto requested but 'mash' is not on PATH;" \
                "falling back to full lineage_wf placement for every genome."
            checkm_marker_set="lineage"
        else
            echo "ERROR: --checkm-marker-set reps requires 'mash' on PATH" \
                "(used to pick diverse representatives)." >&2
            exit 1
        fi
    fi
    echo "CheckM1 marker-set mode: $checkm_marker_set" \
        "$( [ "$checkm_marker_set" = "reps" -o "$checkm_marker_set" = "auto" ] && echo "(--checkm-reps $checkm_reps)" )"
fi

# Resolve the genome-retention inputs while still in the caller's CWD (the paths
#   may be relative). must_keep_set / query_paths are newline-delimited.
#   must_keep accepts either a file (one accession per line) or a comma-sep list.
must_keep_set=""
if [ -n "$must_keep_arg" ]; then
    if [ -f "$must_keep_arg" ]; then
        must_keep_set=$(grep -v '^[[:space:]]*$' "$must_keep_arg" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
    else
        must_keep_set=$(echo "$must_keep_arg" | tr ',' '\n' | grep -v '^[[:space:]]*$' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
    fi
fi
# Absolutize each query genome path so it survives the upcoming `cd $wd`.
query_paths=""
if [ -n "$query_genomes_arg" ]; then
    while IFS= read -r qp; do
        [ -z "$qp" ] && continue
        if [ "${qp:0:1}" != "/" ]; then
            qp="$(cd "$(dirname "$qp")" 2>/dev/null && pwd)/$(basename "$qp")"
        fi
        query_paths+="${qp}"$'\n'
    done <<< "$(echo "$query_genomes_arg" | tr ',' '\n')"
fi

## Convert wd to absolute path (handles relative paths, ~, and absolute paths)
if [[ "$2" = ~* ]]; then
    # Expand tilde
    wd="${2/#\~/$HOME}"
elif [[ "$2" = /* ]]; then
	# Already absolute path
    export wd="$2"
else
    # Relative path - make absolute
	export wd="$(cd "$(dirname "$2")" 2>/dev/null && pwd)/$(basename "$2")"
fi


echo "Working directory (absolute): $wd"
# Set these if you hav a good idea of the expected values
# if not, set to "default" and they will be set as the average+-(3*stddev)
# of course stddev is a bit weird because the values are almost surely not normal..
# NOTE: N50 is checkM's definition (length of contig, not number)
MIN_LEN="default"
MAX_LEN="default"
MIN_N50="default"
MIN_GC="default"
MAX_GC="default"
MAX_dup="default"
MIN_completeness="95"
MAX_contam="3.0"

MAX_dup_default="0.02"
MIN_completness_default="98"
MAX_contam_default="0.2"

#taxonomy_check=FALSE

# -p so --qc-only can run into a wd the caller pre-populated with assemblies_all.TMP/,
#   and so a re-run doesn't error on the existing dir.
mkdir -p $wd
cd $wd || (echo $wd "doesnt exist...exiting" ; exit)
mkdir -p ./assemblies_datasets_uniq
echo "Output will be in $wd"

# Pick a temp dir that is BOTH writable AND short, then point every temp-dir
#   var at it. Two container constraints collide here:
#     * Singularity's image /tmp is read-only, which breaks edirect's
#       nquire/mktemp ("mktemp: ... Read-only file system") -> needs writable.
#     * Tools that bind an AF_UNIX socket under $TMPDIR (edirect helpers, and
#       any multiprocessing.Manager) hit a hard 108-char kernel path limit. A
#       temp dir deep under $wd overflows it ("OSError: AF_UNIX path too long")
#       -> needs short.
#   /dev/shm is tmpfs (RAM-backed) -- needed first in a container, where /tmp
#   is read-only. On a bare host it's writable too, so trying it first would
#   silently route CheckM2/DIAMOND's large spill+sort temp files through RAM
#   instead of disk, which can exhaust memory even with CheckM2 --lowmem on a
#   memory-constrained host. Prefer real disk (/tmp, $HOME, $wd) first outside
#   a container; keep /dev/shm first only when actually containerized, matching
#   the guard above.
if [[ -z ${SINGULARITY_CONTAINER+x} ]] && [[ -z ${DOCKER+x} ]] && [[ -z ${APPTAINER_CONTAINER+x} ]]
then
	tmp_bases=(/tmp "$HOME" "$wd" /dev/shm)
else
	tmp_bases=(/dev/shm /tmp "$HOME" "$wd")
fi
op_tmp=""
for base in "${tmp_bases[@]}"; do
	if [ -d "$base" ] && [ -w "$base" ]; then
		op_tmp=$(mktemp -d "$base/op_tmp.XXXXXX" 2>/dev/null) && break
	fi
done
if [ -z "$op_tmp" ]; then
	echo "ERROR: could not create a writable temp dir (tried ${tmp_bases[*]})" >&2
	exit 1
fi
export TMPDIR="$op_tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"
# clean up the scratch dir when the script exits (any reason)
trap 'rm -rf "$op_tmp"' EXIT
echo "Using temp dir (writable + short for CheckM AF_UNIX sockets): $TMPDIR"

#######################################################
#### Declare main function for gather genomes pipe ####
#######################################################
# comment out function calls ass needed
main () {
	# --- Download half (skipped in --qc-only mode) ---
	if [ "$qc_only" != true ]; then
		get_NCBI_genomes
		filter_NCBI_genomes
		get_asm_metadata
		get_non_datasets_assemblies
		get_all_asm_list
		get_biosample_GEOdata
		merge_metadata_geoloc
		all_sample_metadata
		annotate_geo_provenance
		aggregate_assemblies "$wd"/assemblies_all.TMP
		# Add user-supplied query genomes to the input set so they are QC'd
		#   alongside the downloads (rather than bypassing the filter).
		stage_query_genomes
		#filter_asm_by_taxCheck
	fi

	# In --download-only mode, stop here: the raw, un-QC'd genomes are now in
	#   $wd/assemblies_all.TMP/ for the caller to MASH-partition before QC.
	if [ "$download_only" = true ]; then
		echo "Download-only mode complete: raw assemblies in $wd/assemblies_all.TMP/"
		return 0
	fi

	# --- QC half (skipped in --download-only mode, above) ---
	# In --qc-only mode the caller must have pre-staged $wd/assemblies_all.TMP/*.fna.
	if [ "$qc_only" = true ]; then
		# Count with `find`, not `ls -A DIR/*.fna`: the glob expands onto one
		#   command line and blows ARG_MAX at large genome counts (verified at
		#   ~70k files), which made this guard report "none found" and abort a
		#   perfectly good staged set.
		if [ ! -d "$wd"/assemblies_all.TMP ] || \
		   [ "$(find "$wd"/assemblies_all.TMP -maxdepth 1 -name '*.fna' -print -quit 2>/dev/null | wc -l)" -eq 0 ]; then
			echo "ERROR: --qc-only requires pre-staged genomes in $wd/assemblies_all.TMP/ (none found)" >&2
			exit 1
		fi
		# Query genomes may have been staged into assemblies_all.TMP by the caller;
		#   still record their stems so enforce_must_keep can cross-check them.
		stage_query_genomes
	fi

	# Choose stats method based on flag
	if [ "$use_bbmap" = true ]; then
		get_asm_stats "$wd"/assemblies_all.TMP/
	elif [ "$qc_tool" = "checkm1" ]; then
		get_stats_with_checkM1 "$wd"/assemblies_all.TMP/ $wd/checkM_out genome fna
	else
		get_stats_with_checkM "$wd"/assemblies_all.TMP/ $wd/checkM_out genome fna
	fi
	filter_asm_by_stats $MIN_LEN $MAX_LEN $MIN_N50 $MIN_GC $MAX_GC $MAX_dup $MIN_completeness $MAX_contam
	get_all_asms_to_remove
	# Abort (or, for queries, warn) if any required genome failed QC.
	enforce_must_keep
	filter_for_redundancy
}

stage_query_genomes () {
	# Copy any --query-genomes FASTAs into the download set (assemblies_all.TMP)
	#   as <stem>.fna so they flow through stats -> threshold filter -> removal
	#   -> redundancy exactly like the downloaded assemblies. Records each staged
	#   stem in $wd/query_genome_names for enforce_must_keep to cross-check.
	#   query_set (this global) holds the same list, newline-delimited.
	query_set=""
	:> "$wd"/query_genome_names
	[ -z "$query_paths" ] && return 0
	echo ""
	echo "#######################################"
	echo "####### Stage query genomes ###########"
	echo "#######  for QC filtering  ############"
	echo "#######################################"
	echo ""
	mkdir -p "$wd"/assemblies_all.TMP
	while IFS= read -r qp; do
		[ -z "$qp" ] && continue
		if [ ! -f "$qp" ]; then
			echo "ERROR: --query-genomes path not found: $qp" >&2
			exit 1
		fi
		base=$(basename "$qp")
		# normalize .fasta/.fa/.fna -> stem, then write as <stem>.fna
		stem="${base%.*}"
		cp "$qp" "$wd"/assemblies_all.TMP/"$stem".fna
		query_set+="${stem}"$'\n'
		echo "$stem" >> "$wd"/query_genome_names
		echo "  Staged query genome: $stem (from $base)"
	done <<< "$query_paths"
}

get_NCBI_genomes () {
echo "
#########################################
####### Get taxon $taxon genomes ########
####### From NCBI using datasets ########
#########################################
"
	# this might be a little redundant if I can grab GCF/GCAs from assemblies DB
	#   However, DLing with assembly's ftp path using wget
	#   led to a few corrupt gz files (~6/150)
	#   while 0/880 DL'd with datasets were corrupt
	#   Plus datasets is natively multithreaded
	
	# Download with retry logic for NCBI server failures
	max_retries=3
	attempt=1
	success=false
	
	while [ $attempt -le $max_retries ] && [ "$success" = "false" ]; do
		echo "Download attempt $attempt of $max_retries..."
		
		# Clean up any partial downloads from previous attempts
		if [ $attempt -gt 1 ]; then
			echo "Cleaning up partial downloads from previous attempt..."
			rm -rf ncbi_dataset ncbi_dataset.zip README.md rehydrate.log
		fi
		
		# Download and dehydrate
		if datasets download genome taxon "$taxon" --dehydrated; then
			if unzip -o -q ncbi_dataset.zip; then
				# Rehydrate with error checking
				if datasets rehydrate --gzip --directory ./ 2>&1 | tee rehydrate.log; then
					# Check for 503 errors in output
					if grep -q "503 Service Unavailable" rehydrate.log; then
						unavailable_count=$(grep -c "503 Service Unavailable" rehydrate.log)
						echo "WARNING: $unavailable_count files unavailable due to NCBI server errors (503)"
						
						# Check if we got at least some files
						if [ -d "ncbi_dataset/data" ]; then
							retrieved_count=$(ls ncbi_dataset/data/ | grep -c GC)
							echo "Retrieved $retrieved_count assemblies (some failed)"
							
							if [ $retrieved_count -gt 0 ]; then
								if [ $attempt -lt $max_retries ]; then
									echo "Will retry to get missing files..."
								else
									echo "WARNING: Proceeding with $retrieved_count assemblies (some downloads failed)"
									echo "You may want to re-run this later to get complete dataset"
									success=true
								fi
							else
								echo "ERROR: No assemblies retrieved"
							fi
						else
							echo "ERROR: ncbi_dataset/data/ directory not created"
						fi
					else
						# No errors in rehydration
						echo "✓ Download completed successfully"
						success=true
					fi
				else
					echo "ERROR: Rehydration failed"
				fi
			else
				echo "ERROR: Failed to unzip ncbi_dataset.zip"
			fi
		else
			echo "ERROR: datasets download command failed"
		fi
		
		# If not successful and more retries available, wait and retry
		if [ "$success" = "false" ] && [ $attempt -lt $max_retries ]; then
			# Exponential backoff: 30s, 60s, 120s
			wait_time=$((30 * 2**(attempt-1)))
			echo "Waiting ${wait_time}s before retry (NCBI servers may be overloaded)..."
			sleep $wait_time
		fi
		
		attempt=$((attempt + 1))
	done
	
	if [ "$success" = "false" ]; then
		echo "ERROR: Failed to download genomes after $max_retries attempts"
		echo "NCBI servers may be experiencing issues. Try again later."
		exit 1
	fi
	
	# generate a file with all accessions grabbed by datasets
	ls ncbi_dataset/data/ | grep GC > assemblies_datasets.names
}


filter_NCBI_genomes () {
echo "
#################################################
####### Remove RefSeq/Genbank redundancy ########
####### Prefering to keep RefSeq entries ########
#################################################
"
	# make a list of nonredundant accessions (using GCF if both are present)
	cat assemblies_datasets.names | grep GCF > assemblies_datasets_refseq.names
	cat assemblies_datasets.names | grep GCA > assemblies_datasets_genbank.names
	cat assemblies_datasets_refseq.names | sed 's/GCF_//g' > assemblies_datasets_refseq.edit.names
	cat assemblies_datasets_genbank.names | sed 's/GCA_//g' > assemblies_datasets_genbank.edit.names
	comm -13 assemblies_datasets_refseq.edit.names assemblies_datasets_genbank.edit.names \
		| sed 's/^/GCA_/g' > assemblies_datasets_genbank.uniq.names
	comm -23 assemblies_datasets_refseq.edit.names assemblies_datasets_genbank.edit.names \
		| sed 's/^/GCF_/g' > assemblies_datasets_refseq.uniq.names
	comm -12 assemblies_datasets_refseq.edit.names assemblies_datasets_genbank.edit.names \
		| sed 's/^/GCF_/g' > assemblies_datasets_refseq.union.names
	cat assemblies_datasets_refseq.union.names \
		assemblies_datasets_refseq.uniq.names \
		assemblies_datasets_genbank.uniq.names \
		>  assemblies_datasets_uniq.names

	# move all nonredundant assemblies to another dir (./assemblies_datasets_uniq/)
	#   errors when there are only unplaced scaffold files
	cat assemblies_datasets_uniq.names | \
	while read -r I ; do cat ncbi_dataset/data/${I}/*fna.gz \
		> ./assemblies_datasets_uniq/$I.fna.gz ; done
	#pretty messy. errors for all asseemblies without "unplaced*" in it (could fix - too lazy)
	#cat assemblies_datasets_uniq.names | \
	#while read -r I ; do cp ncbi_dataset/data/${I}/unplace* ./assemblies_datasets_uniq/$I.fna.gz ; done
}

# Run `esearch -db DB -query QUERY | esummary > OUT` with bounded retries.
#   NCBI's eutils endpoint drops connections intermittently (e.g.
#   "curl (56) SSL_ERROR_SYSCALL"), and edirect does not always recover on its
#   own. Retry a few times and verify the result actually contains records.
#   Returns 0 on success (OUT has >=1 DocumentSummary), 1 on persistent failure.
run_esearch_with_retry () {
	local db="$1"
	local query="$2"
	local out="$3"
	local max_retries=3
	local attempt=1

	while [ $attempt -le $max_retries ]; do
		echo "esearch attempt $attempt of $max_retries (db=$db, query=$query)..."
		if esearch -db "$db" -query "$query" | esummary > "$out" 2>/dev/null \
			&& grep -q "<DocumentSummary" "$out"; then
			echo "✓ esearch on $db returned records"
			return 0
		fi
		echo "WARNING: esearch on $db failed or returned no records (attempt $attempt)"
		attempt=$((attempt + 1))
	done

	echo "ERROR: esearch on $db failed after $max_retries attempts (query=$query)"
	return 1
}

get_asm_metadata () {
        echo "################################################"
        echo "##### mapping biosample to GB accesstions ######"
        echo "################################################"
	if ! run_esearch_with_retry assembly "$entrez_query" All-${taxon_safe}-info.assembly.xml; then
		# datasets (get_NCBI_genomes) already fetched the bulk assemblies;
		# this metadata only drives supplementary (non-datasets) downloads.
		# Degrade gracefully with an empty table so the downstream grep -vf
		# in get_non_datasets_assemblies has something to read.
		echo "WARNING: proceeding without assembly metadata; supplementary (non-datasets) assemblies will be skipped."
		:> All-${taxon_safe}.assembly.BS_to_meta
		return 0
	fi
	# Parse the XML by ELEMENT NAME, not by column position.
	#   The old `xtract -element A B C ...` emitted one whitespace-separated
	#   token per MATCHED element, so a repeated element silently shifted every
	#   later column right. <Sub_value> repeats whenever an assembly has more
	#   than one Infraspecie entry (e.g. both a culture-collection ID and a
	#   strain name), which pushed taxonomy-check-status into the geolocation
	#   column -- the long-standing "geolocation shows up as OK" bug. On a real
	#   75,155-row Pseudomonas run, 2,150 rows (2.9%) were corrupted this way.
	#   Keying on element names guarantees exactly 10 columns per record.
	python3 "$metadata_parser" parse-assembly-xml \
		--xml All-${taxon_safe}-info.assembly.xml \
		--out All-${taxon_safe}.assembly.BS_to_meta \
		|| { echo "ERROR: get_asm_metadata XML parse failed" >&2 ; exit 1 ; }
}

get_non_datasets_assemblies () {
	echo "############################################"
	echo "###### Identify and DL all assemblies ######"
	echo "#### in NCBI asm DB but not in datasets ####"
	echo "############################################"

	#get info for assemblies not in datasets
	#  Uses All-${taxon_safe}.assembly.BS_to_meta to identify asm accessions
	#  Set-difference in python: the old `grep -vf assemblies_datasets_uniq.names`
	#    matched ~100k accessions as regexes against every line. This checks the
	#    RefSeq/GenBank columns against a set instead.
	python3 "$metadata_parser" exclude-downloaded \
		--meta All-${taxon_safe}.assembly.BS_to_meta \
		--downloaded assemblies_datasets_uniq.names \
		--out assemblies_not_in_datasets.BS_to_meta \
		|| { echo "ERROR: get_non_datasets_assemblies filter failed" >&2 ; exit 1 ; }

	mkdir assemblies_additional
	cd assemblies_additional
	cat ../assemblies_not_in_datasets.BS_to_meta |
	sed 's/ /_/g' |
	while read BS GCF GCA species strain GB_path RS_path TaxID
	do
		if [ $RS_path != "NA" ]
		then
			RS_file="${RS_path##*/}_genomic.fna.gz"
                        RS_path_full="${RS_path}/${RS_file}"
            wget "$RS_path_full"
			mv $RS_file $GCF.fna.gz
			# if gz file corrupt, try again
			if gunzip -t $GCF.fna.gz
			then
				echo "$GCF.fna.gz DL'd without error"
			else
				wget "$RS_path_full"
				mv $RS_file $GCF.fna.gz
			fi
		elif [ $GB_path != "NA" ]
		then
			GB_file="${GB_path##*/}_genomic.fna.gz"
			GB_path_full="${GB_path}/${GB_file}"
			wget "$GB_path_full"
			mv $GB_file $GCA.fna.gz
			# if gz file corrupt, try again
			if gunzip -t $GCA.fna.gz
			then
					echo "$GCA.fna.gz DL'd without error"
			else
					wget "$GB_path_full"
					mv $GB_file $GCA.fna.gz
			fi

		else
			echo "No Path for $GCF or $GCA assembly of $BS"
		fi
	done
	cd $wd
}

get_all_asm_list () {
	echo "###########################################"
        echo "##### Make a list of all assemblies  ######"
        echo "###########################################"
        :> all_asm_acc
        for I in $(ls assemblies_additional/)
        do
                J=$(basename ${I%.*.*})
                echo ${J} >> all_asm_acc
        done
        for I in $(ls assemblies_datasets_uniq/)
        do
                J=$(basename ${I%.*.*})
                echo ${J} >> all_asm_acc
        done
}

get_biosample_GEOdata () {
        echo "################################################"
        echo "##### mapping biosample to geo locations  ######"
	echo "###########   or Isolation country   ###########"
        echo "################################################"
	# grab XML file with all brucalla info from BioSample DB
	if ! run_esearch_with_retry biosample "$entrez_query" All-${taxon_safe}-info.biosample.xml; then
		# Geolocation is decorative metadata; degrade gracefully to an empty
		# table so merge_metadata_geoloc still has a file to join against.
		echo "WARNING: proceeding without biosample geolocation metadata."
		:> All-${taxon_safe}.biosample.BS_to_Geoloc
		return 0
	fi
	# Extract the geo_loc_name Attribute by name and normalize it in python,
	#   replacing the xtract + 7-`sed` + 2-`awk` pipeline. Same output contract
	#   (accession<TAB>location): "India: Pune" -> "India", missing/unknown/
	#   not-collected spellings -> "Unknown", absent -> "NA", spaces -> "_".
	python3 "$metadata_parser" parse-biosample-xml \
		--xml All-${taxon_safe}-info.biosample.xml \
		--out All-${taxon_safe}.biosample.BS_to_Geoloc \
		|| { echo "ERROR: get_biosample_GEOdata XML parse failed" >&2 ; exit 1 ; }
}

merge_metadata_geoloc () {
	echo "################################################"
	echo "#####  add Geoloc data to metadata file   ######"
	echo "################################################"
	# Hash join on the BioSample accession, in python.
	#   The old bash version was a nested `while read` loop that re-`cat`ed the
	#   ENTIRE geoloc file once per assembly row -- O(n*m) shell iterations plus a
	#   fork per row. On a 100k-assembly taxon that is ~1e10 iterations and it
	#   dominated the whole gather runtime. python_scripts/parse_asm_metadata.py
	#   does the same INNER join in one linear pass with a dict.
	python3 "$metadata_parser" merge-geoloc \
		--meta All-${taxon_safe}.assembly.BS_to_meta \
		--geoloc All-${taxon_safe}.biosample.BS_to_Geoloc \
		--out All-${taxon_safe}.BS_to_all_meta \
		|| { echo "ERROR: merge_metadata_geoloc failed" >&2 ; exit 1 ; }
}

all_sample_metadata () {
	echo "################################################"
        echo "##### Filter all_metadata for assemblies  ######"
	echo "################################################"
	# Set-membership filter + column projection, in python.
	#   The old version piped through `grep -f all_asm_acc.GCF` (and .GCA), which
	#   compiles ~100k accessions as REGEXES and matches every one against every
	#   line -- twice over the whole table. Set lookup on the accession column is
	#   O(1) per row. It also fixes two `grep -f` false positives: an accession
	#   matching inside an FTP path column, and GCF_000123456.1 matching
	#   GCF_000123456.10 (substring, not exact).
	#   --out-gcf/--out-gca reproduce the intermediate accession lists the bash
	#   version left behind, so all_asm_acc.GCF/.GCA still exist for inspection.
	python3 "$metadata_parser" filter-by-acc \
		--meta All-${taxon_safe}.BS_to_all_meta \
		--acc-list all_asm_acc \
		--out all_asm_acc_metadata \
		--out-gcf all_asm_acc.GCF \
		--out-gca all_asm_acc.GCA \
		|| { echo "ERROR: all_sample_metadata failed" >&2 ; exit 1 ; }
}

annotate_geo_provenance () {
	echo "################################################"
	echo "##### Flag submitter-vs-sample geolocation ####"
	echo "################################################"
	# Appends submitter_country/geo_vs_submitter/latlon_country/latlon_vs_geo/
	#   submitter_km/latlon_vs_submitter to all_asm_acc_metadata (cols 14-19)
	#   and writes a per-genome geo_provenance_report.tsv -- flags only,
	#   never drops or relabels a row. Non-fatal: a genuinely new/mismatched
	#   NCBI schema should not block the whole gather run over decorative
	#   metadata, so on failure we warn and leave the 13-column file in place.
	ror_args=()
	if [ "$ror_lookup" = true ]; then
		ror_args=(--ror --ror-cache "$wd"/ror_cache.json)
	fi
	if python3 "$geo_provenance_tool" annotate \
		--meta all_asm_acc_metadata \
		--out all_asm_acc_metadata.geo_provenance.tmp \
		--report geo_provenance_report.tsv \
		"${ror_args[@]}"
	then
		mv all_asm_acc_metadata.geo_provenance.tmp all_asm_acc_metadata
	else
		echo "WARNING: annotate_geo_provenance failed; continuing with the" \
			"13-column all_asm_acc_metadata (no submitter_country/" \
			"geo_vs_submitter/latlon_* columns)." >&2
		rm -f all_asm_acc_metadata.geo_provenance.tmp
	fi
}

aggregate_assemblies () {
	echo "#####################################"
        echo "##### Create directory with all #####"
	echo "####### assemblies gunzip'd  ########"
        echo "#####################################"
	cd $wd
	out_dir=$1
	mkdir -p $out_dir
	# Use `find | xargs`, NOT `for I in $(ls DIR/*.gz)`.
	#   The old form expanded every path onto one command line, which blows the
	#   ARG_MAX limit on large taxa: at 70,951 assemblies `ls` dies with
	#   "Argument list too long" AND the surrounding for-loop still exits 0, so
	#   the run silently continued with ZERO decompressed genomes. find streams
	#   the list instead, and -P parallelises the gunzip across cores.
	for src in assemblies_additional assemblies_datasets_uniq
	do
		[ -d "$wd/$src" ] || continue
		find "$wd/$src" -maxdepth 1 -name '*.gz' -print0 \
			| xargs -0 -r -P "${threads:-1}" -I '{}' \
				bash -c 'f="$1"; b="$(basename "${f%.*.*}")"; \
					gunzip -c "$f" > "'"$out_dir"'/${b}.fna"' _ '{}'
	done

	n_out=$(find "$out_dir" -maxdepth 1 -name '*.fna' | wc -l)
	echo "aggregate_assemblies: $n_out decompressed genomes in $out_dir"
	if [ "$n_out" -eq 0 ]; then
		echo "ERROR: aggregate_assemblies produced no genomes" >&2
		exit 1
	fi
}

filter_asm_by_taxCheck () {
        echo "#####################################################"
        echo "###### filter out assemblies with inconclusive ######"
        echo "##### taxonomy checks or other metadata values  #####"
        echo "#####################################################"
	cat all_asm_acc_metadata |\
		awk '{if ($6 != "OK") print $1}' \
		> assemblies_to_remove.taxCheck
}

get_stats_with_checkM () {
	echo "############################################################"
        echo "###### Run CheckM2 to get completeness, contamination ######"
        echo "####### and general assembly  metrics for filtering  #######"
        echo "############################################################"
	# CheckM2 (DIAMOND + pretrained ML models) replaces legacy CheckM1's
	#   pplacer/reference-tree placement, which OOM-killed even with
	#   --reduced_tree. There is no per-genome memory blow-up, so we run the
	#   whole assembly folder in a single `checkm2 predict` call instead of
	#   splitting into 200-genome pplacer batches.
	checkM_input=$1
    checkM_dir=$2
	checkM_type=$3
	suffix=$4

	# DIAMOND's memory scales heavily with thread count, independent of
	#   --lowmem's block-size reduction (confirmed empirically: --threads 10
	#   drove DIAMOND's RSS past 10.5GB and still climbing toward OOM against
	#   the ~3GB uniref100 DB even with --lowmem, while --threads 2 plateaued
	#   stable at ~4.3GB). The general pipeline $threads value is tuned for
	#   Prodigal/OrthoFinder/etc., not for this, so pick a CheckM2-specific
	#   thread count: use --checkm-threads if the caller gave one, otherwise
	#   auto-size it from available RAM.
	checkm_threads=$(calc_checkm_threads)
	echo "  Using $checkm_threads thread(s) for CheckM2/DIAMOND (pipeline threads: $threads)"

	# CheckM2 takes a folder + extension. Predicted-protein input uses --genes
	#   (the gather scripts only ever pass "genome", but keep the branch).
	# --force lets a re-run overwrite a non-empty output dir (CheckM2 aborts
	#   otherwise); the dir is recreated fresh each QC run anyway.
	if [[ $checkM_type == "protien" ]]
	then
		checkM_args="--threads $checkm_threads --genes -x $suffix --force $lowmem_flag"
	elif [[ $checkM_type == "genome" ]]
	then
		checkM_args="--threads $checkm_threads -x $suffix --force $lowmem_flag"
	else
		echo "Unknown checkM input type" && exit
	fi

	if [[ -n "$lowmem_flag" ]]; then
		echo "  Using CheckM2 --lowmem (low RAM mode)"
	fi
	mkdir $checkM_dir
	cd $checkM_dir || exit

	echo "  Running CheckM2 predict with args: ${checkM_args}"
	checkm2 predict ${checkM_args} --input "$checkM_input" --output-directory "$checkM_dir"
	checkm_rc=$?
	# CheckM2 can still be OOM-killed (SIGKILL -> exit 137) or fail silently. If
	# we do not abort here, aggregation below produces a header-only stats file,
	# the stats filter matches nothing, and EVERY raw assembly is passed
	# downstream unfiltered. Fail loudly instead.
	if [ $checkm_rc -ne 0 ]
	then
		echo "ERROR: CheckM2 predict exited with code $checkm_rc." >&2
		echo "       If this is an out-of-memory kill, re-run with --lowmem (low RAM" >&2
		echo "       mode) or --use-bbmap, or allocate more memory. Aborting so" >&2
		echo "       unfiltered assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi
	# Even on a 0 exit code, verify CheckM2 actually wrote its report table.
	quality_report="${checkM_dir}/quality_report.tsv"
	if [ ! -s "$quality_report" ]
	then
		echo "ERROR: CheckM2 produced no report output:" >&2
		echo "       missing or empty $quality_report" >&2
		echo "       CheckM2 likely crashed (possibly OOM). Aborting so unfiltered" >&2
		echo "       assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi

	# Aggregate CheckM2 output into the legacy 18-column stats layout that
	#   filter_asm_by_stats consumes (it reads: acc[1], dup[11], completeness[12],
	#   contamination[13], GC[14], Genome-size[16], scaff_N50[18]).
	#   CheckM2 has no marker-copy duplication metric, so duplication_ratio is a
	#   placeholder (0.00), exactly like the bbmap path. Columns are matched by
	#   HEADER NAME because CheckM2's column order changes with mode/--genes.
	echo "acc lineage #markerGenes #genomes_based_on missing 1copy 2copy 3copy 4copy 5+copy duplication_ratio completeness contamination GC GC_std Genome-size #scaffs scaff_N50" \
		> $wd/assemblies_all.stats.txt
	awk -F'\t' '
		NR==1 {
			for (i=1; i<=NF; i++) col[$i]=i
			next
		}
		{
			name=$(col["Name"]); comp=$(col["Completeness"]); cont=$(col["Contamination"])
			gc=$(col["GC_Content"]); size=$(col["Genome_Size"]); n50=$(col["Contig_N50"])
			nctg=(col["Total_Contigs"] ? $(col["Total_Contigs"]) : "NA")
			# acc lineage mark genomes missing 1c 2c 3c 4c 5c dup comp contam GC GCstd size scaffs N50
			print name,"checkm2","NA","NA","NA","NA","NA","NA","NA","NA","0.00",comp,cont,gc,"NA",size,nctg,n50
		}
	' "$quality_report" \
		>> $wd/assemblies_all.stats.txt

	# Sanity check: every input assembly must have a stats row. A mismatch means
	# CheckM2 silently dropped genomes (partial crash) -- abort rather than let the
	# stats filter under-report and pass unfiltered assemblies downstream.
	n_input=$(ls $checkM_input/*.$suffix 2>/dev/null | wc -l)
	n_stats=$(tail -n +2 $wd/assemblies_all.stats.txt | wc -l)
	echo "  CheckM2 stats: $n_stats rows for $n_input input assemblies"
	if [ "$n_stats" -eq 0 ]
	then
		echo "ERROR: CheckM2 produced no per-assembly stats ($wd/assemblies_all.stats.txt" >&2
		echo "       contains only a header). Aborting so unfiltered assemblies are NOT" >&2
		echo "       passed to OrthoPhyl." >&2
		exit 1
	fi
	if [ "$n_stats" -ne "$n_input" ]
	then
		echo "ERROR: CheckM2 stats row count ($n_stats) does not match the number of" >&2
		echo "       input assemblies ($n_input). CheckM2 likely crashed on some genomes." >&2
		echo "       Aborting so partially-filtered assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi
}

# Shared failure handling for a single checkm invocation (lineage_wf,
#   taxonomy_wf, or analyze+qa) that is expected to write quality_report.tsv
#   to $batch_out. $label is used only in messages (e.g. "batch 1 of 3",
#   "representative placement", "analyze+qa", "taxonomy_wf genus Bacillus").
_checkm1_check_batch_result () {
	local rc="$1" batch_out="$2" label="$3"
	local batch_report="${batch_out}/quality_report.tsv"
	if [ "$rc" -ne 0 ]
	then
		echo "ERROR: CheckM1 $label exited with code $rc." >&2
		echo "       If this is an out-of-memory kill, re-run with a lower" >&2
		echo "       --gplace-max-memory, a lower CHECKM1_BATCH_SIZE, fewer" >&2
		echo "       --checkm-threads, --qc-tool checkm2, or --use-bbmap." >&2
		echo "       If instead gPlace itself refused to start (\"--max_memory ..." >&2
		echo "       is too small\"), the auto-sized cap was too low for this" >&2
		echo "       host/batch -- re-run with a HIGHER --gplace-max-memory" >&2
		echo "       (gPlace's own estimate is in the error above) or a lower" >&2
		echo "       CHECKM1_BATCH_SIZE so fewer genomes are gPlaced at once." >&2
		echo "       Aborting so unfiltered assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi
	if [ ! -s "$batch_report" ]
	then
		echo "ERROR: CheckM1 $label produced no report output:" >&2
		echo "       missing or empty $batch_report" >&2
		echo "       CheckM1 likely crashed (possibly OOM). Aborting so unfiltered" >&2
		echo "       assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi
}

# Batch $in_dir into $batch_size-genome subsets under $out_dir and run real
#   `checkm lineage_wf` on each -- today's full-placement behavior.
#   --checkm-marker-set lineage uses this directly on the whole input;
#   auto's disagreement fallback also uses it on the whole input; the
#   reps/auto rescue pass (_checkm1_assign_and_finish below) uses it on just
#   the small flagged subset. Resumable: a batch whose output already has a
#   valid report is skipped.
_checkm1_batched_lineage_wf () {
	local in_dir="$1" out_dir="$2" args="$3" batch_size="$4" ext="$5"

	mkdir -p "$out_dir"
	cd "$out_dir" || exit

	# Split into $batch_size-genome subsets via symlinks, mirroring the
	#   pre-CheckM2 script's manual batching (same reasoning, different knob:
	#   that script bounded pplacer's RAM this way, this one bounds gPlace's).
	#   -r (relative) matters here: $I is absolute and embeds whatever path
	#   this invocation was given, which can be a host path from a run
	#   outside any container. A plain `ln -s` bakes that absolute string in,
	#   so the link dangles if a later resume reads it back through a
	#   different bind mount. A relative link only encodes the path from
	#   batch_K/ to $in_dir, which is invariant across mounts.
	local J=0 K=0 I
	for I in $(ls "$in_dir"/*."$ext")
	do
		if [ $((J % batch_size)) -eq 0 ]
		then
			K=$((K+1))
			mkdir -p "$out_dir"/batch_${K}
			cd "$out_dir"/batch_${K} || exit
		fi
		ln -sfr "$I" ./
		J=$((J+1))
	done
	cd "$out_dir" || exit

	# checkm lineage_wf refuses to write into an existing output dir, unlike
	#   CheckM2's --force, so each batch_N_out is created fresh by the call
	#   itself -- do not mkdir it ahead of time. On resume, a batch whose
	#   output dir already has a valid report is done; skip it. A batch
	#   whose output dir exists but has no valid report is a stale/partial
	#   attempt (crash, OOM kill) -- clear just that one dir before retrying.
	J=1
	while [ $J -le $K ]
	do
		local batch_in="$out_dir"/batch_${J}
		local batch_out="$out_dir"/batch_${J}_out
		local batch_report="${batch_out}/quality_report.tsv"
		if [ -s "$batch_report" ]
		then
			echo "  CheckM1 batch $J of $K already has a valid report -- resuming past it."
			J=$((J+1))
			continue
		fi
		rm -rf "$batch_out"
		echo "  Running CheckM1 lineage_wf batch $J of $K with args: ${args}"
		checkm lineage_wf ${args} "$batch_in" "$batch_out"
		_checkm1_check_batch_result $? "$batch_out" "batch $J of $K"
		J=$((J+1))
	done
}

# Place only $checkm_reps diverse (MASH max-min) representative genomes with
#   real `checkm lineage_wf`, then record whether they all resolved to the
#   same selected marker set. Used by both --checkm-marker-set reps (which
#   proceeds regardless of agreement) and auto (which only trusts the
#   borrowed sets if they agree). Reads globals set by the caller
#   (checkM_input, checkM_dir, checkM_args, suffix, checkm_threads,
#   checkm_reps); sets _reps_members_file, _reps_lineage_ms, _reps_agree,
#   _reps_uid_summary for the caller to read back.
_checkm1_decide_reps_agreement () {
	local reps_root="$checkM_dir"/_reps
	mkdir -p "$reps_root"
	echo "  Picking $checkm_reps diverse representative genome(s) via MASH max-min..."
	python3 "$subsample_genomes_tool" --genome-dir "$checkM_input" \
		--out-dir "$reps_root" --n "$checkm_reps" --threads "$checkm_threads" \
		|| { echo "ERROR: representative-genome selection (subsample_genomes.py) failed" >&2; exit 1; }
	_reps_members_file="$reps_root"/subsample_members.txt
	if [ ! -s "$_reps_members_file" ]
	then
		echo "ERROR: subsample_genomes.py produced no representative genomes" >&2
		exit 1
	fi

	local reps_in="$reps_root"/bins
	mkdir -p "$reps_in"
	local member
	while IFS= read -r member; do
		[ -z "$member" ] && continue
		ln -sfr "$checkM_input"/"$member" "$reps_in"/
	done < "$_reps_members_file"

	local reps_out="$reps_root"/lineage_out
	if [ -s "$reps_out"/quality_report.tsv ]
	then
		echo "  Representative placement already has a valid report -- resuming past it."
	else
		rm -rf "$reps_out"
		echo "  Running CheckM1 lineage_wf on $checkm_reps representative(s) (full placement)..."
		checkm lineage_wf ${checkM_args} "$reps_in" "$reps_out"
		_checkm1_check_batch_result $? "$reps_out" "representative placement"
	fi
	_reps_lineage_ms="$reps_out"/lineage.ms.gz
	if [ ! -s "$_reps_lineage_ms" ]
	then
		echo "ERROR: CheckM1 did not write a lineage.ms for the representative run" \
			"(expected at $_reps_lineage_ms)" >&2
		exit 1
	fi

	# Extract each rep's selected marker-set UID from "Marker lineage", e.g.
	#   "g__Bacillus (UID902)" -> UID902 -- the same extraction as
	#   checkm1_marker_sets.py's parse_selected_uid, done inline with grep
	#   rather than a per-rep python round-trip since it's a pure string pull.
	local reps_quality="$reps_out"/quality_report.tsv
	local rep_name lineage uid first_uid="" agree=true any_uid=false uid_summary=""
	while IFS=$'\t' read -r rep_name lineage; do
		[ "$rep_name" = "Bin Id" ] && continue
		[ -z "$rep_name" ] && continue
		uid=$(echo "$lineage" | grep -oE 'UID[0-9]+')
		uid_summary="${uid_summary}${rep_name}=${uid:-none}; "
		if [ -z "$uid" ]; then
			agree=false
		elif [ -z "$first_uid" ]; then
			first_uid="$uid"
			any_uid=true
		elif [ "$uid" != "$first_uid" ]; then
			agree=false
		fi
	done < <(awk -F'\t' '
		FNR==1 { for (i=1;i<=NF;i++) col[$i]=i; next }
		{ print $(col["Bin Id"])"\t"$(col["Marker lineage"]) }
	' "$reps_quality")
	[ "$any_uid" = false ] && agree=false
	_reps_agree="$agree"
	_reps_uid_summary="$uid_summary"
	echo "  Representative marker-set UIDs: $uid_summary"
}

# Build the full-size lineage.ms by MASH-assigning every non-rep genome to
#   its nearest representative (mash sketch/dist at the same k/s as
#   subsample_genomes.py -- MUST match or the distances are meaningless),
#   run `checkm analyze`+`qa` once over the WHOLE input with it, then rescue
#   (real lineage_wf) any non-rep genome that scored below $MIN_completeness
#   under its borrowed set. A wrong marker set mostly shows up as missing
#   markers (low Completeness), which is why the rescue gate is Completeness-
#   only, not the full filter_asm_by_stats set. Reads the rep-placement
#   globals set by _checkm1_decide_reps_agreement, plus checkM_input,
#   checkM_dir, checkM_args (for the rescue's real lineage_wf),
#   checkM_args_noplace (analyze/qa don't accept --gplace_max_memory),
#   suffix, checkm_threads, checkm1_batch_size, MIN_completeness.
_checkm1_assign_and_finish () {
	local reps_root="$checkM_dir"/_reps
	local reps_in="$reps_root"/bins

	echo "  Sketching representative(s) for nearest-rep assignment..."
	mash sketch -k 17 -s 5000 -p "$checkm_threads" -o "$reps_root"/reps_combined "$reps_in"/*."$suffix" \
		|| { echo "ERROR: mash sketch of representative genomes failed" >&2; exit 1; }

	local assignment_tsv="$checkM_dir"/rep_assignment.tsv
	: > "$assignment_tsv"
	local member stem
	while IFS= read -r member; do
		[ -z "$member" ] && continue
		stem="${member%.*}"
		printf '%s\t%s\n' "$stem" "$stem" >> "$assignment_tsv"
	done < "$_reps_members_file"

	local dist_tsv="$checkM_dir"/rep_dist.tsv
	: > "$dist_tsv"
	local genome_path base
	for genome_path in "$checkM_input"/*."$suffix"; do
		base=$(basename "$genome_path")
		grep -qxF "$base" "$_reps_members_file" && continue
		stem="${base%.*}"
		# genome_path is raw (unsketched), so mash sketches it on the fly -- pass
		#   -k/-s matching reps_combined.msh's own sketch params or mash silently
		#   skips the whole comparison (kmer-size-mismatch warning, no output).
		#   Per `mash dist <reference> <query>` column order, genome_path is the
		#   "reference" ($1, fixed/repeated every line) and reps_combined.msh's
		#   members are the "query" ($2, varies per line) -- the rep name we want
		#   is $2, not $1.
		mash dist -k 17 -s 5000 "$genome_path" "$reps_root"/reps_combined.msh 2>/dev/null | \
			awk -v q="$stem" -F'\t' '{ ref=$2; sub(/.*\//,"",ref); sub(/\.[^.]*$/,"",ref); print q"\t"ref"\t"$3 }' \
			>> "$dist_tsv"
	done

	local nonrep_assignment="$checkM_dir"/rep_assignment_nonreps.tsv
	python3 "$checkm1_marker_sets_tool" assign-reps --dist-tsv "$dist_tsv" \
		--out "$nonrep_assignment" \
		|| { echo "ERROR: nearest-representative assignment failed" >&2; exit 1; }
	cat "$nonrep_assignment" >> "$assignment_tsv"

	local combined_lineage_ms="$checkM_dir"/lineage.ms
	python3 "$checkm1_marker_sets_tool" build-lineage-ms \
		--rep-lineage-ms "$_reps_lineage_ms" --assignment "$assignment_tsv" \
		--out "$combined_lineage_ms" \
		|| { echo "ERROR: building the combined lineage.ms failed" >&2; exit 1; }

	local analyze_out="$checkM_dir"/analyze_out
	if [ -s "$analyze_out"/quality_report.tsv ]
	then
		echo "  CheckM1 analyze+qa already has a valid report -- resuming past it."
	else
		rm -rf "$analyze_out"
		echo "  Running CheckM1 analyze+qa over all genomes with borrowed marker sets..."
		checkm analyze ${checkM_args_noplace} "$combined_lineage_ms" "$checkM_input" "$analyze_out"
		local analyze_rc=$?
		if [ $analyze_rc -ne 0 ]
		then
			echo "ERROR: CheckM1 analyze exited with code $analyze_rc." >&2
			echo "       Aborting so unfiltered assemblies are NOT passed to OrthoPhyl." >&2
			exit 1
		fi
		# analyze doesn't write quality_report.tsv itself -- qa does, and must be
		#   told explicitly to reproduce the file/format lineage_wf/taxonomy_wf
		#   write automatically (confirmed against checkm's own
		#   test_workflow_outputs.py: `qa -o 2 --tab_table -f <out>/quality_report.tsv`).
		checkm qa -o 2 --tab_table -f "$analyze_out"/quality_report.tsv \
			-t "$checkm_threads" --tmpdir "$TMPDIR" \
			"$combined_lineage_ms" "$analyze_out"
		_checkm1_check_batch_result $? "$analyze_out" "analyze+qa"
	fi

	local rescue_in="$checkM_dir"/rescue_in
	rm -rf "$rescue_in"
	mkdir -p "$rescue_in"
	local n_rescued=0
	local flagged
	while IFS= read -r flagged; do
		[ -z "$flagged" ] && continue
		grep -qxF "${flagged}.${suffix}" "$_reps_members_file" && continue
		ln -sfr "$checkM_input"/"${flagged}.${suffix}" "$rescue_in"/
		n_rescued=$((n_rescued+1))
	done < <(awk -F'\t' -v min="$MIN_completeness" '
		FNR==1 { for (i=1;i<=NF;i++) col[$i]=i; next }
		{ if ($(col["Completeness"])+0 < min+0) print $(col["Bin Id"]) }
	' "$analyze_out"/quality_report.tsv)

	echo "  Rescue pass: $n_rescued non-representative genome(s) scored below" \
		"MIN_completeness=$MIN_completeness under their borrowed marker set" \
		"and will be re-run through real lineage_wf."
	# _checkm1_batched_lineage_wf writes batch_N_out dirs directly under
	#   $checkM_dir (alongside analyze_out) -- "batch" sorts after "analyze"
	#   lexicographically, so the final aggregation glob (which globs in
	#   sorted order and keeps the LAST row per Bin Id) picks up the rescued
	#   genome's real-placement row over its earlier borrowed-set row.
	if [ "$n_rescued" -gt 0 ]
	then
		_checkm1_batched_lineage_wf "$rescue_in" "$checkM_dir" "$checkM_args" \
			"$checkm1_batch_size" "$suffix"
	fi
}

# --checkm-marker-set auto's core decision, also used by taxon mode's
#   fallback when no --checkm-taxon candidate qualifies. Checked here (not
#   just at flag-parse time) because the taxon-mode fallback path can reach
#   this at runtime without having gone through auto's parse-time mash check.
_checkm1_auto_body () {
	if ! command -v mash >/dev/null 2>&1
	then
		echo "  auto: 'mash' not on PATH -- running full lineage_wf placement for every genome."
		_checkm1_batched_lineage_wf "$checkM_input" "$checkM_dir" "$checkM_args" "$checkm1_batch_size" "$suffix"
		return
	fi
	local n_input
	n_input=$(ls "$checkM_input"/*."$suffix" 2>/dev/null | wc -l)
	if [ "$n_input" -le $((2 * checkm_reps)) ]
	then
		echo "  auto: only $n_input genome(s) for $checkm_reps representative(s)" \
			"(N <= 2K) -- not enough to bother sampling; running full lineage_wf."
		_checkm1_batched_lineage_wf "$checkM_input" "$checkM_dir" "$checkM_args" "$checkm1_batch_size" "$suffix"
		return
	fi
	_checkm1_decide_reps_agreement
	if [ "$_reps_agree" = true ]
	then
		echo "  auto: representatives agree ($_reps_uid_summary) -- using borrowed marker sets."
		_checkm1_assign_and_finish
	else
		echo "  auto: representatives DISAGREE ($_reps_uid_summary) -- this looks like a" \
			"deep/heterogeneous clade; falling back to full lineage_wf placement for" \
			"every genome."
		_checkm1_batched_lineage_wf "$checkM_input" "$checkM_dir" "$checkM_args" "$checkm1_batch_size" "$suffix"
	fi
}

# --checkm-marker-set taxon: use CheckM's own named marker set
#   (`taxonomy_wf <rank> <name>`) instead of a tree-placement set -- the
#   whole input gets ONE named set, so this is explicitly coarser than
#   reps/auto (see the plan doc / CLAUDE.md). taxonomy_wf has no placement
#   step, so it takes $checkM_args_noplace (no --gplace_max_memory). Falls
#   back to auto if no --checkm-taxon candidate meets
#   $checkm_taxon_min_genomes in CheckM's own `checkm taxon_list`.
_checkm1_taxon_workflow () {
	echo "  Looking up CheckM1 named taxon sets (checkm taxon_list)..."
	local taxon_list_file="$checkM_dir"/taxon_list.txt
	checkm taxon_list > "$taxon_list_file" 2>&1
	local pick
	pick=$(python3 "$checkm1_marker_sets_tool" pick-taxon \
		--taxon-list-file "$taxon_list_file" --candidates "$checkm_taxon_arg" \
		--min-genomes "$checkm_taxon_min_genomes")
	local pick_rc=$?
	if [ $pick_rc -ne 0 ]
	then
		echo "  No --checkm-taxon candidate ($checkm_taxon_arg) met the" \
			"--checkm-taxon-min-genomes floor ($checkm_taxon_min_genomes) in CheckM1's" \
			"own taxon_list. Falling back to auto."
		checkm_marker_set="auto"
		_checkm1_auto_body
		return
	fi
	local rank name n_genomes
	rank=$(echo "$pick" | cut -f1)
	name=$(echo "$pick" | cut -f2)
	n_genomes=$(echo "$pick" | cut -f3)
	echo "  Using named taxon set: $rank $name ($n_genomes genomes in CheckM's 2015 reference)."
	case "$rank" in
		class|phylum|domain|life)
			echo "  WARNING: '$rank $name' is a broad taxon -- a single marker set may" \
				"not fit every subclade within it (e.g. Rickettsiales within" \
				"Alphaproteobacteria). --checkm-marker-set reps or auto handles" \
				"deep/heterogeneous clades better." ;;
	esac

	local taxon_out="$checkM_dir"/taxon_out
	if [ -s "$taxon_out"/quality_report.tsv ]
	then
		echo "  CheckM1 taxonomy_wf already has a valid report -- resuming past it."
	else
		rm -rf "$taxon_out"
		echo "  Running CheckM1 taxonomy_wf $rank \"$name\"..."
		checkm taxonomy_wf ${checkM_args_noplace} "$rank" "$name" "$checkM_input" "$taxon_out"
		_checkm1_check_batch_result $? "$taxon_out" "taxonomy_wf $rank $name"
	fi
}

get_stats_with_checkM1 () {
	echo "############################################################"
        echo "###### Run CheckM1 (gPlace) to get completeness,     ######"
        echo "####### contamination and general assembly metrics  #######"
        echo "############################################################"
	# CheckM1 1.4.0 + gPlace (replaces the old pplacer placement step) removes
	#   DIAMOND's unbounded per-block memory spikes entirely, but its own
	#   --gplace_max_memory is only a soft hint (see calc_gplace_max_memory
	#   above) -- so, like the pre-CheckM2 script, still batch any real
	#   placement call to bound how many genomes gPlace ever has to place at
	#   once. 250 is the only batch size actually verified (prototype test:
	#   250 genomes / 4 threads / 3G cap -> 8.68GB peak, survived).
	#   Overridable via $CHECKM1_BATCH_SIZE for testing smaller batches.
	checkm1_batch_size=${CHECKM1_BATCH_SIZE:-250}
	checkM_input=$1
	checkM_dir=$2
	checkM_type=$3
	suffix=$4

	checkm_threads=$(calc_checkm1_threads)
	gplace_cap=$(calc_gplace_max_memory)
	echo "  Using $checkm_threads thread(s), --gplace_max_memory $gplace_cap for CheckM1" \
		"(pipeline threads: $threads); marker-set mode: $checkm_marker_set"

	# checkM_args: real placement (lineage_wf -- full, reps, or rescue).
	# checkM_args_noplace: no --gplace_max_memory -- taxonomy_wf (no placement
	#   step at all) and analyze (only identifies marker genes against an
	#   already-built marker file) both reject the flag outright.
	if [[ $checkM_type == "protien" ]]
	then
		checkM_args="-t $checkm_threads -g -x $suffix --tmpdir $TMPDIR --gplace_max_memory $gplace_cap"
		checkM_args_noplace="-t $checkm_threads -g -x $suffix --tmpdir $TMPDIR"
	elif [[ $checkM_type == "genome" ]]
	then
		checkM_args="-t $checkm_threads -x $suffix --tmpdir $TMPDIR --gplace_max_memory $gplace_cap"
		checkM_args_noplace="-t $checkm_threads -x $suffix --tmpdir $TMPDIR"
	else
		echo "Unknown checkM input type" && exit
	fi

	# A prior attempt that died mid-way (e.g. the data-root setup failure this
	#   function's caller guards against, or an OOM kill on one batch) leaves
	#   $checkM_dir behind with some work already successfully completed.
	#   Resume rather than wipe -- every helper above re-does its own
	#   idempotent setup (mkdir -p / ln -sf) and skips any step that already
	#   has a valid quality_report.tsv, as long as $checkM_input hasn't
	#   changed between attempts (the caller's contract is that it doesn't).
	mkdir -p "$checkM_dir"
	cd "$checkM_dir" || exit

	case "$checkm_marker_set" in
		lineage)
			_checkm1_batched_lineage_wf "$checkM_input" "$checkM_dir" "$checkM_args" "$checkm1_batch_size" "$suffix"
			;;
		taxon)
			_checkm1_taxon_workflow
			;;
		reps)
			_checkm1_decide_reps_agreement
			echo "  --checkm-marker-set reps: proceeding with borrowed marker sets" \
				"regardless of representative agreement ($_reps_uid_summary)."
			_checkm1_assign_and_finish
			;;
		auto)
			_checkm1_auto_body
			;;
		*)
			echo "ERROR: unreachable --checkm-marker-set '$checkm_marker_set'" >&2
			exit 1
			;;
	esac

	_checkm1_aggregate_and_check "$checkM_input" "$checkM_dir" "$suffix"
}

# Aggregate every workflow's quality_report.tsv (lineage_wf's batch_N_out,
#   reps/auto's analyze_out + any rescue batch_N_out, or taxon_wf's
#   taxon_out) into the legacy 18-column stats layout that filter_asm_by_stats
#   consumes (it reads: acc[1], dup[11], completeness[12], contamination[13],
#   GC[14], Genome-size[16], scaff_N50[18]). Unlike CheckM2, CheckM1's
#   quality_report.tsv has real marker-copy-number columns ("0".."5+"), so
#   duplication_ratio is computed, not a placeholder -- same formula the
#   pre-CheckM2 script used against bin_stats_ext.tsv:
#   (5+copy*5 + 4copy*4 + 3copy*3 + 2copy*2) / markers.
#   Columns are matched by HEADER NAME, read fresh from EACH file (not just
#   the first) -- CheckM 1.4.0 changed bin_stats_ext.tsv to a gzipped
#   per-line Python-dict-literal format, so quality_report.tsv (stable,
#   documented) is the only safe source, and different workflows
#   (lineage_wf/analyze+qa/taxonomy_wf) are not guaranteed to emit identical
#   column order even though they share the same column names.
#   A genome can appear in more than one report under reps/auto (its
#   borrowed-set row in analyze_out, then its real-placement row in a rescue
#   batch_N_out) -- the glob expands in sorted order and "analyze" sorts
#   before "batch", so keeping the LAST row seen per Bin Id makes the rescue
#   row win, exactly the override this is meant to produce.
_checkm1_aggregate_and_check () {
	local checkM_input="$1" checkM_dir="$2" suffix="$3"

	echo "acc lineage #markerGenes #genomes_based_on missing 1copy 2copy 3copy 4copy 5+copy duplication_ratio completeness contamination GC GC_std Genome-size #scaffs scaff_N50" \
		> $wd/assemblies_all.stats.txt
	awk -F'\t' '
		FNR==1 {
			delete col
			for (i=1; i<=NF; i++) col[$i]=i
			next
		}
		{
			name=$(col["Bin Id"])
			lineage=$(col["Marker lineage"]); gsub(/ /,"_",lineage)
			markers=$(col["# markers"]); genomes_based_on=$(col["# genomes"])
			missing=$(col["0"]); one=$(col["1"]); two=$(col["2"])
			three=$(col["3"]); four=$(col["4"]); five=$(col["5+"])
			comp=$(col["Completeness"]); cont=$(col["Contamination"])
			gc=$(col["GC"]); gc_std=$(col["GC std (scaffolds > 1kbp)"])
			size=$(col["Genome size (bp)"]); nscaf=$(col["# scaffolds"])
			n50=$(col["N50 (contigs)"])
			dup = (markers > 0) ? (five*5+four*4+three*3+two*2)/markers : "NA"
			# acc lineage mark genomes missing 1c 2c 3c 4c 5c dup comp contam GC GCstd size scaffs N50
			rows[name] = name" "lineage" "markers" "genomes_based_on" "missing" "one" "two" "three" "four" "five" "dup" "comp" "cont" "gc" "gc_std" "size" "nscaf" "n50
		}
		END {
			for (n in rows) print rows[n]
		}
	' "$checkM_dir"/*_out/quality_report.tsv \
		>> $wd/assemblies_all.stats.txt

	# Sanity check: every input assembly must have a stats row. A mismatch means
	# CheckM1 silently dropped genomes (partial crash) -- abort rather than let the
	# stats filter under-report and pass unfiltered assemblies downstream.
	n_input=$(ls $checkM_input/*.$suffix 2>/dev/null | wc -l)
	n_stats=$(tail -n +2 $wd/assemblies_all.stats.txt | wc -l)
	echo "  CheckM1 stats: $n_stats rows for $n_input input assemblies"
	if [ "$n_stats" -eq 0 ]
	then
		echo "ERROR: CheckM1 produced no per-assembly stats ($wd/assemblies_all.stats.txt" >&2
		echo "       contains only a header). Aborting so unfiltered assemblies are NOT" >&2
		echo "       passed to OrthoPhyl." >&2
		exit 1
	fi
	if [ "$n_stats" -ne "$n_input" ]
	then
		echo "ERROR: CheckM1 stats row count ($n_stats) does not match the number of" >&2
		echo "       input assemblies ($n_input). CheckM1 likely crashed on some genomes." >&2
		echo "       Aborting so partially-filtered assemblies are NOT passed to OrthoPhyl." >&2
		exit 1
	fi
}

get_asm_stats () {
	echo "###############################################"
        echo "###### get stats (BBmap) for assemblies  ######"
	echo "###############################################"
	local input_dir=$1
	cd $wd

	echo "Running statswrapper.sh on assemblies..."
	# Feed the file list via xargs, NOT `statswrapper.sh ${input_dir}*.fna`:
	#   the bare glob puts every path on one command line and blows ARG_MAX on
	#   large sets (same failure class as aggregate_assemblies). statswrapper
	#   prints a header per invocation, so keep it to ONE call by passing the
	#   list on stdin-built argv and stripping duplicate headers afterwards.
	find "${input_dir%/}" -maxdepth 1 -name '*.fna' -print0 \
		| xargs -0 -r statswrapper.sh \
		> assemblies_all.stats.bbmap.txt \
		|| { echo "ERROR: statswrapper.sh failed" >&2 ; exit 1 ; }

	# Convert bbmap output to format expected by filter function
	# bbmap columns: #file n_scaffolds scaf_bp ... n50 ... gc_avg
	# Expected format matches checkM: acc lineage ... duplication_ratio completeness contamination GC GC_std Genome-size #scaffs scaff_N50
	# For bbmap: set dup=0, completeness=100, contamination=0 as placeholders
	echo "Converting bbmap stats to expected format..."
	echo "acc lineage #markerGenes #genomes_based_on missing 1copy 2copy 3copy 4copy 5+copy duplication_ratio completeness contamination GC GC_std Genome-size #scaffs scaff_N50" \
		> $wd/assemblies_all.stats.txt
	
	# Parse bbmap output and reformat.
	# bbmap columns: n_scaffolds(1) scaf_bp(3) scaf_N50(6) scaf_L50(7)
	#                gc_avg(18) filename(20)
	# Target CheckM format: acc(1) ... GC(14) GC_std(15) Genome-size(16)
	#                       #scaffs(17) scaff_N50(18)
	#
	# NOTE the N50 column choice. bbmap's "scaf_N50" (col 6) is the scaffold
	#   COUNT at which 50% of the assembly is reached (values ~1-105); the
	#   corresponding LENGTH is "scaf_L50" (col 7, ~10^5-10^6). CheckM2 puts
	#   Contig_N50 -- a LENGTH -- in target column 18, and filter_asm_by_stats
	#   compares that column against MIN_N50. Using col 6 here put a count where
	#   a length belongs, which made the N50 filter a silent no-op: MIN_N50
	#   defaults to mean-3*sd of the same column, and on 60 real Pseudomonas
	#   genomes that evaluates to -29.7, so no assembly could ever fail it.
	#   Use scaf_L50 (col 7) so bbmap and CheckM2 mean the same thing.
	#
	# Drop statswrapper's header line(s). The header does NOT start with '#' --
	#   it begins with the literal "n_scaffolds" -- and it has the same 20 fields
	#   as a data row, so it must be matched by name. There is one header per
	#   statswrapper invocation, and xargs may split a very large file list
	#   across several, so filter every occurrence rather than just the first.
	grep -v '^#' assemblies_all.stats.bbmap.txt | \
		awk '$1 != "n_scaffolds" && NF>=20 {print $20,$1,$3,$7,$18}' | \
		sed 's|.*/||; s/.fna//g' | \
		awk '{print $1,"bbmap","NA","NA","NA","NA","NA","NA","NA","NA","0.00","100","0",$5,"NA",$3,$2,$4}' \
		>> $wd/assemblies_all.stats.txt

	# Sanity check: every input assembly must have a stats row, mirroring the
	#   CheckM2 path. A mismatch means statswrapper silently skipped genomes.
	n_input=$(find "${input_dir%/}" -maxdepth 1 -name '*.fna' | wc -l)
	n_stats=$(( $(wc -l < $wd/assemblies_all.stats.txt) - 1 ))
	echo "Stats collection complete using bbmap: $n_stats rows for $n_input assemblies"
	if [ "$n_stats" -ne "$n_input" ]; then
		echo "WARNING: bbmap produced $n_stats stats rows for $n_input assemblies" >&2
	fi
	if [ "$n_stats" -eq 0 ]; then
		echo "ERROR: bbmap produced no stats rows" >&2
		exit 1
	fi
	echo "Note: Completeness, contamination, and duplication set to placeholders (100, 0, 0)"
	echo "      Filtering will only use: genome size, N50, and GC content"
}

filter_asm_by_stats () {
	echo "###############################################"
        echo "#### filter out assemblies with low N50s, ####"
        echo "#### low total length and extra length  ######"
	echo "##############################################"
	cd $wd
	MIN_LEN=$1
	MAX_LEN=$2
	MIN_N50=$3
	MIN_GC=$4
        MAX_GC=$5
	MAX_dup=$6
	MIN_completeness=$7
	MAX_contam=$8
	if [ $MAX_contam == '' ]
        then
            	echo "!!!!! Not enough args given...needs 8 !!!!!!!!"
                echo "please look at function filter_asm_by_stats for details"
                echo "Set variables....
                MIN_LEN=$1
                MAX_LEN=$2
                MIN_N50=$3
                MIN_GC=$4
                MAX_GC=$5
                MAX_dup=$6
                MIN_completeness=$7
                MAX_contam=$8
                "
                exit
        fi
	echo "USER FILTERING input"
	echo "MIN_LEN=$MIN_LEN"
        echo "MAX_LEN=$MAX_LEN"
        echo "MIN_N50=$MIN_N50"
        echo "MIN_GC=$MIN_GC"
        echo "MAX_GC=$MAX_GC"
	echo "MAX_dup=$MAX_dup"
        echo "MIN_completeness=$MIN_completeness"
        echo "MAX_contam=$MAX_contam"

	#create a file with averages and stdDevs for columns
	#   in checkM_stats_aggregated
	#   scaf_bp  scaf_N50 gc_avg dup complete contam
	cat assemblies_all.stats.txt | \
	awk '{print $16,$18,$14,$11,$12,$13}' |\
	awk '{for(i=1;i<=NF;i++) {sum[i] += $i; sumsq[i] += ($i)^2}}
        	END {for (i=1;i<=NF;i++) {
         	printf "%f %f ", sum[i]/NR, sqrt((sumsq[i]-sum[i]^2/NR)/NR)}
         }' > assemblies_all.stats.ave_stddev

	# set filtering defaults if not set at start of script
	#   This is too complicated for bash....should have writen in python.
	while read scaf_bp scaf_bp_stddev scaf_N50 scaf_N50_stddev gc_avg gc_avg_stddev dup_ave dup_stddev complete_ave complete_stddev contam_ave contam_ave_stddev
	do
		# if [ "default" in variables ]
		if [ $MIN_LEN == "default" ]
		then
                        MIN_LEN=$(bc -l <<< "$scaf_bp-($scaf_bp_stddev*3)")
		fi
		if [ $MAX_LEN == "default" ]
                then
                        MAX_LEN=$(bc -l <<< "$scaf_bp+($scaf_bp_stddev*3)")
		fi
		if [ $MIN_N50 == "default" ]
		then
			MIN_N50=$(bc -l <<< "$scaf_N50-($scaf_N50_stddev*3)")
		fi
		if [ $MIN_GC == "default" ]
                then
			MIN_GC=$(bc -l <<< "$gc_avg-($gc_avg_stddev*3)")
                fi
                if [ $MAX_GC == "default" ]
                then
			MAX_GC=$(bc -l <<< "$gc_avg+($gc_avg_stddev*3)")
                fi
		if [ $MAX_dup == "default" ]
                then
                    	MAX_dup=$MAX_dup_default
                fi
		if [ $MIN_completeness == "default" ]
                then
                    	MAX_complete=$MAX_complete_default
                fi
		if [ $MAX_contam == "default" ]
                then
                    	MIN_contam=$MIN_contam_default
                fi
	done <<< $(cat assemblies_all.stats.ave_stddev)


	# Filter assemblies
	echo "Filtering assemblies based on:"
        echo "MIN_LEN=$MIN_LEN"
        echo "MAX_LEN=$MAX_LEN"
        echo "MIN_N50=$MIN_N50"
        echo "MIN_GC=$MIN_GC"
        echo "MAX_GC=$MAX_GC"
	echo "MAX_dup=$MAX_dup"
        echo "MIN_completeness=$MIN_completeness"
        echo "MAX_contam=$MAX_contam"
	echo "Paths to assemblies being filtered out are found in assemblies_to_remove.stats"
	echo "Per-metric failure reasons are recorded in qc_removal_reasons.txt"
	# Empty output files.
	#   assemblies_to_remove.stats : plain accession list, consumed by the
	#     assemblies_to_remove.* glob in get_all_asms_to_remove (keep as-is).
	#   qc_removal_reasons.txt     : acc<TAB>human-readable reason(s). MUST NOT
	#     match assemblies_to_remove.* or it would pollute final_assemblies_to_remove.
	:> assemblies_to_remove.stats
	:> qc_removal_reasons.txt
	cat assemblies_all.stats.txt |\
	tail -n +2 |\
	awk '{print $1,$16,$18,$14,$11,$12,$13}' |\
	while read acc scaf_bp ctg_N50 gc_avg dup complete contam
	do
		reasons=""
		(( $(echo "$scaf_bp < $MIN_LEN" |bc -l) )) && reasons="${reasons}length=${scaf_bp} < MIN_LEN=${MIN_LEN}; "
		(( $(echo "$scaf_bp > $MAX_LEN" |bc -l) )) && reasons="${reasons}length=${scaf_bp} > MAX_LEN=${MAX_LEN}; "
		(( $(echo "$ctg_N50 < $MIN_N50" |bc -l) )) && reasons="${reasons}N50=${ctg_N50} < MIN_N50=${MIN_N50}; "
		(( $(echo "$gc_avg < $MIN_GC" |bc -l) ))   && reasons="${reasons}GC=${gc_avg} < MIN_GC=${MIN_GC}; "
		(( $(echo "$gc_avg > $MAX_GC" |bc -l) ))   && reasons="${reasons}GC=${gc_avg} > MAX_GC=${MAX_GC}; "
		(( $(echo "$dup > $MAX_dup" |bc -l) ))     && reasons="${reasons}duplication=${dup} > MAX_dup=${MAX_dup}; "
		(( $(echo "$complete < $MIN_completeness" |bc -l) )) && reasons="${reasons}completeness=${complete} < MIN_completeness=${MIN_completeness}; "
		(( $(echo "$contam > $MAX_contam" |bc -l) ))         && reasons="${reasons}contamination=${contam} > MAX_contam=${MAX_contam}; "
		if [ -n "$reasons" ]
		then
			echo ${acc} >> assemblies_to_remove.stats
			printf '%s\t%s\n' "${acc}" "${reasons%; }" >> qc_removal_reasons.txt
		fi
	done
}

get_all_asms_to_remove () {
	echo ""
	echo "#######################################"
	echo "####### Get final list of ASMs ########"
	echo "#############  to remove  #############"
	echo "#######################################"
	echo ""
	cd $wd || exit
	cat assemblies_to_remove.* | sort | uniq > final_assemblies_to_remove
}

enforce_must_keep () {
	# Cross-check the required-genome sets against the finalized QC removal list.
	#   - query genomes (query_set): abort by default, or warn+rescue if
	#     --keep-failing-query was given.
	#   - must-keep accessions (must_keep_set): always a hard abort.
	# Runs after get_all_asms_to_remove and before filter_for_redundancy so a
	#   rescued query can be pulled out of final_assemblies_to_remove in time.
	cd "$wd" || exit
	local abort=false
	local reasons_file="$wd/qc_removal_reasons.txt"

	# Helper: print the recorded reason for an accession (matched by stem or as a
	#   substring, so a user's "GCF_x" matches a removed "GCF_x.1").
	_reason_for () {
		local key="$1"
		if [ -f "$reasons_file" ]; then
			awk -F'\t' -v k="$key" 'index($1,k){print $2; found=1} END{if(!found) print "(failed a QC threshold; see qc_removal_reasons.txt)"}' "$reasons_file" | head -n 1
		else
			echo "(failed a QC threshold)"
		fi
	}

	# --- query genomes ---
	if [ -n "$query_set" ]; then
		while IFS= read -r q; do
			[ -z "$q" ] && continue
			if grep -qxF "$q" final_assemblies_to_remove; then
				reason=$(_reason_for "$q")
				if [ "$keep_failing_query" = true ]; then
					echo "WARNING: query genome '$q' FAILED QC ($reason) -- kept anyway (--keep-failing-query)." >&2
					# rescue it: drop from the removal list so it survives to genomes_to_keep/
					grep -vxF "$q" final_assemblies_to_remove > final_assemblies_to_remove.tmp \
						&& mv final_assemblies_to_remove.tmp final_assemblies_to_remove
				else
					echo "REQUIRED query genome '$q' FAILED QC: $reason" >&2
					abort=true
				fi
			fi
		done <<< "$query_set"
	fi

	# --- must-keep accessions ---
	if [ -n "$must_keep_set" ]; then
		while IFS= read -r mk; do
			[ -z "$mk" ] && continue
			if grep -qF "$mk" final_assemblies_to_remove; then
				reason=$(_reason_for "$mk")
				echo "REQUIRED must-keep genome '$mk' FAILED QC: $reason" >&2
				abort=true
			fi
		done <<< "$must_keep_set"
	fi

	if [ "$abort" = true ]; then
		echo "" >&2
		echo "########################################################################" >&2
		echo "## ABORTING: one or more REQUIRED genomes failed quality control.      ##" >&2
		echo "## They must pass QC to be present in downstream steps.                ##" >&2
		echo "## See the per-genome reasons above and qc_removal_reasons.txt.        ##" >&2
		echo "## Options: relax QC thresholds, supply a better assembly, or (for a   ##" >&2
		echo "##   query genome) re-run with --keep-failing-query to force it in.    ##" >&2
		echo "########################################################################" >&2
		exit 1
	fi
}

filter_for_redundancy () {
	echo ""
       	echo "##############################"
       	echo "####### Filter ASMs ##########"
       	echo "####### For redundancy #######"
       	echo "##############################"
	echo ""

	cd $wd || exit
	mkdir genomes_to_keep/
	ls assemblies_all.TMP > genome_list
	# this removes multiple versions of assemblies (i.e. GCA_XXXX.1 and GCA_XXXX.2).
	#   Only names that look like NCBI accessions are de-versioned; everything else
	#   (e.g. a user's own filename stem) passes through untouched -- the previous
	#   sed+unanchored-grep approach silently collapsed distinct non-accession
	#   filenames that happened to share a numeric substring, and did so
	#   locale-dependently.
	sed 's/\.fna$//' genome_list > genome_list.stems
	# `comm` below requires both inputs sorted in the *shell's* collation order;
	#   Python's sorted() uses plain codepoint order, which can disagree with it
	#   (e.g. case interleaving under en_US.UTF-8) -- re-sort with `sort` to match.
	python3 "$redundancy_filter" --stems-file genome_list.stems | sort > genome_list.nunRedundant
	# iterate over acc that are in genome_list.nunRedundant but not final_assemblies_to_remove
	for I in $(comm -23 genome_list.nunRedundant final_assemblies_to_remove)
	do
		cp assemblies_all.TMP/$I.fna genomes_to_keep/

	done
}

# run main pipe
main


######################
##### notes ##########
#####################
# change file names
rename_asm_files () {
	while IFS= read -r line 
		do new_name=$(echo -e $line | awk '{print $3_$1}') 
		name=$(echo -e $line | awk '{print $1}') ; echo $new_name 
		echo $name
		cp Glutamicibacter_genomes.8.28.23/assemblies_all.TMP/$name* Paeniglutamicibacter_genomes4manuscript_tree/$new_name.fna
		done < Glutamicibacter_genomes.8.28.23/all_asm_acc_metadata
}
