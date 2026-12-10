#!/usr/bin/env python3
"""
OrthoPhyl Pipeline Wrapper - Automated Assembly Routing and Phylogenetic Placement

REQUIRES: Python 3.7+ (uses subprocess.run with text=True)
RECOMMENDED: Run within OrthoPhyl conda environment

This wrapper orchestrates the complete pipeline:
1. Routes assemblies to appropriate pipeline (ReLeaf vs OrthoPhyl)
2. Executes ReLeaf for assemblies matching existing databases
3. For novel taxa: downloads genomes, adds queries, runs OrthoPhyl, creates databases
4. Aggregates all results

Usage:
    python orthophyl_pipeline_wrapper.py \\
        --input assemblies.tsv \\
        --database-dir databases/ \\
        --output-dir results/ \\
        --threads 32

Author: HGTool/OrthoPhyl Project
Date: 2025
"""

import os
import re
import sys
import json
import gzip
import argparse
import subprocess
import shutil
import importlib.util
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import logging
from datetime import datetime
from collections import defaultdict

# Setup logging (will be reconfigured based on verbosity in main())
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S'
)
logger = logging.getLogger(__name__)


def sanitize_path_component(s: str) -> str:
    """Sanitize a string for safe use as a single filesystem path component.

    Taxon names, clade names, and assembly IDs ultimately come from
    user-controlled data (a batch --input TSV's taxonomy/assembly_id
    columns, --clade-name, etc.) and get path-joined all over this module
    and assembly_router.py -- e.g. self.orthophyl_dir / "downloads" /
    taxon_name. GTDBTaxonomy._parse_taxonomy's regex places NO restriction
    on the rank value it captures, so a taxonomy string like
    "g__../../../../tmp/evil" flows straight through to a real
    Path.mkdir/subprocess/shutil.copy call, escaping the intended output
    tree entirely.

    Uses the same allowlist regex as _default_run_name (already proven
    safe there): strip everything but alphanumerics/dot/underscore/hyphen,
    collapsing runs into a single underscore. This neutralizes '/' and '..'
    (a '..' segment can only traverse via an adjacent '/', which this always
    removes) while leaving ordinary taxon/accession names (which are
    virtually always alphanumeric plus '._-') byte-identical.
    """
    if not s:
        return 'unnamed'
    safe = re.sub(r'[^A-Za-z0-9._-]+', '_', s).strip('_')
    return safe or 'unnamed'


def _parse_id_list(value: Optional[str]) -> List[str]:
    """Parse a comma-separated ID list OR a path to a file of one ID per
    line. Shared by --must-keep (_must_keep_stems) and --geo-highlight;
    returns [] for a falsy value. IDs are returned as-is (callers match
    them against basenames/stems themselves, since extensions don't matter
    for either use)."""
    if not value:
        return []
    p = Path(value)
    if p.exists() and p.is_file():
        with open(p) as f:
            return [ln.strip() for ln in f if ln.strip() and not ln.lstrip().startswith('#')]
    return [s.strip() for s in value.split(',') if s.strip()]


class PipelineWrapper:
    """Main wrapper class for OrthoPhyl/ReLeaf pipeline."""

    # Valid GTDB rank letters, domain -> species.
    _GTDB_RANK_LETTERS = ('d', 'p', 'c', 'o', 'f', 'g', 's')

    # NCBI taxdump rank names -> CheckM's own `checkm taxon_list` rank
    # vocabulary, for _checkm_taxon_candidates. NCBI's root rank is
    # 'superkingdom' (CheckM calls it 'domain'); everything else passes
    # through unchanged. Intermediate/unmapped NCBI ranks (e.g. 'no rank',
    # 'subphylum') are simply skipped by the caller -- they have no CheckM
    # taxon_list counterpart.
    _NCBI_RANK_TO_CHECKM = {
        'superkingdom': 'domain',
        'domain': 'domain',
        'phylum': 'phylum',
        'class': 'class',
        'order': 'order',
        'family': 'family',
        'genus': 'genus',
        'species': 'species',
    }

    # GTDB taxonomy-string rank-letter prefixes -> the same CheckM rank words.
    _GTDB_PREFIX_TO_CHECKM_RANK = {
        'd': 'domain', 'p': 'phylum', 'c': 'class',
        'o': 'order', 'f': 'family', 'g': 'genus', 's': 'species',
    }

    # Mirrors control_file.defaults' IQtree_CDS_speciestree_options. Used only
    # to validate --iqtree-fast against the base string that will actually be
    # in effect (this value, unless --iqtree-options replaces it) -- NOT
    # sourced from the control file itself, so keep this in sync by hand if
    # that default ever changes.
    _DEFAULT_IQTREE_CDS_OPTIONS = "--lmap 2000 --symtest -B 1000 -t PARS --ninit 2"

    # Accepted genome FASTA extensions for --genome-dir, gzip variants included.
    # Longest/most-specific first so a "*.fna.gz" file is never mistaken for "*.gz".
    _GENOME_EXTENSIONS = ('.fna.gz', '.fa.gz', '.fasta.gz', '.fna', '.fa', '.fasta')

    def __init__(
        self,
        input_file: Optional[Path] = None,
        database_dir: Path = None,
        output_dir: Optional[Path] = None,
        threads: int = 8,
        gather_script: Optional[Path] = None,
        orthophyl_runs_tsv: Optional[Path] = None,
        resume: bool = False,
        skip_download: bool = False,
        dry_run: bool = False,
        verbose: int = 0,
        low_ram: bool = False,
        use_bbmap: bool = False,
        checkm_threads: Optional[int] = None,
        qc_tool: Optional[str] = None,
        gplace_max_memory: Optional[str] = None,
        checkm_marker_set: Optional[str] = None,
        checkm_reps: Optional[int] = None,
        checkm_taxon_min_genomes: Optional[int] = None,
        must_keep: Optional[str] = None,
        keep_failing_query: bool = False,
        ani_shortlist: int = 20,
        # NEW: tree-building method/speed controls (OrthoPhyl builds only --
        #   ReLeaf placement is untouched)
        tree_method: str = 'iqtree',
        iqtree_model: Optional[str] = None,
        iqtree_mset: Optional[str] = None,
        iqtree_fast: bool = False,
        iqtree_options: Optional[str] = None,
        # NEW: Taxon mode parameters
        taxon: Optional[str] = None,
        taxon_rank: Optional[str] = None,
        update_existing: bool = False,
        # NEW: subclade partitioning
        max_tree_genomes: int = 2000,
        max_total_genomes: int = 25000,
        subsample_size: int = 500,
        # NEW: opt-in megatree (partition -> per-subclade trees -> backbone graft)
        megatree: bool = False,
        backbone_reps: int = 5,
        subclade_size: int = 150,
        conflict_min_support: int = 90,
        megatree_lazy: bool = False,
        megatree_hmm_reuse: bool = False,
        megatree_hmm_reuse_skip_leftover: bool = False,
        placement: str = 'subclade',
        # NEW: local genome-ingest mode (build a DB from genomes already on disk,
        #   under a user-supplied clade name that was not assigned by NCBI)
        genome_dir: Optional[Path] = None,
        clade_name: Optional[str] = None,
        clade_rank: str = 'g',
        clade_taxonomy: Optional[str] = None,
        skip_qc: bool = False,
        # NEW: viral annotation (VADR -> VIGOR4 fallback) instead of Prodigal,
        #   for raw eukaryotic viral genome assemblies. Only --genome-dir is
        #   supported for now (see validation below) -- NCBI viral annotation
        #   download is Task 2, not yet implemented.
        annotator: str = 'prodigal',
        vadr_model_libs: Optional[str] = None,
        vigor_db: str = 'auto',
        vigor_db_dir: Optional[Path] = None,
        # NEW: geographic-origin figures (tree + world map with patristic
        #   pair lines between sample countries)
        geo: bool = False,
        geo_tsv: Optional[Path] = None,
        geo_top_k: int = 100,
        geo_format: str = 'png',
        geo_highlight: Optional[str] = None,
        geo_query_top_k: int = 25,
        geo_ror: bool = False,
        geo_scatter_max_pairs: int = 200000,
    ):
        # Validate mutually exclusive mode flags (--input / --taxon / --genome-dir)
        modes_given = sum(bool(x) for x in (input_file, taxon, genome_dir))
        if modes_given > 1:
            if input_file and taxon:
                raise ValueError("Cannot specify both --input and --taxon. Use one or the other.")
            raise ValueError(
                "Cannot specify more than one of --input, --taxon, --genome-dir. "
                "Use exactly one.")

        self.input_file = Path(input_file) if input_file else None
        self.database_dir = Path(database_dir) if database_dir else None

        # Default output_dir to database_dir/.pipeline_runs/<name>_<timestamp> if not provided
        if output_dir:
            self.output_dir = Path(output_dir)
        else:
            run_name = self._default_run_name(taxon or clade_name)
            resumed_dir = (self._find_resume_output_dir(self.database_dir, run_name)
                           if resume and self.database_dir else None)
            if resumed_dir:
                self.output_dir = resumed_dir
                logger.info(f"--resume without --output-dir: resuming newest prior "
                            f"run matching '{run_name}_*': {self.output_dir}")
                pipeline_runs = self.database_dir / '.pipeline_runs'
                pattern = re.compile(rf'^{re.escape(run_name)}_\d{{8}}_\d{{6}}$')
                n_other = sum(1 for p in pipeline_runs.iterdir()
                              if p.is_dir() and pattern.match(p.name)
                              and (p / 'checkpoints').is_dir()
                              and p != resumed_dir)
                if n_other:
                    logger.info(f"  ({n_other} other matching run(s) found; "
                                f"pass --output-dir to resume a different one)")
            else:
                if resume:
                    logger.warning(
                        f"--resume given but no prior run matching "
                        f"'{run_name}_*' found under "
                        f"{self.database_dir / '.pipeline_runs' if self.database_dir else '<database-dir>/.pipeline_runs'}"
                        f" -- starting a fresh run")
                if run_name == 'run':
                    logger.warning(
                        "  batch mode's default run name is always 'run' -- "
                        "if you have multiple batch runs, pass --output-dir "
                        "explicitly to avoid ambiguity")
                timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
                self.output_dir = self.database_dir / '.pipeline_runs' / f'{run_name}_{timestamp}'
                logger.info(f"No --output-dir provided, using: {self.output_dir}")
        
        self.threads = threads
        # Default to the bundled gather_filter_asms.sh when --gather-script is
        # omitted, rather than requiring every invocation to pass it
        # explicitly. _validate_dependencies still checks it's actually
        # usable (exists + executable) and raises/warns accordingly.
        self.gather_script = (Path(gather_script) if gather_script
                               else Path(__file__).parent / "utils" / "gather_filter_asms.sh")
        self.orthophyl_runs_tsv = Path(orthophyl_runs_tsv) if orthophyl_runs_tsv else None
        self.resume = resume
        self.skip_download = skip_download
        self.dry_run = dry_run
        self.verbose = verbose
        self.low_ram = low_ram
        self.use_bbmap = use_bbmap
        self.checkm_threads = checkm_threads
        # qc_tool : None lets gather_filter_asms.sh auto-pick (CheckM1 if
        #   'checkm' is on PATH, else CheckM2 -- keeps a CheckM2-only
        #   container working unchanged). gplace_max_memory is CheckM1-only
        #   (--gplace_max_memory is a soft hint, not an enforced cap -- see
        #   calc_gplace_max_memory in gather_filter_asms.sh); ignored under
        #   CheckM2.
        self.qc_tool = qc_tool
        self.gplace_max_memory = gplace_max_memory
        # checkm_marker_set/checkm_reps/checkm_taxon_min_genomes : CheckM1-only
        #   marker-set selection mode (None lets gather_filter_asms.sh's own
        #   default -- 'auto' -- apply; same None-means-gather-default pattern
        #   as qc_tool). checkm_taxon itself is NOT a constructor param: it's
        #   a per-build value (candidates built from each build's own taxon/
        #   taxonomy), computed on demand by _checkm_taxon_candidates and
        #   threaded through _download_genomes/_qc_subclade/_run_megatree
        #   call sites instead. Rejected together with --qc-tool checkm2 /
        #   --use-bbmap in main() -- CheckM2 has no marker-set-selection
        #   concept and bbmap skips CheckM entirely.
        self.checkm_marker_set = checkm_marker_set
        self.checkm_reps = checkm_reps
        self.checkm_taxon_min_genomes = checkm_taxon_min_genomes
        # Genome-retention controls, passed through to gather_filter_asms.sh.
        #   must_keep : comma-sep accession list OR path to a file (one per line);
        #               these must survive QC or the download aborts.
        #   keep_failing_query : let query genomes that fail QC through with a
        #               warning instead of aborting.
        self.must_keep = must_keep
        self.keep_failing_query = keep_failing_query

        # OrthoFinder shortlist ceiling passed to every OrthoPhyl.sh invocation as
        #   -n/--num_OF_annots. OrthoPhyl.sh only builds OG_alignmentsToHMM/hmms_final/
        #   (ANI_ORTHOFINDER_TO_ALL_SEQS) when the input genome count EXCEEDS this --
        #   below it, OrthoFinder just runs directly on everything and no HMMs are
        #   produced. ReLeaf hard-requires those HMMs (script_lib/functions_addem.sh's
        #   HMM_search), so _run_orthophyl always passes -n low enough (relative to
        #   the actual input size) to force that branch, regardless of how small the
        #   input is -- otherwise any database built from <= ani_shortlist genomes
        #   (a common case: default --subclade-size is 150, and plenty of ordinary
        #   single-tree builds are small too) can never be ReLeaf'd onto.
        self.ani_shortlist = ani_shortlist

        # Tree-building method/speed controls, passed to every OrthoPhyl.sh
        #   build (-p and, when any --iqtree-* flag is set, a small -c control
        #   file overriding IQtree_CDS_speciestree_options -- see
        #   _tree_control_file). ReLeaf placement (_run_releaf) is untouched.
        if tree_method not in ('iqtree', 'fasttree', 'both'):
            raise ValueError(
                f"--tree-method must be one of iqtree/fasttree/both, got: {tree_method!r}")
        iqtree_flags_set = any([iqtree_model, iqtree_mset, iqtree_fast, iqtree_options])
        if tree_method == 'fasttree' and iqtree_flags_set:
            raise ValueError(
                "--iqtree-model/--iqtree-mset/--iqtree-fast/--iqtree-options "
                "require --tree-method iqtree or both (not fasttree).")
        if iqtree_model and iqtree_mset:
            raise ValueError(
                "--iqtree-model and --iqtree-mset are mutually exclusive -- "
                "a fixed model skips ModelFinder, so there is nothing for "
                "--mset to constrain.")
        if iqtree_fast:
            # IQ-TREE hard-errors with "Ultrafast bootstrap does not work with
            # -fast, -te or -n option" (verified on 2.2.0.3). The base string
            # that --iqtree-fast appends --fast to -- either the default
            # IQtree_CDS_speciestree_options (control_file.defaults, which
            # always includes -B 1000) or a user's own --iqtree-options --
            # must not contain UFBoot (-B/-bb), or every such run would crash.
            effective_base = (iqtree_options if iqtree_options is not None
                               else self._DEFAULT_IQTREE_CDS_OPTIONS)
            if set(effective_base.split()) & {'-B', '-bb'}:
                raise ValueError(
                    "--iqtree-fast is incompatible with UltraFast Bootstrap "
                    "(-B/-bb) -- IQ-TREE refuses to run --fast together with "
                    "-B/-bb. The default IQtree_CDS_speciestree_options "
                    "includes \"-B 1000\", so --iqtree-fast alone always "
                    "crashes. Pass --iqtree-options without -B/-bb, e.g. "
                    "--iqtree-options \"--symtest --lmap 2000 -t PARS "
                    "--ninit 2\", to use --iqtree-fast.")
        self.tree_method = tree_method
        self.iqtree_model = iqtree_model
        self.iqtree_mset = iqtree_mset
        self.iqtree_fast = iqtree_fast
        self.iqtree_options = iqtree_options
        if tree_method in ('fasttree', 'both'):
            logger.warning(
                "  --tree-method includes fasttree: ReLeaf cannot yet extend "
                "FastTree species trees (functions_addem.sh's ADD_2_fasttree "
                "is unfinished) -- resulting databases are ReLeaf-incompatible "
                "unless 'both' also produced an IQ-TREE tree.")
            if megatree:
                logger.warning(
                    "  --tree-method fasttree with --megatree: FastTree branch "
                    "support is on a 0-1 scale, so --conflict-min-support "
                    "(default 90) will never flag a conflict against a "
                    "FastTree subclade/backbone tree.")

        # NEW: Taxon mode
        self.taxon = taxon
        self.taxon_rank = taxon_rank
        self.update_existing = update_existing
        self.taxon_mode = taxon is not None

        # NEW: Local genome-ingest mode. Builds a tree + database from genomes
        #   already on disk under a user-supplied clade name/taxonomy that was
        #   NOT assigned by NCBI (unless --clade-name happens to resolve against
        #   the local taxdump -- see _resolve_local_taxonomy).
        self.local_mode = genome_dir is not None
        if self.local_mode:
            self.genome_dir = Path(genome_dir)
            if not self.genome_dir.exists():
                raise ValueError(f"--genome-dir does not exist: {self.genome_dir}")
            if not clade_name or not clade_name.strip():
                raise ValueError("--clade-name is required with --genome-dir.")
            if clade_rank not in self._GTDB_RANK_LETTERS:
                raise ValueError(
                    f"--clade-rank must be one of {self._GTDB_RANK_LETTERS}, "
                    f"got: {clade_rank!r}")
        else:
            self.genome_dir = None
        self.clade_name = clade_name
        self.clade_rank = clade_rank
        self.clade_taxonomy = clade_taxonomy
        self.skip_qc = skip_qc

        # NEW: viral annotation (VADR -> VIGOR4 fallback), passed through to
        #   every OrthoPhyl.sh build (_run_orthophyl) as --annotator/
        #   --vadr-models/--vigor-db/--vigor-db-dir. ReLeaf placement
        #   (_run_releaf) does NOT use this CLI value -- it reads the TARGET
        #   DATABASE's own `annotator` field (via the routing-decision JSON
        #   chain: OP_database_tool.py writes it, assembly_router.py reads it
        #   back), so a query routed to a viral DB is always re-annotated
        #   viral-style regardless of this run's own --annotator default.
        #   Only --genome-dir is supported here: --taxon/--input novel-taxon
        #   builds detect viral taxa on their own (gatherer.is_viral, via the
        #   NCBI taxid chain) and download NCBI's existing CDS+protein
        #   annotations directly (_download_viral_genomes) -- there is no
        #   raw assembly to run VADR/VIGOR4 over on that path, so
        #   --annotator viral (which forces VADR/VIGOR4 over genomes already
        #   on disk) would be a mismatched combination, not a missing
        #   feature.
        if annotator not in ('prodigal', 'viral'):
            raise ValueError(f"--annotator must be one of prodigal/viral, got: {annotator!r}")
        if annotator == 'viral':
            if taxon is not None or input_file is not None:
                raise ValueError(
                    "--annotator viral is only supported with --genome-dir "
                    "-- --taxon/--input novel-taxon builds detect viral "
                    "taxa automatically and download NCBI's existing "
                    "annotations directly (no VADR/VIGOR4 needed there). "
                    "Use --genome-dir with raw genomes already on disk "
                    "instead.")
            if megatree:
                raise ValueError(
                    "--annotator viral is not yet supported with --megatree.")
            if not vadr_model_libs:
                raise ValueError("--vadr-models is required with --annotator viral.")
            if not vigor_db_dir:
                raise ValueError("--vigor-db-dir is required with --annotator viral.")
        self.annotator = annotator
        self.vadr_model_libs = vadr_model_libs
        self.vigor_db = vigor_db
        self.vigor_db_dir = Path(vigor_db_dir) if vigor_db_dir else None

        # CheckM2 QC is bacteria-only and does not apply to viral genomes --
        #   skip it automatically instead of requiring the user to also
        #   remember --skip-qc (mirrors --megatree-lazy's auto-registration
        #   fix: don't make the caller discover a silent gap by hand).
        if self.local_mode and annotator == 'viral' and not self.skip_qc:
            logger.warning(
                "  --annotator viral: CheckM2 QC is bacteria-only -- "
                "skipping QC automatically (qc_applied will be recorded "
                "as False).")
            self.skip_qc = True

        # NEW: large-taxon handling. When a taxon's RAW downloaded genome set
        #   exceeds max_tree_genomes, the DEFAULT behavior is to build ONE tree from
        #   a diverse MASH subsample of subsample_size genomes (greedy max-min, no
        #   O(n^2) matrix -- see python_scripts/subsample_genomes.py). The per-
        #   subclade partition/megatree path (subclade_partition.py) is opt-in and
        #   still guarded by max_total_genomes below.
        self.max_tree_genomes = max_tree_genomes
        self.subsample_size = subsample_size

        # Guardrail for the PARTITION/megatree path only: subclade_partition.py runs
        #   an all-vs-all `mash triangle` and builds a condensed (upper-triangle-only,
        #   never dense) NxN distance array, which is O(n^2) in BOTH time and memory
        #   -- measured ~8 hours wall-clock and ~22 GB RAM for the array alone at
        #   n=75k (12 threads, -k17 -s5000). Above this ceiling we refuse to
        #   partition rather than run for hours or OOM-kill the node. The default
        #   subsample path does NOT hit this (it never builds the matrix); this only
        #   bounds the opt-in partition/megatree route. See the query-neighborhood-
        #   mode ToDo for a sketch of avoiding
        #   this matrix entirely at very large taxon sizes.
        self.max_total_genomes = max_total_genomes

        # Opt-in MEGATREE path: instead of subsampling an oversized taxon down to
        #   one tree, partition the raw set into size-bounded subclades
        #   (subclade_size each), build a full tree per subclade, build a small
        #   BACKBONE tree from backbone_reps diverse reps per subclade, and GRAFT
        #   each subclade tree onto its reps in the backbone -> one merged tree with
        #   every genome. High-support bipartition disagreements between a subclade
        #   tree and the backbone are FLAGGED (>= conflict_min_support), not
        #   resolved. This path builds the dense matrix and so IS subject to
        #   max_total_genomes above.
        self.megatree = megatree
        self.backbone_reps = backbone_reps
        self.subclade_size = subclade_size
        self.conflict_min_support = conflict_min_support

        # Lazy megatree build-on-demand: subclades with NO query at partition time
        #   are only REGISTERED (built=false, sketch + members + source dir
        #   recorded), not built. A later batch/taxon run whose query MASH-matches
        #   an unbuilt subclade triggers _phase_subclade_build to build it then.
        #   Default off -- plain --megatree still builds every subclade eagerly.
        self.megatree_lazy = megatree_lazy

        # Opt-in HMM reuse: give every subclade the BACKBONE's orthogroup HMMs
        #   (via OrthoPhyl.sh's --hmm-assign-dir) instead of each subclade
        #   running its own independent OrthoFinder orthogroup inference --
        #   alignment/trim/tree model remain per-subclade. Requires building
        #   the backbone BEFORE any subclade (reordered in _run_megatree),
        #   since the backbone's hmms_final/ must exist first; this blocks
        #   subclade builds on one upfront backbone run instead of each being
        #   independently parallelizable, so it defaults off rather than
        #   silently changing --megatree's existing runtime shape.
        self.megatree_hmm_reuse = megatree_hmm_reuse

        # OrthoPhyl.sh's --hmm-assign-dir now defaults to routing HMM-
        #   unmatched genes through a real OrthoFinder run of their own
        #   (--hmm-assign-leftover-orthofinder's new default), so every
        #   --megatree-hmm-reuse subclade build gets this for free with no
        #   wrapper change. This flag mirrors --skip-qc's pattern to let a
        #   wrapper user opt back out, passing OrthoPhyl.sh
        #   --skip-hmm-assign-leftover for every subclade build.
        self.megatree_hmm_reuse_skip_leftover = megatree_hmm_reuse_skip_leftover

        # Which tree a query is placed into when a megatree parent taxon has
        #   multiple tied-specificity matches (its subclades + its backbone):
        #   'subclade' (default) picks the MASH-nearest dense subclade tree for
        #   the best local resolution; 'backbone' places the query into the
        #   sparse overview tree instead. Threaded straight to
        #   assembly_router.py's --placement flag.
        self.placement = placement

        # Geographic-origin figures: auto-generate a country-annotated tree +
        #   world map (with top-K-closest patristic-distance pair lines
        #   between sample countries) via python_scripts/annotate_tree_by_
        #   country.py, hooked in after every tree-publish site. --geo-tsv/
        #   --geo-top-k imply --geo (see main()'s post-parse fixups).
        #   Figure generation itself is NON-FATAL (logged + warned on
        #   failure); a missing matplotlib IS fatal at startup (see
        #   _validate_dependencies) so --geo failures surface before hours of
        #   compute, not after.
        self.geo = geo
        self.geo_tsv = Path(geo_tsv) if geo_tsv else None
        if self.geo_tsv and not self.geo_tsv.exists():
            raise ValueError(f"--geo-tsv does not exist: {self.geo_tsv}")
        self.geo_top_k = geo_top_k
        if geo_format not in ('png', 'svg', 'pdf'):
            raise ValueError(f"--geo-format must be one of png/svg/pdf, got: {geo_format!r}")
        self.geo_format = geo_format
        # --geo-highlight: comma list or file of genome IDs to highlight on the
        #   tree/map in modes with no routed query (--taxon, --genome-dir). Batch
        #   mode (--input) highlights its routed queries by DEFAULT (no flag
        #   needed) via self._geo_query_ids, populated in run() after routing;
        #   --geo-highlight is unioned on top of that in _generate_geo_figures.
        #   Same comma-list-or-file convention as --must-keep (_parse_id_list).
        self.geo_highlight = geo_highlight
        self.geo_query_top_k = geo_query_top_k
        self._geo_query_ids: set = set()
        # Companion geo-vs-patristic-distance scatter/density figure, via
        #   python_scripts/geo_patristic_scatter.py (see _generate_geo_figures).
        #   Country-level geo distance only (no per-sample lat/lon), so this
        #   caps the all-pairs set the same way --geo-top-k bounds the map's
        #   pair-line count, just at genome-pair instead of cross-country-only
        #   granularity.
        self.geo_scatter_max_pairs = geo_scatter_max_pairs
        # --geo-ror: opt-in ROR lookup during metadata gathering (gather_filter_
        #   asms.sh's annotate_geo_provenance step), for the submitter_km /
        #   latlon_vs_submitter columns. Independent of --geo (figure
        #   rendering) -- this affects all_asm_acc_metadata, not figures, so
        #   it does NOT imply --geo and isn't part of the --geo-* fixup block.
        self.geo_ror = geo_ror

        # Script paths (relative to this wrapper)
        self.script_dir = Path(__file__).parent
        self.assembly_router = self.script_dir / "assembly_router" / "assembly_router.py"
        self.database_creator = self.script_dir / "assembly_router" / "OP_database_tool.py"
        self.releaf_versioner = self.script_dir / "assembly_router" / "add_releaf_version.py"
        self.subclade_partitioner = self.script_dir / "python_scripts" / "subclade_partition.py"
        self.subsampler = self.script_dir / "python_scripts" / "subsample_genomes.py"
        self.megatree_grafter = self.script_dir / "python_scripts" / "megatree_graft.py"
        self.geo_figures_script = self.script_dir / "python_scripts" / "annotate_tree_by_country.py"
        self.geo_scatter_script = self.script_dir / "python_scripts" / "geo_patristic_scatter.py"
        self.orthophyl_script = self.script_dir / "OrthoPhyl.sh"
        self.releaf_script = self.script_dir / "ReLeaf.sh"
        # NCBI viral annotation downloader (Task 2) -- a fixed internal script,
        #   not user-configurable like --gather-script, since it's only ever
        #   invoked for a taxon the wrapper itself detected as viral.
        self.viral_gather_script = self.script_dir / "utils" / "gather_viral_annots.py"
        
        # Output subdirectories
        self.routing_dir = self.output_dir / "00_routing"
        self.releaf_dir = self.output_dir / "01_releaf_only"
        self.orthophyl_dir = self.output_dir / "02_orthophyl_novel"
        self.results_dir = self.output_dir / "03_results"
        self.logs_dir = self.output_dir / "logs"
        
        # Checkpoint tracking
        self.checkpoint_dir = self.output_dir / "checkpoints"
        
        # Status tracking with success/failure lists
        self.pipeline_status = {
            'start_time': datetime.now().isoformat(),
            'phases': {},
            'summary': {},
            'successes': [],
            'failures': [],
            'warnings': []
        }

    @staticmethod
    def _default_run_name(taxon: Optional[str]) -> str:
        """Build a filesystem-safe run name from the taxon.

        Numeric taxa (NCBI TaxIDs) become ``TaxID<num>``; named taxa are
        sanitized to alphanumerics/underscores. Batch mode (no taxon) falls
        back to ``run``.
        """
        if not taxon:
            return 'run'
        taxon = taxon.strip()
        if taxon.isdigit():
            return f'TaxID{taxon}'
        # Sanitize the name for use as a directory component
        safe = re.sub(r'[^A-Za-z0-9._-]+', '_', taxon).strip('_')
        return safe or 'run'

    @staticmethod
    def _find_resume_output_dir(database_dir: Path, run_name: str) -> Optional[Path]:
        """Find the newest prior run dir matching run_name under
        <database_dir>/.pipeline_runs, for --resume without --output-dir.

        Without this, --resume alone can't find anything to resume: the
        caller would otherwise fall through to a brand-new timestamped dir
        with no checkpoints in it, silently starting over instead of
        resuming. Only candidates that actually have a checkpoints/
        subdirectory count -- a dir whose name matches but that never got
        through _phase_initialization has nothing to resume either.

        Matching is anchored to the full <run_name>_<8 digits>_<6 digits>
        shape (the exact format __init__ generates below), not a prefix --
        otherwise 'TaxID28' would wrongly match 'TaxID286_...', and
        'Pseudomonas' would wrongly match 'Pseudomonas_aeruginosa_...'.
        Lexical sort on the name is correct (not mtime, which changes on
        touch/copy) because the timestamp format is fixed-width.
        """
        pipeline_runs = database_dir / '.pipeline_runs'
        if not pipeline_runs.is_dir():
            return None
        pattern = re.compile(rf'^{re.escape(run_name)}_\d{{8}}_\d{{6}}$')
        candidates = sorted(
            (p for p in pipeline_runs.iterdir()
             if p.is_dir() and pattern.match(p.name) and (p / 'checkpoints').is_dir()),
            key=lambda p: p.name)
        return candidates[-1] if candidates else None

    @staticmethod
    def _validate_clade_taxonomy(taxonomy: str, clade_name: str) -> str:
        """Validate a verbatim --clade-taxonomy string.

        Must be semicolon-separated rank__name tokens (e.g. "d__Bacteria;p__...")
        using only the GTDB rank letters, and must actually mention clade_name
        somewhere in it (a copy-paste of the wrong taxon's string is otherwise a
        silent, hard-to-notice mistake). Raises ValueError on malformed input.
        """
        taxonomy = taxonomy.strip()
        if not taxonomy:
            raise ValueError("--clade-taxonomy must not be empty.")
        tokens = taxonomy.split(';')
        for tok in tokens:
            if '__' not in tok:
                raise ValueError(
                    f"--clade-taxonomy token {tok!r} is not in 'rank__name' form. "
                    f"Expected e.g. 'd__Bacteria;p__Pseudomonadota;...;g__{clade_name}'.")
            prefix, _, _name = tok.partition('__')
            if prefix not in PipelineWrapper._GTDB_RANK_LETTERS:
                raise ValueError(
                    f"--clade-taxonomy token {tok!r} has an invalid rank letter "
                    f"{prefix!r}; must be one of {PipelineWrapper._GTDB_RANK_LETTERS}.")
        if clade_name.lower() not in taxonomy.lower():
            raise ValueError(
                f"--clade-taxonomy {taxonomy!r} does not mention --clade-name "
                f"{clade_name!r}. Double-check it's the right string.")
        return taxonomy

    def _resolve_local_taxonomy(self) -> Tuple[str, bool]:
        """Resolve the taxonomy string for local genome-ingest mode.

        Returns (taxonomy, is_routable) by precedence:
          1. --clade-taxonomy given: validated and used verbatim. Routable.
          2. --clade-name resolves against the local taxdump (a real NCBI taxon):
             render its full lineage. Routable.
          3. Unresolvable: fall back to "<clade-rank>__<clade-name>" and warn
             that the database will build but won't be matched by fully
             specified queries.

        Best-effort: taxdump absence/download failure falls back to step 3
        rather than failing the run (an offline --clade-taxonomy user needs no
        taxdump at all).
        """
        if self.clade_taxonomy:
            taxonomy = self._validate_clade_taxonomy(self.clade_taxonomy, self.clade_name)
            logger.info(f"  Using --clade-taxonomy verbatim: {taxonomy}")
            return taxonomy, True

        # Try resolving --clade-name against the local taxdump.
        try:
            sys.path.insert(0, str(self.script_dir / "utils"))
            from taxon_assembly_gatherer import (
                NCBITaxonomy, render_gtdb_lineage, TaxonAssemblyGatherer)

            taxdump_dir = self.output_dir / "taxon_query" / "taxdump"
            # Reuse the gatherer's download-if-missing logic without invoking its
            # __init__ (which raises on an unresolvable taxon -- not an error here).
            stub = TaxonAssemblyGatherer.__new__(TaxonAssemblyGatherer)
            stub.output_dir = self.output_dir / "taxon_query"
            stub.output_dir.mkdir(parents=True, exist_ok=True)
            stub.taxdump_dir = taxdump_dir
            stub._ensure_taxonomy_database()

            taxonomy_db = NCBITaxonomy(taxdump_dir)
            taxid = taxonomy_db.resolve_taxon(self.clade_name)
            if taxid:
                lineage = taxonomy_db.get_lineage(taxid)
                rendered = render_gtdb_lineage(lineage)
                if rendered:
                    rank = taxonomy_db.get_rank(taxid)
                    logger.info(
                        f"  ✓ --clade-name '{self.clade_name}' resolved against NCBI "
                        f"taxdump (TaxID {taxid}, rank {rank}): {rendered}")
                    return rendered, True
        except Exception as e:
            logger.warning(f"  ⚠ Could not resolve --clade-name against local taxdump: {e}")

        # Unresolvable: fall back to a name-only taxonomy at --clade-rank.
        taxonomy = f"{self.clade_rank}__{self.clade_name}"
        template = (
            f'd__Bacteria;p__...;c__...;o__...;f__...;g__{self.clade_name}'
            if self.clade_rank == 'g' else
            f'd__...;...;{self.clade_rank}__{self.clade_name}')
        logger.warning(
            f"  ⚠ '{self.clade_name}' did not resolve to a known NCBI taxon. "
            f"Falling back to name-only taxonomy: {taxonomy!r}")
        logger.warning(
            "  ⚠ This database WILL build, but will NOT be matched by "
            "fully-specified taxonomy queries (routing compares every rank "
            "from domain down). If you know the real lineage, pass it "
            f'explicitly, e.g.: --clade-taxonomy "{template}"')
        return taxonomy, False

    def _checkm_taxon_candidates(
        self,
        taxonomy: Optional[str] = None,
        taxid: Optional[str] = None,
        taxonomy_db=None,
    ) -> Optional[str]:
        """Build a '--checkm-taxon' "rank:Name;rank:Name" candidate list
        (most specific first) for CheckM1's `--checkm-marker-set taxon` mode.

        Two independent sources, both optional and additive:
          - taxid + taxonomy_db (an NCBITaxonomy instance, e.g.
            gatherer.taxonomy): walks the taxid's full lineage via
            get_taxid_chain, mapping each NCBI rank to CheckM's rank
            vocabulary (_NCBI_RANK_TO_CHECKM) and adding both the scientific
            name and any names.dmp synonyms (e.g. CheckM's 2015-era
            "Firmicutes" for current "Bacillota") -- synonyms matter because
            CheckM's own taxon_list predates current nomenclature.
          - taxonomy: a GTDB-format string ("d__...;p__...;...;g__Foo"),
            parsed rank-by-rank via its letter prefixes
            (_GTDB_PREFIX_TO_CHECKM_RANK). At genus/species, also adds a
            variant with any GTDB polyphyly suffix (e.g. "Bacillus_A" ->
            "Bacillus") stripped, since CheckM's reference predates GTDB's
            splits.

        Candidates from both sources are merged, most-specific-first,
        de-duplicated by (rank, lowercased name). Returns None if neither
        source yields anything (e.g. a --genome-dir clade name that didn't
        resolve against the local taxdump) -- callers should treat that as
        "no taxon candidates available" and let --checkm-marker-set taxon
        fall back to auto (the gather script's own behavior when
        --checkm-taxon is empty).
        """
        candidates = []  # [(rank, name), ...], most specific first
        seen = set()

        def _add(rank, name):
            name = (name or '').strip()
            if not name or (rank, name.lower()) in seen:
                return
            seen.add((rank, name.lower()))
            candidates.append((rank, name))

        if taxid and taxonomy_db is not None:
            try:
                chain = taxonomy_db.get_taxid_chain(str(taxid))
            except Exception:
                chain = []
            for tid in chain:
                rank = self._NCBI_RANK_TO_CHECKM.get(taxonomy_db.get_rank(tid))
                if not rank:
                    continue
                _add(rank, taxonomy_db.get_name(tid))
                for syn in taxonomy_db.get_synonyms(tid):
                    _add(rank, syn)

        if taxonomy:
            tokens = [t for t in taxonomy.split(';') if '__' in t]
            for tok in reversed(tokens):  # taxonomy strings are domain-first
                prefix, _, name = tok.partition('__')
                rank = self._GTDB_PREFIX_TO_CHECKM_RANK.get(prefix.strip())
                if not rank:
                    continue
                name = name.strip()
                _add(rank, name)
                if rank in ('genus', 'species'):
                    stripped = re.sub(r'_[A-Z]+$', '', name)
                    if stripped != name:
                        _add(rank, stripped)

        if not candidates:
            return None
        return ';'.join(f"{rank}:{name}" for rank, name in candidates)

    def run(self):
        """Main execution pipeline."""
        try:
            logger.info("=" * 70)
            logger.info("ORTHOPHYL PIPELINE WRAPPER")
            if self.taxon_mode:
                logger.info(f"*** TAXON MODE: {self.taxon} ***")
                if self.update_existing:
                    logger.info("*** UPDATE MODE: Checking for new assemblies ***")
            if self.local_mode:
                logger.info(f"*** LOCAL GENOME-INGEST MODE: {self.clade_name} ***")
                logger.info("*** NOTE: clade name/taxonomy is user-supplied, not "
                            "assigned by NCBI ***")
            if self.dry_run:
                logger.info("*** DRY RUN MODE - No commands will be executed ***")
            if self.verbose == 1:
                logger.info("*** VERBOSE MODE (Level 1) - Showing stdout ***")
            elif self.verbose >= 2:
                logger.info("*** VERBOSE MODE (Level 2) - Showing stdout and stderr ***")
            logger.info("=" * 70)
            
            if self.verbose:
                logger.info(f"Configuration:")
                if self.taxon_mode:
                    logger.info(f"  Taxon: {self.taxon}")
                    logger.info(f"  Taxon rank: {self.taxon_rank or 'auto-detect'}")
                    logger.info(f"  Update existing: {self.update_existing}")
                else:
                    logger.info(f"  Input file: {self.input_file}")
                logger.info(f"  Database dir: {self.database_dir}")
                logger.info(f"  Output dir: {self.output_dir}")
                logger.info(f"  Threads: {self.threads}")
                logger.info(f"  Gather script: {self.gather_script}")
                logger.info(f"  Resume: {self.resume}")
                logger.info(f"  Skip download: {self.skip_download}")
                logger.info(f"  Low RAM mode: {self.low_ram}")
                logger.info(f"  Use bbmap stats: {self.use_bbmap}")
                logger.info(f"  QC tool: {self.qc_tool or 'auto'}")
                logger.info(f"  CheckM threads override: {self.checkm_threads or 'auto'}")
                logger.info(f"  CheckM1 --gplace_max_memory override: {self.gplace_max_memory or 'auto'}")
                logger.info(f"  CheckM1 marker-set mode: {self.checkm_marker_set or 'auto'}")

            # Phase 1: Initialization
            self._phase_initialization()
            
            # Branch based on mode
            if self.taxon_mode:
                # NEW: Taxon mode workflow
                return self._run_taxon_mode()
            elif self.local_mode:
                # NEW: Local genome-ingest mode workflow
                return self._run_local_genomes_mode()
            else:
                # Original: Batch mode workflow
                return self._run_batch_mode()
            
        except Exception as e:
            logger.error(f"Pipeline failed: {e}", exc_info=True)
            self.pipeline_status['status'] = 'failed'
            self.pipeline_status['error'] = str(e)
            self._save_final_status()
            return 1
    
    def _run_batch_mode(self) -> int:
        """Run original batch mode workflow."""
        # Phase 2: Routing
        routing_results = self._phase_routing()
        self._collect_geo_query_ids(routing_results)

        # Phase 3a: ReLeaf route
        if routing_results['releaf_batch']:
            self._phase_releaf(routing_results['releaf_batch'])
        
        # Phase 3b: OrthoPhyl route
        if routing_results['orthophyl_batch']:
            self._phase_orthophyl(routing_results['orthophyl_batch'])

        # Phase 3c: lazy subclade-build route (build tree on demand, then ReLeaf)
        if routing_results.get('subclade_build_batch'):
            self._phase_subclade_build(routing_results['subclade_build_batch'])

        # Phase 4: Results aggregation
        self._phase_aggregation()
        
        # Check for failures
        failures = len(self.pipeline_status.get('failures', []))
        
        logger.info("=" * 70)
        if failures == 0:
            logger.info("PIPELINE COMPLETE!")
        else:
            logger.error(f"PIPELINE COMPLETED WITH {failures} FAILURE(S)")
            logger.error("See summary report for details")
        logger.info("=" * 70)
        
        self._save_final_status()
        return 1 if failures > 0 else 0
    
    def _run_taxon_mode(self) -> int:
        """Run taxon mode workflow."""
        # Check if database exists for this taxon
        existing_db = self._check_existing_taxon_database()
        
        if existing_db and self.update_existing:
            # Update mode: add new assemblies to existing database
            logger.info(f"\n✓ Found existing database: {existing_db['db_dir']}")
            logger.info(f"  Current assemblies: {existing_db['n_assemblies']}")
            return self._run_taxon_update_mode(existing_db)
        elif existing_db and not self.update_existing:
            # Database exists but not in update mode
            logger.error(f"\n✗ Database already exists for taxon '{self.taxon}': {existing_db['db_dir']}")
            logger.error(f"  Use --update-existing to add new assemblies to this database")
            logger.error(f"  Or use a different --output-dir to create a new run")
            return 1
        else:
            # Create new database from taxon
            logger.info(f"\n→ No existing database found for taxon '{self.taxon}'")
            logger.info(f"  Creating new database...")
            return self._run_taxon_create_mode()
    
    def _phase_initialization(self):
        """Phase 1: Initialize directory structure and validate dependencies."""
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 1: INITIALIZATION")
        logger.info("=" * 70)
        
        if self._check_checkpoint('initialization') and self.resume:
            logger.info("✓ Initialization already complete (resuming)")
            return
        
        # Create directory structure
        for dir_path in [self.routing_dir, self.releaf_dir, self.orthophyl_dir,
                        self.results_dir, self.logs_dir, self.checkpoint_dir]:
            dir_path.mkdir(parents=True, exist_ok=True)
        
        logger.info("✓ Created directory structure")
        
        # Validate dependencies
        self._validate_dependencies()
        logger.info("✓ Dependencies validated")
        
        # Initialize or validate databases (skip in taxon create mode / local mode)
        if self.local_mode:
            # Local genome-ingest mode: database directory will be created during
            # workflow, same as taxon create mode. No database_index.json required.
            logger.info(f"✓ Local genome-ingest mode: database will be created for "
                        f"'{self.clade_name}'")
            if self.database_dir:
                self.database_dir.mkdir(parents=True, exist_ok=True)
        elif self.taxon_mode and not self.update_existing:
            # Taxon create mode: database directory will be created during workflow
            logger.info(f"✓ Taxon create mode: database will be created for '{self.taxon}'")
            # Ensure database_dir exists as a directory (but may be empty)
            if self.database_dir:
                self.database_dir.mkdir(parents=True, exist_ok=True)
        elif self.taxon_mode and self.update_existing:
            # Taxon update mode: database directory must exist with databases
            logger.info(f"✓ Taxon update mode: checking for existing database for '{self.taxon}'")
            if not self.database_dir.exists():
                raise FileNotFoundError(
                    f"Database directory not found: {self.database_dir}\n"
                    f"Cannot update non-existent database. Use create mode first."
                )
            # Database index is optional in taxon mode - we search for matching databases directly
        elif not self.database_dir.exists() or not (self.database_dir / "database_index.json").exists():
            if self.orthophyl_runs_tsv and self.orthophyl_runs_tsv.exists():
                logger.info("Creating initial databases...")
                self._create_initial_databases()
            else:
                raise FileNotFoundError(
                    f"Database directory not found: {self.database_dir}\n"
                    f"Please provide --orthophyl-runs to create initial databases"
                )
        else:
            logger.info(f"✓ Found existing database directory: {self.database_dir}")
            with open(self.database_dir / "database_index.json", 'r') as f:
                db_index = json.load(f)
            logger.info(f"  Loaded {db_index['n_databases']} databases")
        
        self._write_checkpoint('initialization')
        self.pipeline_status['phases']['initialization'] = {'status': 'complete'}
    
    def _validate_dependencies(self):
        """Check that all required scripts and tools are available."""
        # --geo needs matplotlib for render_map/render_tree. Checked fatally
        # at startup (rather than left to --geo's own non-fatal failure
        # policy) so a missing dependency surfaces before hours of compute,
        # not after the first tree is built.
        if self.geo and importlib.util.find_spec("matplotlib") is None:
            raise ImportError(
                "--geo requires matplotlib, which is not installed in this "
                "environment. Install it (e.g. `mamba install -n orthophyl "
                "-c conda-forge matplotlib`, or add it to the container "
                "recipe) or omit --geo."
            )

        required_scripts = {
            'Assembly Router': self.assembly_router,
            'Database Creator': self.database_creator,
            'OrthoPhyl': self.orthophyl_script,
            'ReLeaf': self.releaf_script
        }

        missing = []
        for name, script_path in required_scripts.items():
            if not script_path.exists():
                missing.append(f"{name}: {script_path}")

        if missing:
            raise FileNotFoundError(
                "Missing required scripts:\n" + "\n".join(f"  - {m}" for m in missing)
            )

        # Whether THIS run actually needs a working gather script, decided
        # before any network-touching taxonomy resolution happens
        # (TaxonAssemblyGatherer's constructor downloads the NCBI taxdump) --
        # so a bad/missing script fails here, not deep inside
        # _run_taxon_create_mode after that work has already run.
        #
        # Taxon mode: mirrors _run_taxon_mode's own dispatch -- existing_db is
        # None means create mode regardless of --update-existing (hard
        # required); an existing_db match means update mode (soft, same as
        # today -- update mode tolerates no gather script by skipping QC on
        # the new assemblies). This re-check is pure local filesystem I/O
        # (glob + JSON read under database_dir, no network), so repeating it
        # here costs nothing.
        gather_required = False
        if self.taxon_mode:
            gather_required = self._check_existing_taxon_database() is None
        elif self.local_mode:
            gather_required = not self.skip_qc

        gather_ok = (
            self.gather_script is not None
            and self.gather_script.is_file()
            and os.access(self.gather_script, os.X_OK)
        )

        if self.gather_script is not None and not gather_ok:
            if not self.gather_script.exists():
                reason = "not found"
            elif not self.gather_script.is_file():
                reason = "not a regular file"
            else:
                reason = "not executable (chmod +x it)"
            if gather_required:
                raise FileNotFoundError(
                    f"Gather script is {reason}: {self.gather_script}\n"
                    f"This mode cannot proceed without a working genome "
                    f"download/QC script. Fix the path/permissions, or pass "
                    f"--skip-qc (local-genome-ingest mode only) to proceed "
                    f"without it."
                )
            # Not required for this run -- same soft fallback as always. No
            # --help/smoke-test invocation here: gather_filter_asms.sh
            # unconditionally sources ~/.bash_profile and runs `conda
            # activate` before it parses any flags (see
            # utils/gather_filter_asms.sh), so even a --help call would carry
            # those side effects.
            logger.warning(f"Genome download script is {reason}: {self.gather_script}")
            logger.warning("  Will generate manual download instructions instead")
            self.gather_script = None
        elif gather_required and self.gather_script is None:
            raise FileNotFoundError(
                "This mode (taxon create, or local-genome-ingest without "
                "--skip-qc) requires a gather script (e.g. --gather-script "
                "utils/gather_filter_asms.sh), but none was provided."
            )

    def _log_command(self, cmd: List) -> None:
        """Print a constructed command to real STDOUT, unconditionally.

        Every subprocess the wrapper runs (or skips under --dry-run) is
        announced here rather than via logger.info, because logger's default
        StreamHandler writes to stderr and most call sites previously gated
        this line behind --verbose. Call this right after `cmd` is fully
        built, before the --dry-run branch, so dry runs show the same line
        real runs do.
        """
        tag = "[DRY RUN] " if self.dry_run else ""
        print(f"{tag}COMMAND: {' '.join(str(c) for c in cmd)}", flush=True)

    def _create_initial_databases(self):
        """Create initial databases from orthophyl_runs.tsv."""
        cmd = [
            sys.executable, str(self.database_creator),
            '--input', str(self.orthophyl_runs_tsv),
            '--output-dir', str(self.database_dir)
        ]

        self._log_command(cmd)

        if self.dry_run:
            logger.info("  [DRY RUN] Would create initial databases")
            return
        
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode != 0:
            raise RuntimeError(f"Database creation failed:\n{result.stderr}")
        
        logger.info("✓ Initial databases created")
    
    def _phase_routing(self) -> Dict:
        """Phase 2: Route all assemblies."""
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 2: ASSEMBLY ROUTING")
        logger.info("=" * 70)
        
        if self._check_checkpoint('routing') and self.resume:
            logger.info("✓ Routing already complete (resuming)")
            return self._load_routing_results()
        
        # Build command
        cmd = [
            sys.executable, str(self.assembly_router),
            '--batch', str(self.input_file),
            '--database-dir', str(self.database_dir),
            '--output-dir', str(self.routing_dir),
            '--threads', str(self.threads),
            '--placement', self.placement,
        ]

        if self.gather_script:
            cmd.extend(['--gather-filter-script', str(self.gather_script)])

        logger.info(f"Running assembly router...")
        self._log_command(cmd)
        logger.info(f"  Input: {self.input_file}")
        logger.info(f"  Database: {self.database_dir}")

        if self.dry_run:
            logger.info("  [DRY RUN] Would run assembly routing")
            # In dry run, create mock routing results for preview
            return self._create_mock_routing_results()

        # Run routing
        log_file = self.logs_dir / "routing.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(cmd, stderr=f, text=True)
            elif self.verbose >= 2:
                result = subprocess.run(cmd, text=True)
            else:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)

        if result.returncode != 0:
            raise RuntimeError(f"Routing failed. Check log: {log_file}")

        logger.info("✓ Routing complete")

        # Parse routing results
        routing_results = self._parse_routing_results()

        subclade_build_count = sum(
            len(v) for v in routing_results['subclade_build_batch'].values())
        logger.info(f"\nRouting Summary:")
        logger.info(f"  ReLeaf route: {len(routing_results['releaf_batch'])} assemblies")
        logger.info(f"  OrthoPhyl route: {sum(len(v) for v in routing_results['orthophyl_batch'].values())} assemblies")
        logger.info(f"    ({len(routing_results['orthophyl_batch'])} unique taxa)")
        logger.info(f"  Subclade-build route: {subclade_build_count} assemblies")
        logger.info(f"    ({len(routing_results['subclade_build_batch'])} unbuilt subclades)")

        self._write_checkpoint('routing')
        self.pipeline_status['phases']['routing'] = {
            'status': 'complete',
            'releaf_count': len(routing_results['releaf_batch']),
            'orthophyl_count': sum(len(v) for v in routing_results['orthophyl_batch'].values()),
            'subclade_build_count': subclade_build_count,
        }

        return routing_results

    def _resolve_against_database_dir(self, value: Optional[str]) -> Optional[str]:
        """Resolve a routing-JSON path field against self.database_dir.

        assembly_router.py's _relpath_to_database_dir writes database_dir/
        members_file/sketch_file/source_genome_dir relative to --database-dir
        so a --resume from a different host/container environment than where
        routing ran still works; Path(base) / "/abs" passes an absolute
        legacy value through unchanged.
        """
        if not value:
            return value
        return str(self.database_dir / value)

    def _parse_routing_results(self) -> Dict:
        """Parse routing decision JSON files."""
        releaf_batch = []
        orthophyl_batch = defaultdict(list)
        # Unbuilt subclades a query routed to: build the tree on demand, then
        # ReLeaf. Grouped by subclade name so one build serves all queries that
        # landed there.
        subclade_build_batch = defaultdict(list)

        for json_file in self.routing_dir.glob("routing_decision_*.json"):
            with open(json_file, 'r') as f:
                decision = json.load(f)

            # Defense in depth: assembly_router.py already sanitizes assembly_id/
            # download_value before writing this JSON, but this file could in
            # principle be hand-edited or produced by a differently-versioned
            # router -- don't trust it blindly, since every value read here
            # becomes taxon_name/sc_name/assembly_id in real Path joins
            # (self.orthophyl_dir / "downloads" / taxon_name, input_dir /
            # f"{assembly_id}.fna", etc.) throughout this module.
            assembly_id = sanitize_path_component(decision['assembly_id'])

            pipeline = decision['pipeline']
            if pipeline == 'ReLeaf':
                releaf_batch.append({
                    'assembly_id': assembly_id,
                    'assembly_path': decision['assembly'],
                    'database': decision['matched_database'],
                    'database_dir': self._resolve_against_database_dir(decision['database_dir']),
                    'tree_method': decision.get('tree_method', 'iqtree'),
                    'tree_data': decision.get('tree_data', 'CDS'),
                    'annotator': decision.get('annotator', 'prodigal'),
                })
            elif pipeline == 'OrthoPhyl_subclade_build':
                # Lazy subclade: registered (built=false) at partition time but
                # never built because no query landed there then. This query is
                # the first to route here, so the wrapper builds its tree, then
                # ReLeafs.
                sc_name = sanitize_path_component(decision['subclade_name'])
                raw_parent_taxon = decision.get('parent_taxon')
                subclade_build_batch[sc_name].append({
                    'assembly_id': assembly_id,
                    'assembly_path': decision['assembly'],
                    'subclade_name': sc_name,
                    'parent_taxon': (sanitize_path_component(raw_parent_taxon)
                                     if raw_parent_taxon else raw_parent_taxon),
                    'subclade_id': decision.get('subclade_id'),
                    'database_dir': self._resolve_against_database_dir(decision['database_dir']),
                    'subclade_taxonomy': decision.get('subclade_taxonomy'),
                    'members_file': self._resolve_against_database_dir(decision.get('members_file')),
                    'sketch_file': self._resolve_against_database_dir(decision.get('sketch_file')),
                    'source_genome_dir': self._resolve_against_database_dir(decision.get('source_genome_dir')),
                    'taxonomy': decision.get('query_taxonomy'),
                    'tree_method': decision.get('tree_method', 'iqtree'),
                    'tree_data': decision.get('tree_data', 'CDS'),
                })
            else:  # OrthoPhyl
                taxon = sanitize_path_component(decision['download_value'])
                orthophyl_batch[taxon].append({
                    'assembly_id': assembly_id,
                    'assembly_path': decision['assembly'],
                    'download_rank': decision['download_rank'],
                    'taxonomy': decision['query_taxonomy'],
                    'download_taxonomy': decision['download_taxonomy']
                })

        return {
            'releaf_batch': releaf_batch,
            'orthophyl_batch': dict(orthophyl_batch),
            'subclade_build_batch': dict(subclade_build_batch),
        }
    
    def _phase_releaf(self, releaf_batch: List[Dict]):
        """Phase 3a: Execute ReLeaf for matched assemblies."""
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 3A: RELEAF ROUTE (Matched Databases)")
        logger.info("=" * 70)
        
        # Group by database
        by_database = defaultdict(list)
        for item in releaf_batch:
            by_database[item['database']].append(item)
        
        logger.info(f"Processing {len(releaf_batch)} assemblies across {len(by_database)} databases")
        
        for database_name, assemblies in by_database.items():
            checkpoint_name = f"releaf_{database_name}"
            
            if self._check_checkpoint(checkpoint_name) and self.resume:
                logger.info(f"\n✓ ReLeaf for {database_name} already complete (resuming)")
                continue
            
            logger.info(f"\n--- Processing database: {database_name} ({len(assemblies)} assemblies) ---")
            
            # Prepare input directory
            input_dir = self.releaf_dir / database_name / "input_genomes"
            input_dir.mkdir(parents=True, exist_ok=True)
            
            # Copy assemblies
            for asm in assemblies:
                src = Path(asm['assembly_path'])
                dst = input_dir / f"{asm['assembly_id']}.fna"
                if not dst.exists():
                    shutil.copy(src, dst)
                logger.info(f"  Prepared: {asm['assembly_id']}")
            
            # Get database path and parameters
            db_dir = Path(assemblies[0]['database_dir'])
            tree_method = assemblies[0]['tree_method']
            tree_data = assemblies[0]['tree_data']
            annotator = assemblies[0].get('annotator', 'prodigal')

            # Run ReLeaf
            output_dir = self.releaf_dir / database_name
            try:
                self._run_releaf(
                    database_dir=db_dir,
                    input_genomes=input_dir,
                    output_dir=output_dir,
                    tree_method=tree_method,
                    tree_data=tree_data,
                    database_name=database_name,
                    n_assemblies=len(assemblies),
                    annotator=annotator,
                )
                self._write_checkpoint(checkpoint_name)
            except Exception as e:
                logger.error(f"✗ ReLeaf failed for {database_name}: {e}")
                # Continue with other databases rather than failing entire pipeline
                continue
        
        self.pipeline_status['phases']['releaf'] = {
            'status': 'complete',
            'databases_processed': len(by_database)
        }
    
    def _run_releaf(
        self,
        database_dir: Path,
        input_genomes: Optional[Path],
        output_dir: Path,
        tree_method: str,
        tree_data: str,
        database_name: str,
        n_assemblies: int = 0,
        annotator: str = 'prodigal',
        annotation_dirs: Optional[Tuple[Path, Path]] = None,
    ):
        """Execute ReLeaf for a single database.

        annotator: the TARGET DATABASE's own annotator (from its
        database_config.json, via the routing-decision chain), NOT this
        run's --annotator CLI default -- a query routed to a viral DB must
        always be annotated viral-style, regardless of how this run was
        invoked. When it's 'viral', this run still needs --vadr-models/
        --vigor-db-dir on the command line (CLI-level tool/DB paths, not
        per-database) to annotate the new query the same way the DB's
        existing genomes were.

        annotation_dirs (nucl_dir, prot_dir), mutually exclusive with
        input_genomes: skips ReLeaf's raw-genome annotation step entirely
        (ReLeaf.sh's -a, same as _run_orthophyl's -a for OrthoPhyl.sh) --
        used by the viral update-mode path, where the new genomes are
        NCBI's own pre-annotated CDS+protein, not raw FASTAs needing
        VADR/VIGOR4. When set, the annotator=='viral' VADR/VIGOR flags
        below are skipped (there is nothing left to annotate).
        """
        if (input_genomes is None) == (annotation_dirs is None):
            raise ValueError(
                "_run_releaf requires exactly one of input_genomes or "
                "annotation_dirs")

        # Handle stale ReLeaf_dir from previous run
        releaf_dir = database_dir / 'orthophyl_run' / 'ReLeaf_dir'
        if releaf_dir.exists() and not self.resume:
            logger.warning(f"  ⚠ Removing stale ReLeaf output: {releaf_dir}")
            shutil.rmtree(releaf_dir)

        # Fix: Use correct ReLeaf.sh flags (see script_lib/arg_parse_addem.sh)
        # -s/--storage_dir, -g/--genome_dir or -a/--annotations, -t/--threads,
        # -p/--phylo_tool, -o/--omics
        cmd = [
            str(self.releaf_script),
            '-s', str(database_dir / 'orthophyl_run'),  # --storage_dir (not --store)
        ]
        if annotation_dirs is not None:
            nucl_dir, prot_dir = annotation_dirs
            cmd += ['-a', f"{nucl_dir},{prot_dir}"]
        else:
            cmd += ['-g', str(input_genomes)]              # --genome_dir (not --input_genomes)
        cmd += [
            '-t', str(self.threads),                     # --threads
            '-p', tree_method,                           # --phylo_tool (not --tree_method)
            '-o', tree_data                              # --omics (not --TREE_DATA, expects CDS|PROT|BOTH)
        ]
        if annotation_dirs is None and annotator == 'viral':
            if not self.vadr_model_libs or not self.vigor_db_dir:
                raise RuntimeError(
                    f"Database {database_name} was built with --annotator "
                    f"viral, but this run has no --vadr-models/"
                    f"--vigor-db-dir to annotate the new query genome(s) "
                    f"the same way. Re-run with --vadr-models/--vigor-db/"
                    f"--vigor-db-dir matching the original build.")
            cmd.extend(['--annotator', 'viral',
                        '--vadr-models', self.vadr_model_libs,
                        '--vigor-db', self.vigor_db,
                        '--vigor-db-dir', str(self.vigor_db_dir)])

        logger.info(f"  Running ReLeaf...")
        self._log_command(cmd)
        logger.info(f"    Database: {database_dir}")
        logger.info(f"    Method: {tree_method}, Data: {tree_data}")

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would run ReLeaf for {database_name}")
            return

        log_file = self.logs_dir / f"releaf_{database_name}.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(
                    cmd,
                    stderr=f,
                    text=True,
                    cwd=str(output_dir)
                )
            elif self.verbose >= 2:
                result = subprocess.run(
                    cmd,
                    text=True,
                    cwd=str(output_dir)
                )
            else:
                result = subprocess.run(
                    cmd,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    text=True,
                    cwd=str(output_dir)
                )
        
        if result.returncode != 0:
            error_msg = f"ReLeaf failed for {database_name}. Check log: {log_file}"
            self.pipeline_status['failures'].append({
                'type': 'releaf',
                'database': database_name,
                'error': error_msg,
                'log': str(log_file)
            })
            raise RuntimeError(error_msg)
        
        # Verify expected outputs exist (ReLeaf writes to $store/ReLeaf_dir)
        releaf_output = database_dir / 'orthophyl_run' / 'ReLeaf_dir'
        expected_files = [
            releaf_output / 'new_prot_alignments.trm.nm',
            releaf_output / 'new_CDS_alignments.trm.nm',
            releaf_output / 'new_trees'
        ]
        missing = [f for f in expected_files if not f.exists()]
        if missing:
            error_msg = (
                f"ReLeaf completed but missing expected outputs:\n" +
                "\n".join(f"  - {f}" for f in missing) +
                f"\nCheck log: {log_file}"
            )
            self.pipeline_status['failures'].append({
                'type': 'releaf',
                'database': database_name,
                'error': error_msg,
                'log': str(log_file)
            })
            raise RuntimeError(error_msg)
        
        logger.info(f"  ✓ ReLeaf complete for {database_name}")
        
        # Track success
        self.pipeline_status['successes'].append({
            'type': 'releaf',
            'database': database_name,
            'assemblies': n_assemblies
        })
            
        # Create new database version from ReLeaf output
        if self.releaf_versioner.exists():
            self._create_releaf_version(database_name, database_dir)
        else:
            logger.warning(f"  ⚠ ReLeaf versioner not found, skipping version creation")
    
    def _create_releaf_version(self, database_name: str, database_dir: Path):
        """Create a new database version from ReLeaf output."""
        logger.info(f"\n  Creating new database version from ReLeaf output...")
        
        # ReLeaf writes to $store/ReLeaf_dir (inside database's orthophyl_run)
        releaf_output_dir = database_dir / 'orthophyl_run' / 'ReLeaf_dir'
        
        if not releaf_output_dir.exists():
            logger.warning(f"  ⚠ ReLeaf output not found: {releaf_output_dir}")
            return
        
        # Find the database directory
        db_dir = database_dir

        cmd = [
            sys.executable, str(self.releaf_versioner),
            '--database-dir', str(db_dir),
            '--releaf-output', str(releaf_output_dir)
        ]
        
        self._log_command(cmd)

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would create new database version")
            return

        log_file = self.logs_dir / f"releaf_version_{database_name}.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(cmd, stderr=f, text=True)
            elif self.verbose >= 2:
                result = subprocess.run(cmd, text=True)
            else:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
        
        if result.returncode != 0:
            logger.error(f"  ✗ Failed to create database version. Check log: {log_file}")
        else:
            logger.info(f"  ✓ Created new database version for {database_name}")
    
    def _phase_orthophyl(self, orthophyl_batch: Dict[str, List[Dict]]):
        """Phase 3b: Execute OrthoPhyl route for novel taxa."""
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 3B: ORTHOPHYL ROUTE (Novel Taxa)")
        logger.info("=" * 70)
        
        logger.info(f"Processing {len(orthophyl_batch)} novel taxa")
        
        for taxon_name, assemblies in orthophyl_batch.items():
            logger.info(f"\n{'=' * 60}")
            logger.info(f"Processing taxon: {taxon_name} ({len(assemblies)} assemblies)")
            logger.info(f"{'=' * 60}")
            try:
                self._process_orthophyl_taxon(taxon_name, assemblies)
            except Exception as e:
                logger.error(f"✗ OrthoPhyl failed for {taxon_name}: {e}")
                # Continue with other taxa rather than failing entire pipeline
                continue

        self.pipeline_status['phases']['orthophyl'] = {
            'status': 'complete',
            'taxa_processed': len(orthophyl_batch)
        }

    def _process_orthophyl_taxon(self, taxon_name: str, assemblies: List[Dict]):
        """Handle one novel taxon: download RAW -> partition -> QC+build needed subclades.

        Partitioning happens BEFORE the expensive CheckM2 QC: only the subclade(s)
        that will actually become trees get QC'd. When the raw set fits under
        max_tree_genomes, this collapses to the classic single-tree flow.
        """
        download_dir = self.orthophyl_dir / "downloads" / taxon_name

        # ---- Stage 1: download the RAW genome set (no QC yet) ----
        raw_dir = download_dir / "assemblies_all.TMP"
        if self._check_checkpoint(f"download_{taxon_name}") and self.resume and raw_dir.exists():
            logger.info(f"  ✓ Raw download already complete (resuming)")
        elif not self.skip_download:
            raw_dir = self._download_raw(taxon_name, download_dir, query_assemblies=assemblies)
            self._write_checkpoint(f"download_{taxon_name}")
        else:
            logger.info(f"  Skipping download (--skip-download)")
            if not raw_dir.exists():
                raise FileNotFoundError(
                    f"--skip-download specified but no raw genomes at: {raw_dir}\n"
                    f"Provide raw FASTAs there or drop --skip-download.")

        raw_files = (list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
                     if raw_dir.exists() else [])
        raw_count = len(raw_files)
        logger.info(f"  Raw genomes downloaded: {raw_count}")

        # Batch-mode novel taxa have a GTDB taxonomy string (from the router's
        # download decision) but no NCBI taxid -- only the taxonomy-string
        # source of _checkm_taxon_candidates applies here (no synonym lookup).
        checkm_taxon = self._checkm_taxon_candidates(
            taxonomy=assemblies[0]['download_taxonomy'])

        # ---- Opt-in megatree: partition -> per-subclade trees -> backbone graft ----
        # When --megatree is set, an oversized taxon is covered in full instead of
        # subsampled. Under the ceiling this collapses to the normal single tree.
        if self.megatree and raw_count > self.max_tree_genomes:
            self._run_megatree(
                taxon_name=taxon_name, raw_dir=raw_dir,
                query_assemblies=assemblies,
                taxonomy=assemblies[0]['download_taxonomy'],
                checkm_taxon=checkm_taxon)
            return

        # ---- Stage 2: cap tree size (default = diverse subsample) ----
        # Over the ceiling, the DEFAULT large-taxon behavior is to build ONE tree
        # from a MASH greedy max-min diverse subset (no O(n^2) matrix). Query
        # genomes seed the pick so they are always retained. The subsampled dir
        # then flows through the single-tree path below exactly like a raw dir.
        if raw_count > self.max_tree_genomes:
            logger.info(f"  Raw count {raw_count} > max_tree_genomes "
                        f"{self.max_tree_genomes}: diverse-subsampling to "
                        f"{self.subsample_size} genomes")
            query_stems = [Path(a['assembly_path']).stem for a in assemblies]
            raw_dir = self._subsample_genomes(
                taxon_name, raw_dir, self.subsample_size,
                must_keep_stems=query_stems)
            raw_files = (list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
                         if raw_dir.exists() else [])
            raw_count = len(raw_files)

        # ---- Stage 3: QC + build one tree over the (possibly subsampled) set ----
        entry = {'subclade_id': 1, 'name': taxon_name, 'n_genomes': raw_count,
                 'members_file': None, 'sketch_file': None}
        self._build_subclade(
            taxon_name=taxon_name, entry=entry, raw_dir=raw_dir,
            query_assemblies=assemblies,
            taxonomy=assemblies[0]['download_taxonomy'],
            is_subclade=False, checkm_taxon=checkm_taxon)

    def _run_megatree(self, taxon_name: str, raw_dir: Path,
                      query_assemblies: List[Dict], taxonomy: str,
                      taxonomy_source: str = 'ncbi',
                      qc_applied: bool = True,
                      checkm_taxon: Optional[str] = None) -> None:
        """Opt-in large-taxon strategy: partition -> per-subclade trees -> graft.

        For an oversized taxon (raw count > max_tree_genomes) build FULL coverage
        rather than a subsample:

          1. Enforce --max-total-genomes (the partitioner builds a dense O(n^2)
             MASH matrix; refuse rather than OOM).
          2. Partition the raw set into subclades of <= subclade_size genomes.
          3. Build a full OrthoPhyl tree for EVERY subclade (queries mapped to
             their subclade via the manifest's query_assignments) and pick
             backbone_reps diverse reps per subclade (MASH greedy max-min,
             seeded by that subclade's queries). DEFAULT order (independent):
             each subclade's tree first, THEN the backbone built from pooled
             reps. --megatree-hmm-reuse order (reversed): the backbone is
             built FIRST from pooled reps picked off each subclade's QC'd
             member pool, so every subclade can then build using the
             backbone's own orthogroup HMMs (OrthoPhyl.sh --hmm-assign-dir)
             instead of its own independent OrthoFinder run -- see
             _build_megatree_subclades_hmm_reuse.
          4. Graft each subclade tree onto its reps in the backbone -> one merged
             megatree, flagging (not resolving) high-support bipartition conflicts.
          5. Publish the merged tree + conflict report and create the taxon DB from
             the backbone run so ReLeaf has a coherent HMM set.

        Checkpointed per stage; dry-run short-circuits.

        taxonomy_source/qc_applied (default 'ncbi'/True, byte-identical for
        every existing --taxon/--input caller): provenance flags passed
        straight through to every DB-creation call this method makes
        (backbone, every subclade, every lazy registration) -- the
        --genome-dir local megatree path passes 'user_supplied'/True.

        checkm_taxon (optional): computed ONCE by the caller from the whole
        taxon's own taxonomy/taxid (see _checkm_taxon_candidates), then
        passed straight through to every subclade's QC call -- every
        subclade inherits the parent taxon's candidates rather than each
        re-deriving its own from a synthetic subclade label.
        """
        logger.info("\n" + "=" * 70)
        logger.info(f"MEGATREE: full-coverage build for {taxon_name}")
        logger.info("=" * 70)

        raw_files = (list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
                     if raw_dir.exists() else [])
        raw_count = len(raw_files)

        # (1) Guard the dense matrix.
        self._enforce_total_genome_ceiling(taxon_name, raw_count)

        # (2) Partition into size-bounded subclades.
        manifest = self._partition_genomes(
            taxon_name, raw_dir, query_assemblies, max_size=self.subclade_size)
        subclades = manifest['subclades']
        assignments = manifest.get('query_assignments', {})
        logger.info(f"  Partitioned into {len(subclades)} subclade(s)")

        # Map queries to their subclade.
        query_by_subclade: Dict[str, List[Dict]] = {}
        for asm in query_assemblies:
            name = Path(asm['assembly_path']).name
            sc = assignments.get(name)
            query_by_subclade.setdefault(sc, []).append(asm)

        backbone_dir = self.orthophyl_dir / "megatree" / taxon_name / "backbone_genomes"
        backbone_dir.mkdir(parents=True, exist_ok=True)
        backbone_out = self.orthophyl_dir / "megatree" / taxon_name / "backbone_run"

        # (3) Build every subclade + collect backbone reps -- order depends
        # on --megatree-hmm-reuse (see docstring).
        if self.megatree_hmm_reuse:
            subclade_specs = self._build_megatree_subclades_hmm_reuse(
                taxon_name=taxon_name, raw_dir=raw_dir, subclades=subclades,
                query_by_subclade=query_by_subclade, taxonomy=taxonomy,
                backbone_dir=backbone_dir, backbone_out=backbone_out,
                taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                checkm_taxon=checkm_taxon)
        else:
            subclade_specs = self._build_megatree_subclades_independent(
                taxon_name=taxon_name, raw_dir=raw_dir, subclades=subclades,
                query_by_subclade=query_by_subclade, taxonomy=taxonomy,
                backbone_dir=backbone_dir,
                taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                checkm_taxon=checkm_taxon)

            # Backbone tree built AFTER subclades in the default order.
            if self._check_checkpoint(f"megatree_backbone_{taxon_name}") and self.resume:
                logger.info(f"  ✓ Backbone tree already built for {taxon_name} (resuming)")
            else:
                self._check_backbone_dir_nonempty(taxon_name, backbone_dir)
                logger.info(f"\n  Building backbone tree from "
                            f"{len(subclade_specs)} subclade rep sets")
                self._run_orthophyl(
                    input_dir=backbone_dir, output_dir=backbone_out,
                    taxon_name=f"{taxon_name}_backbone", assemblies=[])
                self._write_checkpoint(f"megatree_backbone_{taxon_name}")

        backbone_tree = self._locate_species_tree(backbone_out)

        # (4) Graft subclade trees onto the backbone.
        megatree_dir = self.results_dir / "trees" / "orthophyl"
        megatree_dir.mkdir(parents=True, exist_ok=True)
        merged_tree = megatree_dir / f"{taxon_name}_megatree.nwk"
        conflict_report = megatree_dir / f"{taxon_name}_megatree_conflicts.json"

        subclade_args = []
        for sc_name, spec in sorted(subclade_specs.items()):
            if not spec['reps']:
                logger.warning(f"    Subclade {sc_name} contributed no backbone "
                               f"reps; skipping its graft.")
                continue
            subclade_args.append(
                ['--subclade', f"{sc_name}:{spec['tree']}:{','.join(spec['reps'])}"])

        if not subclade_args:
            # Every subclade was lazy (e.g. --megatree-lazy with no query
            # anywhere, so none got its own full tree built) or none had
            # usable reps -- megatree_graft.py's --subclade is required=True,
            # so it would reject a call with zero of them. Nothing to graft:
            # publish the backbone tree itself as the megatree.
            logger.info(
                f"  No subclade trees to graft for {taxon_name} "
                f"(--megatree-lazy deferred all of them, or none had usable "
                f"reps); publishing the backbone tree as the megatree.")
            if not self.dry_run:
                try:
                    shutil.copy(backbone_tree, merged_tree)
                except OSError as e:
                    raise RuntimeError(
                        f"Could not publish backbone tree as megatree for "
                        f"{taxon_name}: {e}") from e
                with open(conflict_report, 'w') as f:
                    json.dump([], f, indent=2, sort_keys=True)
                self._write_checkpoint(f"megatree_graft_{taxon_name}")
            else:
                logger.info(f"  [DRY RUN] Would publish backbone tree as "
                            f"megatree -> {merged_tree}")
        else:
            cmd = [sys.executable, str(self.megatree_grafter),
                   '--backbone', str(backbone_tree),
                   '--out-tree', str(merged_tree),
                   '--out-report', str(conflict_report),
                   '--min-support', str(self.conflict_min_support)]
            for args in subclade_args:
                cmd.extend(args)
            self._log_command(cmd)

            if self.dry_run:
                logger.info(f"  [DRY RUN] Would graft {len(subclade_args)} subclades "
                            f"onto backbone -> {merged_tree}")
            else:
                log_file = self.logs_dir / f"megatree_{taxon_name}.log"
                with open(log_file, 'w') as f:
                    result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT,
                                            text=True)
                if result.returncode != 0:
                    raise RuntimeError(
                        f"Megatree graft failed for {taxon_name}. Check log: {log_file}")
                logger.info(f"  ✓ Megatree written: {merged_tree}")
                logger.info(f"    Conflict report: {conflict_report}")
                self._write_checkpoint(f"megatree_graft_{taxon_name}")

        # Create the taxon DB from the backbone run (coherent HMM set for
        # ReLeaf). Marked is_backbone so the router can tell it apart from a
        # dense subclade sharing the same parent-level taxonomy (--placement).
        # all_asm_acc_metadata (if any) is written by gather_filter_asms.sh as a
        # sibling of raw_dir (assemblies_all.TMP); local genome-dir megatree runs
        # have no such file, so this is None there.
        metadata_file = raw_dir.parent / "all_asm_acc_metadata"
        if not metadata_file.exists():
            metadata_file = None
        self._create_database_entry(
            taxon_name=taxon_name, orthophyl_output=backbone_out,
            taxonomy=taxonomy,
            subclade_meta={'is_backbone': True, 'parent_taxon': taxon_name},
            taxonomy_source=taxonomy_source, qc_applied=qc_applied,
            metadata_file=metadata_file)

        self._generate_geo_figures(merged_tree, f"{taxon_name}_megatree",
                                   metadata_file=metadata_file)

    def _build_megatree_subclades_independent(
            self, taxon_name: str, raw_dir: Path, subclades: List[Dict],
            query_by_subclade: Dict[str, List[Dict]], taxonomy: str,
            backbone_dir: Path, taxonomy_source: str = 'ncbi',
            qc_applied: bool = True,
            checkm_taxon: Optional[str] = None) -> Dict[str, Dict]:
        """Default --megatree order: build each subclade's own full tree
        FIRST (independent OrthoFinder run per subclade), then pick its
        backbone reps from the result. Returns {sc_name: {tree, reps}}.
        """
        subclade_specs: Dict[str, Dict] = {}

        for entry in subclades:
            sc_name = entry['name']
            queries_here = query_by_subclade.get(sc_name, [])

            # --megatree-lazy: a subclade with no query yet is only REGISTERED
            # (built=false placeholder) rather than getting its own full tree
            # built, so an oversized taxon can be partitioned once and its
            # subclades built incrementally as queries actually route to
            # them. It still contributes a few diverse backbone reps now
            # (_register_lazy_subclade QCs it for that) -- otherwise a taxon
            # where EVERY subclade is lazy (e.g. --taxon create mode has no
            # query at all) would leave the backbone with zero genomes.
            if self.megatree_lazy and not queries_here:
                logger.info(f"\n  Registering subclade {sc_name} for lazy "
                            f"build ({entry['n_genomes']} raw genomes, no query)")
                self._register_lazy_subclade(
                    taxon_name=taxon_name, entry=entry, raw_dir=raw_dir,
                    taxonomy=taxonomy, backbone_dir=backbone_dir,
                    taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                    checkm_taxon=checkm_taxon)
                continue

            logger.info(f"\n  Building subclade {sc_name} "
                        f"({entry['n_genomes']} raw genomes, "
                        f"{len(queries_here)} query)")
            self._build_subclade(
                taxon_name=taxon_name, entry=entry, raw_dir=raw_dir,
                query_assemblies=queries_here, taxonomy=taxonomy,
                is_subclade=True,
                taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                checkm_taxon=checkm_taxon)

            # Backbone reps: diverse pick over this subclade's QC-kept genomes,
            # seeded by its queries so they anchor the backbone.
            sc_genomes = self.orthophyl_dir / "downloads" / sc_name / "genomes_to_keep"
            seed_stems = [Path(a['assembly_path']).stem for a in queries_here]
            reps_dir = self._subsample_genomes(
                f"{sc_name}_backbone", sc_genomes, self.backbone_reps,
                must_keep_stems=seed_stems)
            rep_stems = self._stage_backbone_reps(reps_dir, backbone_dir)
            sc_tree = self._locate_species_tree(
                self.orthophyl_dir / "orthophyl_runs" / sc_name)
            subclade_specs[sc_name] = {'tree': sc_tree, 'reps': rep_stems}

        return subclade_specs

    def _build_megatree_subclades_hmm_reuse(
            self, taxon_name: str, raw_dir: Path, subclades: List[Dict],
            query_by_subclade: Dict[str, List[Dict]], taxonomy: str,
            backbone_dir: Path, backbone_out: Path,
            taxonomy_source: str = 'ncbi',
            qc_applied: bool = True,
            checkm_taxon: Optional[str] = None) -> Dict[str, Dict]:
        """--megatree-hmm-reuse order: QC every subclade and pick its backbone
        reps FIRST, build the backbone tree (producing hmms_final/), THEN
        build every subclade passing --hmm-assign-dir so it shares the
        backbone's orthogroup identity instead of running its own
        independent OrthoFinder inference. Falls back to the independent
        path (with a warning) if the backbone's hmms_final/ never
        materializes -- e.g. the pooled backbone rep count ended up at or
        under --ani-shortlist, so OrthoPhyl.sh's HMM-building branch never
        engaged for it. Returns {sc_name: {tree, reps}}.
        """
        # ---- Phase A: QC every subclade, pick backbone reps, pool them ----
        # genomes_to_keep per subclade is cached here so the later build
        # phase does not re-run (expensive) CheckM2 QC.
        genomes_to_keep_by_subclade: Dict[str, Path] = {}
        buildable_entries: List[Dict] = []

        for entry in subclades:
            sc_name = entry['name']
            queries_here = query_by_subclade.get(sc_name, [])

            # Lazy subclades are QC'd + rep-picked HERE too (via
            # _register_lazy_subclade), not deferred -- only their own full
            # tree build is deferred. Must happen before Phase B's backbone
            # build below, same reasoning as the default order's fix: a
            # taxon where EVERY subclade is lazy must not leave the backbone
            # with zero input genomes.
            if self.megatree_lazy and not queries_here:
                logger.info(f"\n  Registering subclade {sc_name} for lazy "
                            f"build ({entry['n_genomes']} raw genomes, no query)")
                self._register_lazy_subclade(
                    taxon_name=taxon_name, entry=entry, raw_dir=raw_dir,
                    taxonomy=taxonomy, backbone_dir=backbone_dir,
                    taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                    checkm_taxon=checkm_taxon)
                continue
            buildable_entries.append(entry)

            member_names = self._read_members_file(entry.get('members_file'))
            if member_names:
                raw_members = [raw_dir / m for m in member_names]
            else:
                raw_members = (list(raw_dir.glob("*.fna")) +
                               list(raw_dir.glob("*.fasta")))
            subclade_dir = self.orthophyl_dir / "downloads" / sc_name
            if self._check_checkpoint(f"qc_{sc_name}") and self.resume:
                logger.info(f"  ✓ QC already complete for {sc_name} (resuming)")
                genomes_to_keep = subclade_dir / "genomes_to_keep"
            else:
                genomes_to_keep = self._qc_subclade(
                    subclade_dir, raw_members, taxon_label=sc_name,
                    query_assemblies=queries_here, checkm_taxon=checkm_taxon)
                self._write_checkpoint(f"qc_{sc_name}")
            genomes_to_keep_by_subclade[sc_name] = genomes_to_keep

            seed_stems = [Path(a['assembly_path']).stem for a in queries_here]
            reps_dir = self._subsample_genomes(
                f"{sc_name}_backbone", genomes_to_keep, self.backbone_reps,
                must_keep_stems=seed_stems)
            self._stage_backbone_reps(reps_dir, backbone_dir)

        # ---- Phase B: build the backbone FIRST (produces hmms_final/) ----
        if self._check_checkpoint(f"megatree_backbone_{taxon_name}") and self.resume:
            logger.info(f"  ✓ Backbone tree already built for {taxon_name} (resuming)")
        else:
            self._check_backbone_dir_nonempty(taxon_name, backbone_dir)
            logger.info(f"\n  Building backbone tree from "
                        f"{len(buildable_entries)} subclade rep sets "
                        f"(--megatree-hmm-reuse: backbone built first)")
            self._run_orthophyl(
                input_dir=backbone_dir, output_dir=backbone_out,
                taxon_name=f"{taxon_name}_backbone", assemblies=[])
            self._write_checkpoint(f"megatree_backbone_{taxon_name}")

        hmm_assign_dir = self._locate_backbone_hmms(backbone_out)
        if hmm_assign_dir is None and not self.dry_run:
            logger.warning(
                f"  ⚠ --megatree-hmm-reuse requested but {taxon_name}'s "
                f"backbone produced no hmms_final/ (its pooled rep count was "
                f"likely at or under --ani-shortlist, so OrthoPhyl.sh's "
                f"HMM-building branch never engaged). Falling back to "
                f"independent per-subclade builds.")

        # ---- Phase C: build every buildable (non-lazy) subclade ----
        # Lazy subclades were already QC'd + registered in Phase A above.
        subclade_specs: Dict[str, Dict] = {}
        for entry in buildable_entries:
            sc_name = entry['name']
            queries_here = query_by_subclade.get(sc_name, [])
            logger.info(f"\n  Building subclade {sc_name} "
                        f"({entry['n_genomes']} raw genomes, "
                        f"{len(queries_here)} query)"
                        + (f" using backbone HMMs" if hmm_assign_dir else ""))
            self._build_subclade(
                taxon_name=taxon_name, entry=entry, raw_dir=raw_dir,
                query_assemblies=queries_here, taxonomy=taxonomy,
                is_subclade=True, hmm_assign_dir=hmm_assign_dir,
                genomes_to_keep=genomes_to_keep_by_subclade.get(sc_name),
                skip_hmm_assign_leftover=self.megatree_hmm_reuse_skip_leftover,
                taxonomy_source=taxonomy_source, qc_applied=qc_applied,
                checkm_taxon=checkm_taxon)

            sc_tree = self._locate_species_tree(
                self.orthophyl_dir / "orthophyl_runs" / sc_name)
            # Reps were already staged into backbone_dir in Phase A; recover
            # their stems from that subclade's own rep-selection dir for the
            # graft command (same genomes, just re-read instead of re-picked).
            reps_dir = (self.orthophyl_dir / "subsample" /
                       f"{sc_name}_backbone" / "selected")
            rep_stems = []
            if not self.dry_run and reps_dir.exists():
                rep_stems = [p.stem for p in
                            (list(reps_dir.glob("*.fna")) +
                             list(reps_dir.glob("*.fasta")))]
            subclade_specs[sc_name] = {'tree': sc_tree, 'reps': rep_stems}

        return subclade_specs

    def _check_backbone_dir_nonempty(self, taxon_name: str, backbone_dir: Path) -> None:
        """Raise a clear, actionable error before handing an empty
        backbone_dir to OrthoPhyl.sh -- which would otherwise silently no-op
        on zero input genomes (no error, no tree), surfacing as a confusing
        crash two steps later at the megatree_graft.py step instead of here.
        Can legitimately happen if every subclade's QC drops all its
        members, or every subclade contributed zero backbone reps.

        Skipped during --dry-run: the subsample/stage steps that would have
        populated backbone_dir are themselves no-ops in dry-run mode (see
        _subsample_genomes/_stage_backbone_reps), so an empty dir there is
        expected, not a real failure.
        """
        if self.dry_run:
            return
        n = len(list(backbone_dir.glob("*.fna")) +
                list(backbone_dir.glob("*.fasta")))
        if n == 0:
            raise RuntimeError(
                f"Megatree backbone for {taxon_name} would be built from 0 "
                f"genomes -- every subclade's QC must have dropped all "
                f"members, or none contributed backbone reps. Check "
                f"per-subclade QC logs under logs/.")

    def _stage_backbone_reps(self, reps_dir: Path, backbone_dir: Path) -> List[str]:
        """Symlink (falling back to copy) every rep genome in reps_dir into
        backbone_dir; returns their stems. Shared by both megatree subclade-
        build orderings.
        """
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink

        rep_stems = []
        if not self.dry_run:
            for p in (list(reps_dir.glob("*.fna")) +
                      list(reps_dir.glob("*.fasta"))):
                rep_stems.append(p.stem)
                dst = backbone_dir / p.name
                if not dst.exists() and not dst.is_symlink():
                    try:
                        relative_symlink(dst, p)
                    except OSError:
                        shutil.copy(p, dst)
        return rep_stems

    @staticmethod
    def _locate_backbone_hmms(orthophyl_output: Path) -> Optional[Path]:
        """Find a completed OrthoPhyl run's hmms_final/ dir, if it exists.

        script_lib/functions.sh's ANI_ORTHOFINDER_TO_ALL_SEQS writes
        <output>/OG_alignmentsToHMM/hmms_final/*.hmm -- the same directory
        ReLeaf.sh looks for (ReLeaf.sh:86-88). Returns None if the run never
        produced one (e.g. its genome count never exceeded --ani-shortlist,
        so OrthoPhyl.sh's MASH-shortlist/HMM-building branch never engaged).
        """
        hmms_dir = orthophyl_output / "OG_alignmentsToHMM" / "hmms_final"
        if hmms_dir.is_dir() and any(hmms_dir.glob("*.hmm")):
            return hmms_dir
        return None

    @staticmethod
    def _locate_species_tree(orthophyl_output: Path) -> Path:
        """Find an OrthoPhyl run's species tree by pattern, tolerating the known
        filename variants.

        script_lib/functions.sh writes FINAL_SPECIES_TREES/iqtree.SCO_strict.CDS.tree
        while other code globs SCO_strict.CDS.iqtree.treefile; we match by pattern
        (mirroring OP_database_tool.py) so grafting is not broken by the
        ordering. Prefers IQ-TREE trees, then any .treefile/.tree/.nwk.
        """
        tree_dirs = [
            orthophyl_output / "FINAL_SPECIES_TREES",
            orthophyl_output / "phylo_current" / "SpeciesTree",
        ]
        for tree_dir in tree_dirs:
            if not tree_dir.exists():
                continue
            candidates = (list(tree_dir.glob("*iqtree*.tree*")) +
                          list(tree_dir.glob("*.treefile")) +
                          list(tree_dir.glob("*.tree")) +
                          list(tree_dir.glob("*.nwk")))
            # De-dup preserving order.
            seen = set()
            for c in candidates:
                if c not in seen and c.exists():
                    return c
                seen.add(c)
        # Fall back to the canonical path so the error message is actionable.
        return orthophyl_output / "FINAL_SPECIES_TREES" / "SCO_strict.CDS.iqtree.treefile"

    @staticmethod
    def _locate_releaf_tree(releaf_output: Path) -> Optional[Path]:
        """Find a ReLeaf run's newly-grafted tree in new_trees/.

        script_lib/functions_addem.sh writes
        new_trees/iqtree.<SCO_set>.<CDS|PROT>.addasm.treefile -- SCO_set varies
        by run (SCO_strict, SCO_3, ...), so this globs rather than hardcoding
        it. Prefers CDS over PROT, IQ-TREE over FastTree, matching the
        original (broken) candidate-list's intended preference order.
        """
        tree_dir = releaf_output / "new_trees"
        if not tree_dir.exists():
            return None
        candidates = (
            list(tree_dir.glob("*.CDS.*treefile")) +
            list(tree_dir.glob("*.PROT.*treefile")) +
            list(tree_dir.glob("*treefile")) +
            list(tree_dir.glob("*.tree")) +
            list(tree_dir.glob("*.nwk"))
        )
        seen = set()
        for c in candidates:
            if c not in seen and c.is_file():
                return c
            seen.add(c)
        return None

    def _collect_geo_query_ids(self, routing_results: Dict) -> None:
        """Populate self._geo_query_ids from a batch-mode routing result, so
        --geo highlights every routed query by default (no flag needed).

        Called right after _phase_routing() (both the live and --resume/
        checkpoint-loaded paths go through _run_batch_mode, so this always
        runs before any geo figures are generated). Covers all three routing
        outcomes -- ReLeaf, OrthoPhyl, and the lazy subclade-build batch --
        and records both assembly_id and the raw assembly_path's stem, since
        annotate_tree_by_country.py's --highlight matching (and the tree
        leaf names it's matched against) may use either form.
        """
        ids = set()
        for asm in routing_results.get('releaf_batch', []):
            ids.add(asm['assembly_id'])
            ids.add(Path(asm['assembly_path']).stem)
        for batch in routing_results.get('orthophyl_batch', {}).values():
            for asm in batch:
                ids.add(asm['assembly_id'])
                ids.add(Path(asm['assembly_path']).stem)
        for batch in routing_results.get('subclade_build_batch', {}).values():
            for asm in batch:
                ids.add(asm['assembly_id'])
                ids.add(Path(asm['assembly_path']).stem)
        self._geo_query_ids = ids

    def _generate_geo_figures(self, tree_file: Path, label: str,
                              metadata_file: Optional[Path] = None) -> None:
        """Render a country-annotated tree + world map, plus a geo-vs-patristic
        -distance scatter/density figure, for one published tree.

        Shells out to annotate_tree_by_country.py for the tree/map, then to
        geo_patristic_scatter.py for the scatter/density figure (country-
        centroid geo distance vs. patristic distance, over all genome pairs
        with a known, geocodable country -- capped/subsampled at
        --geo-scatter-max-pairs). Figure generation is
        NON-FATAL by design (see CLAUDE.md's --geo architecture note): a
        failure here is logged as a warning, not raised, so a cosmetic
        rendering problem never takes down a multi-hour pipeline run after
        the tree itself is already safely published. (A missing matplotlib
        is instead checked fatally at startup, in _validate_dependencies.)
        Requires at least one of metadata_file / self.geo_tsv -- the script
        itself enforces this, so a call with neither just fails fast here.

        Highlighting: self._geo_query_ids (batch mode's routed queries,
        default-on, empty in taxon/local-genome modes) is unioned with
        --geo-highlight (works in every mode) and written to a per-label
        file (avoids argv length limits when a batch routes many queries),
        passed to the script as --highlight.
        """
        if not self.geo:
            return
        if metadata_file is None and self.geo_tsv is None:
            logger.warning(f"  ⚠ --geo: no metadata or --geo-tsv available for "
                            f"{label}; skipping geo figures")
            return
        figures_dir = self.results_dir / "figures"
        figures_dir.mkdir(parents=True, exist_ok=True)
        cmd = [sys.executable, str(self.geo_figures_script),
               '--tree', str(tree_file),
               '--out-dir', str(figures_dir),
               '--label', label,
               '--format', self.geo_format,
               '--top-k', str(self.geo_top_k)]
        if metadata_file is not None:
            cmd.extend(['--metadata', str(metadata_file)])
        if self.geo_tsv is not None:
            cmd.extend(['--geo-tsv', str(self.geo_tsv)])

        highlight_ids = self._geo_query_ids | set(_parse_id_list(self.geo_highlight))
        if highlight_ids:
            safe_label = sanitize_path_component(label)
            highlight_file = figures_dir / f"{safe_label}_highlight_ids.txt"
            with open(highlight_file, 'w') as f:
                f.write('\n'.join(sorted(highlight_ids)) + '\n')
            cmd.extend(['--highlight', str(highlight_file),
                        '--query-top-k', str(self.geo_query_top_k)])

        self._log_command(cmd)
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would generate geo figures for {label}")
        else:
            try:
                env = dict(os.environ, QT_QPA_PLATFORM='offscreen')
                log_file = self.logs_dir / f"geo_{label}.log"
                with open(log_file, 'w') as f:
                    result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT,
                                            text=True, env=env)
                if result.returncode != 0:
                    logger.warning(f"  ⚠ --geo figure generation failed for {label} "
                                    f"(exit {result.returncode}); see {log_file}")
                else:
                    logger.info(f"  ✓ Geo figures generated for {label}: {figures_dir}")
            except OSError as e:
                logger.warning(f"  ⚠ --geo figure generation failed for {label}: {e}")

        # Companion geo-vs-patristic-distance scatter/density figure. A separate
        #   script and subprocess (not folded into annotate_tree_by_country.py's
        #   run above) so a failure in one never blocks the other, matching the
        #   non-fatal-figures design this whole method follows.
        scatter_cmd = [sys.executable, str(self.geo_scatter_script),
                       '--tree', str(tree_file),
                       '--out-dir', str(figures_dir),
                       '--label', label,
                       '--format', self.geo_format,
                       '--max-pairs', str(self.geo_scatter_max_pairs)]
        if metadata_file is not None:
            scatter_cmd.extend(['--metadata', str(metadata_file)])
        if self.geo_tsv is not None:
            scatter_cmd.extend(['--geo-tsv', str(self.geo_tsv)])

        self._log_command(scatter_cmd)
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would generate geo-vs-patristic scatter for {label}")
            return
        try:
            log_file = self.logs_dir / f"geo_scatter_{label}.log"
            with open(log_file, 'w') as f:
                result = subprocess.run(scatter_cmd, stdout=f, stderr=subprocess.STDOUT,
                                        text=True, env=dict(os.environ, QT_QPA_PLATFORM='offscreen'))
            if result.returncode != 0:
                logger.warning(f"  ⚠ --geo scatter figure generation failed for {label} "
                                f"(exit {result.returncode}); see {log_file}")
            else:
                logger.info(f"  ✓ Geo scatter figure generated for {label}: {figures_dir}")
        except OSError as e:
            logger.warning(f"  ⚠ --geo scatter figure generation failed for {label}: {e}")

    def _phase_subclade_build(self, subclade_build_batch: Dict[str, List[Dict]]):
        """Phase 3c: build lazily-registered subclades on demand, then ReLeaf.

        Each key is an unbuilt subclade (registered built=false at partition time)
        that a query has now routed to. For each we:
          1. Re-stage the subclade's raw member FASTAs (recorded source_genome_dir).
          2. QC + run OrthoPhyl on those raw members and promote the DB entry to
             built=true (force-overwriting the placeholder). The query is NOT part
             of this build -- the tree is the subclade's own genomes.
          3. ReLeaf the waiting query assemblies onto the freshly-built tree.
        A failure in one subclade is logged and skipped so others still proceed.
        """
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 3C: SUBCLADE-BUILD ROUTE (Lazy Subclades)")
        logger.info("=" * 70)
        logger.info(f"Building {len(subclade_build_batch)} unbuilt subclades on demand")

        for sc_name, queries in subclade_build_batch.items():
            logger.info(f"\n{'=' * 60}")
            logger.info(f"Subclade: {sc_name} "
                        f"({len(queries)} query assemblies waiting)")
            logger.info(f"{'=' * 60}")
            try:
                self._process_subclade_build(sc_name, queries)
            except Exception as e:
                logger.error(f"✗ Subclade build failed for {sc_name}: {e}")
                # Continue with other subclades rather than failing the whole run.
                continue

        self.pipeline_status['phases']['subclade_build'] = {
            'status': 'complete',
            'subclades_processed': len(subclade_build_batch)
        }

    def _process_subclade_build(self, sc_name: str, queries: List[Dict]):
        """Build one lazy subclade from its raw members, then ReLeaf the queries."""
        first = queries[0]
        source_genome_dir = first.get('source_genome_dir')
        if not source_genome_dir:
            raise RuntimeError(
                f"Subclade {sc_name} has no source_genome_dir recorded; cannot "
                f"locate its raw members to build. Was it registered lazily?")
        raw_dir = Path(source_genome_dir)
        if not self.dry_run and not raw_dir.exists():
            raise FileNotFoundError(
                f"Raw member directory for subclade {sc_name} not found: {raw_dir}")

        parent_taxon = first.get('parent_taxon')
        # Use the subclade's OWN recorded taxonomy (carried by the router as
        # subclade_taxonomy), not the query's -- rebuilding must not silently
        # overwrite the subclade's taxonomy with whatever a single query
        # happened to carry. Fall back to the query's taxonomy only if absent.
        taxonomy = first.get('subclade_taxonomy') or first.get('taxonomy')

        # Reconstruct the partition entry _build_subclade expects. members_file /
        # sketch_file point at the in-DB copies written at lazy registration.
        entry = {
            'name': sc_name,
            'subclade_id': first.get('subclade_id'),
            'members_file': first.get('members_file'),
            'sketch_file': first.get('sketch_file'),
        }

        # ---- Build the subclade tree from ITS OWN genomes (no query genomes). ----
        # force=True promotes the built=false placeholder DB to a real built entry.
        logger.info(f"\n  Building subclade {sc_name} from raw members in {raw_dir}")
        self._build_subclade(
            taxon_name=parent_taxon or sc_name,
            entry=entry,
            raw_dir=raw_dir,
            query_assemblies=[],
            taxonomy=taxonomy,
            is_subclade=True,
            force=True)

        # ---- ReLeaf the waiting queries onto the freshly-built subclade. ----
        db_dir = Path(first['database_dir'])
        tree_method = first.get('tree_method', 'iqtree')
        tree_data = first.get('tree_data', 'CDS')

        input_dir = self.releaf_dir / sc_name / "input_genomes"
        if not self.dry_run:
            input_dir.mkdir(parents=True, exist_ok=True)
            for asm in queries:
                src = Path(asm['assembly_path'])
                dst = input_dir / f"{asm['assembly_id']}.fna"
                if not dst.exists():
                    shutil.copy(src, dst)
                logger.info(f"  Prepared query for ReLeaf: {asm['assembly_id']}")

        logger.info(f"\n  ReLeaf {len(queries)} query assemblies onto {sc_name}")
        self._run_releaf(
            database_dir=db_dir,
            input_genomes=input_dir,
            output_dir=self.releaf_dir / sc_name,
            tree_method=tree_method,
            tree_data=tree_data,
            database_name=sc_name,
            n_assemblies=len(queries))

    def _build_subclade(self, taxon_name: str, entry: Dict, raw_dir: Path,
                        query_assemblies: List[Dict], taxonomy: str,
                        is_subclade: bool, force: bool = False,
                        hmm_assign_dir: Optional[Path] = None,
                        genomes_to_keep: Optional[Path] = None,
                        skip_hmm_assign_leftover: bool = False,
                        taxonomy_source: str = 'ncbi',
                        qc_applied: bool = True,
                        checkm_taxon: Optional[str] = None):
        """QC one subclade's raw members, run OrthoPhyl, and create its DB entry.

        For the unpartitioned case (is_subclade=False) sc_name == taxon_name and
        the whole raw set is the member list. CheckM2 QC runs HERE (deferred from
        partition time), only on this subclade's members -- UNLESS the caller
        already QC'd it and passes the result as `genomes_to_keep` (the
        --megatree-hmm-reuse path QCs every subclade upfront to pick backbone
        reps before any subclade is built, so this skips a redundant,
        expensive CheckM2 re-run).

        force=True overwrites an existing DB dir for this subclade (e.g. when
        rebuilding), rather than aborting on FileExistsError.

        hmm_assign_dir/skip_hmm_assign_leftover (optional): threaded straight
        into _run_orthophyl -- see its docstring. Used by the opt-in
        --megatree-hmm-reuse path to give every subclade the megatree
        backbone's orthogroup HMMs.

        taxonomy_source/qc_applied (default 'ncbi'/True): provenance flags
        passed straight through to _create_database_entry. The --genome-dir
        local megatree path passes 'user_supplied'/True.

        checkm_taxon (optional): forwarded to _qc_subclade -- see its
        docstring. Unused when genomes_to_keep is already provided (QC
        already ran elsewhere with this same value).
        """
        sc_name = entry['name']
        sc_id = entry.get('subclade_id')
        subclade_dir = self.orthophyl_dir / "downloads" / sc_name

        # Determine this subclade's raw member paths.
        member_names = self._read_members_file(entry.get('members_file'))
        if member_names:
            raw_members = [raw_dir / m for m in member_names]
        else:
            # Unpartitioned: everything in raw_dir.
            raw_members = list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))

        ckey = sc_name  # checkpoint key component (already suffixed for subclades)

        # ---- QC ----
        if genomes_to_keep is not None:
            logger.info(f"  ✓ Using caller-provided QC result for {sc_name}")
            self._write_checkpoint(f"qc_{ckey}")
        elif self._check_checkpoint(f"qc_{ckey}") and self.resume:
            logger.info(f"  ✓ QC already complete for {sc_name} (resuming)")
            genomes_to_keep = subclade_dir / "genomes_to_keep"
        else:
            genomes_to_keep = self._qc_subclade(
                subclade_dir, raw_members, taxon_label=sc_name,
                query_assemblies=query_assemblies, checkm_taxon=checkm_taxon)
            self._write_checkpoint(f"qc_{ckey}")

        # Ensure query genomes present (fallback, e.g. --skip-download / dry-run).
        if not self.dry_run:
            if not genomes_to_keep.exists():
                genomes_to_keep.mkdir(parents=True, exist_ok=True)
            for asm in query_assemblies:
                src = Path(asm['assembly_path'])
                normalized = genomes_to_keep / (src.stem + ".fna")
                dst = genomes_to_keep / src.name
                if normalized.exists() or dst.exists():
                    continue
                shutil.copy(src, normalized)
                logger.info(f"    Added (no QC): {asm['assembly_id']}")

            # Post-QC floor: OrthoPhyl needs >=4 genomes for SCO analysis.
            n_kept = len(list(genomes_to_keep.glob("*.fna")) +
                         list(genomes_to_keep.glob("*.fasta")))
            logger.info(f"  Genomes passing QC for {sc_name}: {n_kept}")
            if n_kept < 4:
                raise RuntimeError(
                    f"Subclade {sc_name} has only {n_kept} genomes after QC "
                    f"(< 4 required for OrthoPhyl). Raw member count was "
                    f"{len(raw_members)}; QC dropped too many. Consider raising "
                    f"--max-tree-genomes or relaxing QC.")

        # ---- OrthoPhyl ----
        orthophyl_output = self.orthophyl_dir / "orthophyl_runs" / sc_name
        if self._check_checkpoint(f"orthophyl_{ckey}") and self.resume:
            logger.info(f"  ✓ OrthoPhyl already complete for {sc_name} (resuming)")
        else:
            self._run_orthophyl(
                input_dir=genomes_to_keep,
                output_dir=orthophyl_output,
                taxon_name=sc_name,
                assemblies=query_assemblies,
                hmm_assign_dir=hmm_assign_dir,
                skip_hmm_assign_leftover=skip_hmm_assign_leftover)
            self._write_checkpoint(f"orthophyl_{ckey}")

        # ---- Database entry ----
        subclade_meta = None
        if is_subclade:
            subclade_meta = {
                'is_subclade': True,
                'parent_taxon': taxon_name,
                'subclade_id': sc_id,
                'sketch_file': entry.get('sketch_file'),
                'members_file': entry.get('members_file'),
                'source_genome_dir': str(raw_dir),
                'built': True,
            }
        if (self._check_checkpoint(f"database_{ckey}") and self.resume
                and self._is_subclade_db_built(sc_name)):
            logger.info(f"  ✓ Database already created for {sc_name} (resuming)")
        else:
            # all_asm_acc_metadata (if any) is a sibling of raw_dir
            # (assemblies_all.TMP); absent for local genome-dir subclades.
            metadata_file = raw_dir.parent / "all_asm_acc_metadata"
            if not metadata_file.exists():
                metadata_file = None
            self._create_database_entry(
                taxon_name=sc_name,
                orthophyl_output=orthophyl_output,
                taxonomy=taxonomy,
                subclade_meta=subclade_meta,
                force=force,
                taxonomy_source=taxonomy_source,
                qc_applied=qc_applied,
                metadata_file=metadata_file)
            self._write_checkpoint(f"database_{ckey}")

    def _is_subclade_db_built(self, sc_name: str) -> bool:
        """True if <sc_name>_db's on-disk config already has built=true.

        Belt-and-suspenders alongside the database_<ckey>/register_<ckey>
        checkpoint-key split: even with separate keys, --resume must never
        treat a built=false placeholder as a finished build, so the
        checkpoint skip in _build_subclade additionally requires this.
        """
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import find_database_dir
        db_dir = find_database_dir(self.database_dir, sc_name)
        if db_dir is None:
            return False
        config_file = db_dir / "database_config.json"
        try:
            with open(config_file) as f:
                return bool(json.load(f).get("built", False))
        except (json.JSONDecodeError, OSError):
            return False

    def _register_lazy_subclade(self, taxon_name: str, entry: Dict,
                                raw_dir: Path, taxonomy: str,
                                backbone_dir: Path,
                                taxonomy_source: str = 'ncbi',
                                qc_applied: bool = True,
                                checkm_taxon: Optional[str] = None) -> List[str]:
        """Register a subclade as built=false (no full tree) via the DB creator.

        Still QCs this subclade and stages a few diverse backbone reps into
        backbone_dir -- without this, a taxon where EVERY subclade is lazy
        (e.g. --taxon create mode has no query at all, so every subclade's
        `queries_here` is empty) would leave the backbone with zero input
        genomes, which previously surfaced as a confusing crash two steps
        later in megatree_graft.py rather than here. Only the subclade's own
        FULL tree build is deferred -- that happens later via
        _process_subclade_build when a query actually routes here.

        Records its raw member list + sketch + source_genome_dir so that
        later on-demand build can QC + build it from scratch (independently
        of the lightweight QC done here for backbone-rep selection). Uses its
        OWN register_<sc_name> checkpoint key, distinct from _build_subclade's
        database_<sc_name> key -- otherwise an on-demand build later would see
        that key already set (from registration) and skip promoting the
        built=false placeholder to a real built=true entry.

        Returns the stems of the backbone reps it contributed (possibly
        empty, if this subclade's QC drops every member -- a single bad
        subclade must not abort the whole taxon).

        taxonomy_source/qc_applied (default 'ncbi'/True): provenance flags
        recorded on the built=false placeholder DB (and inherited by the
        later on-demand build, since that promotes this same DB entry rather
        than creating a new one). The --genome-dir local megatree path
        passes 'user_supplied'/True.

        checkm_taxon (optional): forwarded to _qc_subclade -- see its
        docstring.
        """
        sc_name = entry['name']
        sc_id = entry.get('subclade_id')
        ckey = sc_name

        # ---- Lightweight QC + backbone-rep pick (new; no full tree built) ----
        member_names = self._read_members_file(entry.get('members_file'))
        if member_names:
            raw_members = [raw_dir / m for m in member_names]
        else:
            raw_members = (list(raw_dir.glob("*.fna")) +
                           list(raw_dir.glob("*.fasta")))
        subclade_dir = self.orthophyl_dir / "downloads" / sc_name
        if self._check_checkpoint(f"qc_{sc_name}") and self.resume:
            logger.info(f"  ✓ QC already complete for {sc_name} (resuming)")
            genomes_to_keep = subclade_dir / "genomes_to_keep"
        else:
            # _qc_subclade (via _download_genomes) raises RuntimeError when
            # CheckM2 drops every raw member -- that's a hard abort for a
            # normal full-taxon download, but here it's one lazy subclade
            # among many, and the docstring above promises a single bad one
            # must not abort the whole taxon. Treat it as n_kept == 0 below
            # instead of propagating.
            try:
                genomes_to_keep = self._qc_subclade(
                    subclade_dir, raw_members, taxon_label=sc_name,
                    query_assemblies=[], checkm_taxon=checkm_taxon)
                self._write_checkpoint(f"qc_{sc_name}")
            except RuntimeError as e:
                logger.warning(
                    f"  ⚠ QC failed for lazy subclade {sc_name}: {e}")
                genomes_to_keep = subclade_dir / "genomes_to_keep"

        n_kept = 0
        if not self.dry_run and genomes_to_keep.exists():
            n_kept = len(list(genomes_to_keep.glob("*.fna")) +
                        list(genomes_to_keep.glob("*.fasta")))
        rep_stems: List[str] = []
        if self.dry_run or n_kept > 0:
            reps_dir = self._subsample_genomes(
                f"{sc_name}_backbone", genomes_to_keep, self.backbone_reps)
            rep_stems = self._stage_backbone_reps(reps_dir, backbone_dir)
        else:
            logger.warning(
                f"  ⚠ Lazy subclade {sc_name}: QC dropped all "
                f"{len(raw_members)} raw member(s); contributing no "
                f"backbone reps for it.")

        if self._check_checkpoint(f"register_{ckey}") and self.resume:
            logger.info(f"  ✓ Lazy subclade already registered for {sc_name} (resuming)")
            return rep_stems

        cmd = [
            sys.executable, str(self.database_creator),
            '--single-clade', sc_name, taxonomy, str(raw_dir),
            '--output-dir', str(self.database_dir),
            '--is-subclade',
            '--parent-taxon', taxon_name,
            '--register-only',
            '--n-genomes', str(entry.get('n_genomes', 0)),
            '--source-genome-dir', str(raw_dir),
            '--taxonomy-source', taxonomy_source,
        ]
        if not qc_applied:
            cmd.append('--qc-not-applied')
        if sc_id is not None:
            cmd.extend(['--subclade-id', str(sc_id)])
        if entry.get('sketch_file'):
            cmd.extend(['--sketch-file', str(entry['sketch_file'])])
        if entry.get('members_file'):
            cmd.extend(['--members-file', str(entry['members_file'])])

        self._log_command(cmd)
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would register lazy subclade {sc_name}")
            return rep_stems

        log_file = self.logs_dir / f"database_{sc_name}.log"
        with open(log_file, 'w') as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
        if result.returncode != 0:
            raise RuntimeError(
                f"Lazy registration failed for {sc_name}. Check log: {log_file}")
        logger.info(f"  ✓ Registered lazy subclade: {sc_name}_db (built=false)")
        self._write_checkpoint(f"register_{ckey}")
        return rep_stems

    def _download_genomes(self, taxon_name: str, output_dir: Path,
                          query_assemblies: Optional[List[Dict]] = None,
                          download_only: bool = False, qc_only: bool = False,
                          checkm_taxon: Optional[str] = None):
        """Run gather_filter_asms.sh to download and/or QC-filter genomes.

        query_assemblies, if given, are the user's input assemblies; their FASTA
        paths are passed via --query-genomes so they are QC-filtered alongside the
        downloads instead of bypassing QC.

        Modes (mutually exclusive; default runs the full download+QC pipeline as
        before, byte-identical to prior behaviour):
          download_only : run only the NCBI download + staging steps, stopping
                          before CheckM2 QC. Raw genomes land at
                          <output_dir>/assemblies_all.TMP/*.fna. No genomes_to_keep/
                          or stats table is produced, so those checks are skipped.
          qc_only       : skip the download; assume <output_dir>/assemblies_all.TMP/
                          already holds the raw member FASTAs (the wrapper staged
                          them). Runs only CheckM2 QC + filtering -> genomes_to_keep/.

        checkm_taxon : this build's own "rank:Name;rank:Name" candidate list
                      (see _checkm_taxon_candidates), passed as --checkm-taxon
                      only when self.checkm_marker_set == 'taxon'. Unlike
                      checkm_marker_set/checkm_reps/checkm_taxon_min_genomes
                      (constructor-level, apply to every build), this is
                      computed per call site because it depends on each
                      build's own taxon/taxonomy -- None here just means "no
                      candidates resolved", which the gather script treats
                      the same as --checkm-taxon unset (fall back to auto).
        """
        if download_only and qc_only:
            raise ValueError("download_only and qc_only are mutually exclusive")

        if not self.gather_script:
            logger.warning(f"  No gather script provided, skipping download for {taxon_name}")
            logger.warning(f"  Please manually download genomes to: {output_dir}/genomes_to_keep/")
            return

        output_dir.mkdir(parents=True, exist_ok=True)

        cmd = [
            str(self.gather_script),
            taxon_name,
            str(output_dir),
            str(self.threads)
        ]

        if download_only:
            cmd.append('--download-only')
        elif qc_only:
            cmd.append('--qc-only')

        # --ror-lookup only matters when the download phase runs (full or
        #   download_only) -- annotate_geo_provenance executes there, not in
        #   qc_only mode.
        if self.geo_ror and not qc_only:
            cmd.append('--ror-lookup')
            logger.info(f"  ROR lookup enabled for geo-provenance annotation")

        # QC-time flags only matter when QC runs (full or qc_only). In
        # download_only mode CheckM2 never runs, so skip them.
        qc_runs = not download_only
        if qc_runs:
            if self.use_bbmap:
                cmd.append('--use-bbmap')
                logger.info(f"  Using bbmap statswrapper instead of CheckM2")
            else:
                if self.qc_tool:
                    cmd.extend(['--qc-tool', self.qc_tool])
                    logger.info(f"  QC tool: {self.qc_tool} (override)")
                if self.low_ram:
                    cmd.append('--lowmem')
                    logger.info(f"  Using CheckM2 --lowmem option (low RAM mode, "
                                f"no effect under --qc-tool checkm1)")
                # CheckM2's internal DIAMOND call needs its own thread budget --
                #   DIAMOND's memory scales heavily with thread count, separately
                #   from --lowmem's block-size reduction, so the general pipeline
                #   --threads value (tuned for Prodigal/OrthoFinder/etc.) can
                #   overcommit RAM here even with --lowmem on. Default: let
                #   gather_filter_asms.sh auto-size it from available RAM. CheckM1
                #   reuses the same override for its own -t.
                if self.checkm_threads:
                    cmd.extend(['--checkm-threads', str(self.checkm_threads)])
                    logger.info(f"  CheckM threads: {self.checkm_threads} (override)")
                # CheckM1-only: --gplace_max_memory is a soft hint, not an
                #   enforced cap (empirically ~2-3x overshoot) -- default lets
                #   gather_filter_asms.sh auto-size it from available RAM.
                if self.gplace_max_memory:
                    cmd.extend(['--gplace-max-memory', self.gplace_max_memory])
                    logger.info(f"  CheckM1 --gplace_max_memory: {self.gplace_max_memory} (override)")
                # CheckM1-only marker-set selection mode -- see
                #   _checkm_taxon_candidates/__init__ comment. checkm_taxon
                #   (per-call) only matters, and is only sent, in taxon mode.
                if self.checkm_marker_set:
                    cmd.extend(['--checkm-marker-set', self.checkm_marker_set])
                    logger.info(f"  CheckM1 marker-set mode: {self.checkm_marker_set}")
                if self.checkm_reps:
                    cmd.extend(['--checkm-reps', str(self.checkm_reps)])
                    logger.info(f"  CheckM1 reps: {self.checkm_reps} (override)")
                if self.checkm_taxon_min_genomes:
                    cmd.extend(['--checkm-taxon-min-genomes', str(self.checkm_taxon_min_genomes)])
                    logger.info(f"  CheckM1 taxon-mode min-genomes floor: "
                                f"{self.checkm_taxon_min_genomes} (override)")
                if self.checkm_marker_set == 'taxon' and checkm_taxon:
                    cmd.extend(['--checkm-taxon', checkm_taxon])
                    logger.info(f"  CheckM1 taxon candidates: {checkm_taxon}")

            # Genome-retention controls. Pass the raw --must-keep value straight
            #   through -- the gather script resolves list-vs-file itself.
            if self.must_keep:
                cmd.extend(['--must-keep', self.must_keep])
                logger.info(f"  Enforcing must-keep genomes: {self.must_keep}")
            if self.keep_failing_query:
                cmd.append('--keep-failing-query')
                logger.info(f"  Query genomes failing QC will be kept with a warning")

        # --query-genomes is needed by BOTH phases: download_only stages the query
        # as a raw leaf (so partitioning sees it); qc_only QCs it. In full mode it
        # does both. Only omit for a qc_only call with no queries in this subclade.
        if query_assemblies:
            query_paths = ','.join(str(Path(a['assembly_path'])) for a in query_assemblies)
            cmd.extend(['--query-genomes', query_paths])
            logger.info(f"  Including {len(query_assemblies)} query genome(s)")

        mode_label = ("download-only" if download_only else
                      "qc-only" if qc_only else "download+QC")
        logger.info(f"  Running gather ({mode_label}) for {taxon_name}...")
        self._log_command(cmd)
        logger.info(f"    Output: {output_dir}")

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would run gather ({mode_label}) for {taxon_name}")
            return

        log_file = self.logs_dir / f"download_{taxon_name}.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(
                    cmd,
                    stderr=f,
                    text=True
                )
            elif self.verbose >= 2:
                result = subprocess.run(
                    cmd,
                    text=True
                )
            else:
                result = subprocess.run(
                    cmd,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    text=True
                )

        if result.returncode != 0:
            raise RuntimeError(f"Genome download failed for {taxon_name}. Check log: {log_file}")

        if download_only:
            # No QC ran: verify only that raw genomes were materialized.
            raw_dir = output_dir / "assemblies_all.TMP"
            raw_files = list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
            if not raw_files:
                raise RuntimeError(
                    f"Download-only completed but no raw genomes found in {raw_dir}\n"
                    f"This could mean no genomes are available for taxon '{taxon_name}',\n"
                    f"or an incorrect taxon name. Check log: {log_file}"
                )
            logger.info(f"  ✓ Downloaded {len(raw_files)} raw genomes (pre-QC)")
            return

        # QC ran (full or qc_only): validate the stats table and genomes_to_keep/.
        # Defense-in-depth: verify the QC stats table was actually populated.
        # If CheckM crashes (e.g. OOM, either engine), gather_filter_asms.sh can
        # leave assemblies_all.stats.txt as a header-only file, which causes the
        # stats filter to match nothing and pass EVERY raw assembly through
        # unfiltered. The bash script now aborts in that case, but we
        # double-check here so a regression can never silently feed unfiltered
        # genomes into OrthoPhyl.
        if not self.use_bbmap:
            stats_file = output_dir / "assemblies_all.stats.txt"
            if not stats_file.exists():
                raise RuntimeError(
                    f"QC stats file not found after download: {stats_file}\n"
                    f"CheckM may have failed (possibly out of memory).\n"
                    f"Check log: {log_file}"
                )
            with open(stats_file) as sf:
                n_stats_rows = sum(1 for _ in sf) - 1  # subtract header
            if n_stats_rows <= 0:
                raise RuntimeError(
                    f"QC stats file contains no per-assembly rows: {stats_file}\n"
                    f"This usually means CheckM crashed (e.g. out of memory) and no\n"
                    f"quality filtering was applied. Refusing to proceed with unfiltered\n"
                    f"assemblies.\n"
                    f"Fix: re-run with --low-ram (CheckM2 --lowmem), a lower\n"
                    f"--gplace-max-memory (CheckM1), --qc-tool to switch engines, or\n"
                    f"--use-bbmap, or allocate more memory.\n"
                    f"Check log: {log_file}"
                )

        # Verify download success
        genomes_to_keep = output_dir / "genomes_to_keep"
        if not genomes_to_keep.exists():
            raise FileNotFoundError(
                f"Download appeared to succeed but expected directory not found: {genomes_to_keep}\n"
                f"Check log: {log_file}"
            )

        # Count downloaded genomes
        genome_files = list(genomes_to_keep.glob("*.fna")) + list(genomes_to_keep.glob("*.fasta"))
        n_genomes = len(genome_files)

        if n_genomes == 0:
            raise RuntimeError(
                f"Download completed but no genomes found in {genomes_to_keep}\n"
                f"This could mean:\n"
                f"  - No genomes available for taxon '{taxon_name}' in NCBI\n"
                f"  - All genomes filtered out due to quality thresholds\n"
                f"  - Incorrect taxon name\n"
                f"Check log: {log_file}"
            )

        logger.info(f"  ✓ Downloaded and filtered {n_genomes} genomes")

        # Write success marker for this download
        success_file = output_dir / ".download_complete"
        with open(success_file, 'w') as f:
            f.write(f"Download completed: {datetime.now().isoformat()}\n")
            f.write(f"Taxon: {taxon_name}\n")
            f.write(f"Genomes: {n_genomes}\n")

    # ------------------------------------------------------------------ #
    # Subclade partitioning helpers (pre-QC MASH partition, used by --megatree)
    # ------------------------------------------------------------------ #

    def _download_raw(self, taxon_name: str, output_dir: Path,
                      query_assemblies: Optional[List[Dict]] = None) -> Path:
        """Download the RAW genome set (no QC) via gather --download-only.

        Returns the directory holding the raw FASTAs (<output_dir>/assemblies_all.TMP).
        Query genomes are staged into it as leaves so partitioning can see them.
        """
        self._download_genomes(taxon_name, output_dir,
                               query_assemblies=query_assemblies, download_only=True)
        return output_dir / "assemblies_all.TMP"

    def _download_viral_genomes(self, taxon_name: str, output_dir: Path) -> Tuple[Path, Path]:
        """Download NCBI's existing CDS+protein annotations for a viral taxon.

        Unlike _download_raw/_download_genomes (built around gather_filter_asms.sh's
        GC[AF] assembly accessions + CheckM2), viral taxa have no raw-assembly
        QC path at all -- utils/gather_viral_annots.py pulls NCBI's own
        annotations via `datasets ... genome taxon ... --annotated` (the
        Assembly DB, same resource bacterial genomes use -- NOT the NCBI
        Virus `virus genome taxon` nucleotide-record endpoint, which returns
        every submitted sequence including partial/single-gene surveillance
        records) and writes one <accession>.fna/<accession>.faa pair per
        real GC[AF] assembly. Returns (nucl_dir, prot_dir), fed straight
        into _run_orthophyl's annotation_dirs (OrthoPhyl.sh's -a), bypassing
        Prodigal/VADR/VIGOR4.

        max_tree_genomes (not max_total_genomes) is passed as the pre-download
        genome-count guardrail, consistent with the ceiling _run_taxon_create_
        mode_viral checks after download to decide whether to diverse-subsample
        (see _stage_selected_viral_prots); checking it before downloading avoids
        pulling a grossly oversized package only to subsample it afterward.
        """
        if not self.viral_gather_script.exists():
            raise RuntimeError(
                f"Viral annotation download script not found: "
                f"{self.viral_gather_script}")

        output_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable, str(self.viral_gather_script), taxon_name,
            '--out-dir', str(output_dir),
            '--max-total-genomes', str(self.max_tree_genomes),
        ]
        self._log_command(cmd)

        nucl_dir = output_dir / "annots_nucls"
        prot_dir = output_dir / "annots_prots"

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would download viral annotations for {taxon_name}")
            return nucl_dir, prot_dir

        log_file = self.logs_dir / f"viral_download_{taxon_name}.log"
        result = subprocess.run(cmd, capture_output=True, text=True)
        with open(log_file, 'w') as f:
            f.write(result.stdout)
            f.write(result.stderr)

        if result.returncode != 0:
            raise RuntimeError(
                f"Viral annotation download failed for {taxon_name}. "
                f"Check log: {log_file}")

        if not nucl_dir.exists() or not any(nucl_dir.glob("*.fna")):
            raise RuntimeError(
                f"Viral annotation download completed but no genomes found "
                f"in {nucl_dir}\nCheck log: {log_file}")

        n_genomes = len(list(nucl_dir.glob("*.fna")))
        logger.info(f"  ✓ Downloaded viral annotations for {n_genomes} genomes")
        return nucl_dir, prot_dir

    def _stage_selected_viral_prots(self, selected_nucl_dir: Path, prot_dir: Path) -> Path:
        """Symlink each subsampled genome's matching .faa into a sibling dir.

        _subsample_genomes (MASH greedy max-min) only sketches/selects from
        the CDS .fna set; a viral annotation_dirs pair also carries a
        parallel per-genome .faa dir that must track the SAME selection by
        stem, or OrthoPhyl.sh's -a nucl,prot pairing (matched by filename
        stem) would see a nucl/prot mismatch.

        Writes into selected_nucl_dir's sibling "selected_prots/" (mirroring
        _subsample_genomes' own "selected/" naming under the same subsample
        dir), so both live under the one _subsample_genomes call's output.
        """
        selected_prots_dir = selected_nucl_dir.parent / "selected_prots"
        selected_prots_dir.mkdir(parents=True, exist_ok=True)

        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink

        missing = []
        for fna in (list(selected_nucl_dir.glob("*.fna")) +
                    list(selected_nucl_dir.glob("*.fasta"))):
            faa = prot_dir / f"{fna.stem}.faa"
            dst = selected_prots_dir / faa.name
            if dst.exists() or dst.is_symlink():
                continue
            if not faa.exists():
                missing.append(faa.name)
                continue
            try:
                relative_symlink(dst, faa)
            except OSError:
                shutil.copy(faa, dst)

        if missing:
            logger.warning(f"    Subsample selection missing {len(missing)} "
                           f"protein file(s): {', '.join(missing[:5])}"
                           f"{'...' if len(missing) > 5 else ''}")

        return selected_prots_dir

    def _qc_subclade(self, subclade_dir: Path, raw_member_paths: List[Path],
                     taxon_label: str,
                     query_assemblies: Optional[List[Dict]] = None,
                     checkm_taxon: Optional[str] = None) -> Path:
        """QC one subclade's raw members via gather --qc-only.

        Stages the given raw member FASTAs into <subclade_dir>/assemblies_all.TMP/
        (symlinks, falling back to copies), then runs CheckM2 QC + filtering.
        Returns <subclade_dir>/genomes_to_keep.

        checkm_taxon (optional): forwarded to _download_genomes -- see its
        docstring. Megatree subclades pass the PARENT taxon's own candidates
        (computed once by the caller), not ones re-derived from the
        subclade's synthetic label, since the whole lineage point of taxon
        mode is a real NCBI/GTDB taxonomy, which a subclade label isn't.
        """
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink

        raw_tmp = subclade_dir / "assemblies_all.TMP"
        raw_tmp.mkdir(parents=True, exist_ok=True)

        if not self.dry_run:
            for src in raw_member_paths:
                src = Path(src)
                dst = raw_tmp / src.name
                if dst.exists() or dst.is_symlink():
                    continue
                try:
                    relative_symlink(dst, src)
                except OSError:
                    shutil.copy(src, dst)

        self._download_genomes(taxon_label, subclade_dir,
                               query_assemblies=query_assemblies, qc_only=True,
                               checkm_taxon=checkm_taxon)
        return subclade_dir / "genomes_to_keep"

    def _must_keep_stems(self) -> List[str]:
        """Parse self.must_keep (comma-sep accession list OR file path) to stems.

        Returns [] when unset. Accessions are returned as-is; the subsampler
        matches them against member basenames by stem, so extensions don't matter.
        """
        return _parse_id_list(self.must_keep)

    def _stage_local_genomes(self, dest: Path) -> Path:
        """Normalize every FASTA in self.genome_dir into <dest>/<stem>.fna.

        Mirrors gather_filter_asms.sh's stage_query_genomes normalization (the
        QC/OrthoPhyl halves only ever glob "*.fna"), so any mix of
        .fna/.fa/.fasta (optionally .gz) is accepted without silently dropping
        files. Originals in self.genome_dir are never modified: gzip files are
        decompressed into dest, plain files are symlinked (falling back to a
        copy) so OrthoPhyl.sh's in-place contig-name sed never touches the
        user's source directory.

        Raises ValueError if two source files normalize to the same stem
        (e.g. "foo.fna" and "foo.fasta" both present) -- silently picking one
        would drop a genome without any indication to the user.
        """
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink

        dest.mkdir(parents=True, exist_ok=True)
        by_stem: Dict[str, Path] = {}
        for ext in self._GENOME_EXTENSIONS:
            for src in sorted(self.genome_dir.glob(f"*{ext}")):
                stem = src.name[:-len(ext)]
                if stem in by_stem:
                    raise ValueError(
                        f"--genome-dir has two files that normalize to the same "
                        f"stem '{stem}': {by_stem[stem].name} and {src.name}. "
                        f"Rename one so each genome has a unique stem.")
                by_stem[stem] = src

        for stem, src in by_stem.items():
            dst = dest / f"{stem}.fna"
            if dst.exists() or dst.is_symlink():
                continue
            if src.name.endswith('.gz'):
                with gzip.open(src, 'rb') as fin, open(dst, 'wb') as fout:
                    shutil.copyfileobj(fin, fout)
            else:
                try:
                    relative_symlink(dst, src)
                except OSError:
                    shutil.copy(src, dst)

        logger.info(f"  Staged {len(by_stem)} genome(s) from {self.genome_dir} -> {dest}")
        return dest

    def _subsample_genomes(self, taxon_name: str, raw_dir: Path,
                           target: int,
                           must_keep_stems: Optional[List[str]] = None) -> Path:
        """Diverse-subsample an oversized raw set to `target` genomes; return a dir.

        Runs python_scripts/subsample_genomes.py (MASH greedy max-min -- linear
        sketch, no O(n^2) matrix) on the raw FASTAs, then stages the selected
        members into <orthophyl_dir>/subsample/<taxon>/selected/ (symlinks, falling
        back to copies). Returns that directory so the caller's single-tree
        _build_subclade path can consume it exactly like a raw download dir.

        must_keep_stems seed the greedy pick so query/must-keep genomes are always
        retained. Guarded by a `subsample_<taxon>` checkpoint for --resume.
        """
        sub_dir = self.orthophyl_dir / "subsample" / taxon_name
        sub_dir.mkdir(parents=True, exist_ok=True)
        selected_dir = sub_dir / "selected"
        manifest_path = sub_dir / "subsample_manifest.json"

        # Resume: re-mashing risks a different pick, so reuse the manifest.
        if self.resume and manifest_path.exists() and selected_dir.exists():
            logger.info(f"  ✓ Subsample already complete (resuming): {manifest_path}")
            return selected_dir

        cmd = [
            sys.executable, str(self.subsampler),
            '--genome-dir', str(raw_dir),
            '--out-dir', str(sub_dir),
            '--n', str(target),
            '--threads', str(self.threads),
        ]
        for stem in (must_keep_stems or []):
            cmd.extend(['--must-keep', stem])

        self._log_command(cmd)
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would subsample {taxon_name} to {target} genomes")
            selected_dir.mkdir(parents=True, exist_ok=True)
            return selected_dir

        log_file = self.logs_dir / f"subsample_{taxon_name}.log"
        with open(log_file, 'w') as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
        if result.returncode != 0:
            raise RuntimeError(
                f"Subsampling failed for {taxon_name}. Check log: {log_file}")

        with open(manifest_path) as f:
            manifest = json.load(f)

        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink

        # Stage the selected members into selected/ (symlink, copy fallback).
        selected_dir.mkdir(parents=True, exist_ok=True)
        for name in manifest.get('members', []):
            src = raw_dir / name
            dst = selected_dir / name
            if dst.exists() or dst.is_symlink():
                continue
            if not src.exists():
                logger.warning(f"    Subsample member missing from raw dir: {name}")
                continue
            try:
                relative_symlink(dst, src)
            except OSError:
                shutil.copy(src, dst)

        logger.info(f"  Subsampled {taxon_name}: {manifest.get('n_selected')} of "
                    f"{manifest.get('n_total')} genomes selected (target {target})")
        return selected_dir

    def _enforce_total_genome_ceiling(self, taxon_name: str, raw_count: int):
        """Refuse to partition an over-large raw set (guardrail).

        The partitioner's condensed MASH-distance array (subclade_partition.py
        keeps it condensed, never dense -- see condensed_index there) is O(n^2)
        in BOTH time and memory -- measured ~8 hours wall-clock and ~22 GB RAM
        at n=75k (12 threads). Past this ceiling `mash triangle` either runs for
        hours or OOM-kills the node. Rather than fail opaquely mid-run, stop
        here with actionable guidance.

        This is a hard stop until one of the large-taxon strategies (--subsample
        to build one tree from a diverse subset, or --megatree to build per-
        subclade trees and merge) is selected. Both will route around this check
        with their own bounded handling.
        """
        if raw_count <= self.max_total_genomes:
            return
        condensed_gb = (raw_count * (raw_count - 1) / 2 * 8) / 1e9
        raise RuntimeError(
            f"Taxon '{taxon_name}' has {raw_count} raw genomes, exceeding the "
            f"--max-total-genomes ceiling of {self.max_total_genomes}.\n"
            f"Partitioning builds an all-vs-all MASH distance matrix that grows "
            f"as O(n^2) in memory (~{condensed_gb:.1f} GB at this size, condensed "
            f"form) and would likely exhaust RAM -- it also grows as O(n^2) in "
            f"TIME (mash triangle), independent of memory.\n"
            f"Options:\n"
            f"  - Choose a more specific taxon/rank so fewer genomes are pulled.\n"
            f"  - Raise --max-total-genomes if you have the memory (and time) for "
            f"an {raw_count}x{raw_count} matrix.\n"
            f"  - Use a large-taxon strategy (--subsample / --megatree) once "
            f"available.")

    def _partition_genomes(self, taxon_name: str, raw_genome_dir: Path,
                           query_assemblies: List[Dict],
                           max_size: Optional[int] = None) -> Dict:
        """Run subclade_partition.py on the RAW genome set; return the manifest dict.

        Builds <orthophyl_dir>/partitions/<taxon>/ holding MASH_out, per-subclade
        .msh/.members.txt, and partition_manifest.json. Every query stem must land
        in exactly one subclade (it is a clustering leaf), which we assert.

        max_size is the per-subclade genome ceiling (`--max-size`); it defaults to
        self.max_tree_genomes. The megatree path passes self.subclade_size instead.
        """
        if max_size is None:
            max_size = self.max_tree_genomes
        part_dir = self.orthophyl_dir / "partitions" / taxon_name
        part_dir.mkdir(parents=True, exist_ok=True)
        manifest_path = part_dir / "partition_manifest.json"

        # Resume: never re-mash (would risk renumbering) -- re-read the manifest.
        if self.resume and manifest_path.exists():
            logger.info(f"  ✓ Partition manifest exists (resuming): {manifest_path}")
            with open(manifest_path) as f:
                manifest = json.load(f)
            self._resolve_manifest_paths(manifest, part_dir)
            return manifest

        cmd = [
            sys.executable, str(self.subclade_partitioner),
            '--genome-dir', str(raw_genome_dir),
            '--taxon', taxon_name,
            '--out-dir', str(part_dir),
            '--max-size', str(max_size),
            '--threads', str(self.threads),
        ]
        for asm in query_assemblies:
            cmd.extend(['--query', Path(asm['assembly_path']).name])

        self._log_command(cmd)
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would partition {taxon_name} into subclades")
            # Synthesize a trivial single-subclade manifest for dry-run flow.
            return {
                'partitioned': False, 'parent_taxon': taxon_name,
                'max_size': max_size, 'n_subclades': 1,
                'subclades': [{'subclade_id': 1, 'name': taxon_name, 'n_genomes': 0,
                               'members_file': None, 'sketch_file': None}],
                'query_assignments': {Path(a['assembly_path']).name: taxon_name
                                      for a in query_assemblies},
            }

        log_file = self.logs_dir / f"partition_{taxon_name}.log"
        with open(log_file, 'w') as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"Partitioning failed for {taxon_name}. Check log: {log_file}")

        with open(manifest_path) as f:
            manifest = json.load(f)
        self._resolve_manifest_paths(manifest, part_dir)

        # Invariant: every query stem lands in exactly one subclade.
        assignments = manifest.get('query_assignments', {})
        for asm in query_assemblies:
            name = Path(asm['assembly_path']).name
            if name not in assignments:
                raise RuntimeError(
                    f"Query {name} not assigned to any subclade in {manifest_path}; "
                    f"partitioning invariant violated.")
        return manifest

    @staticmethod
    def _resolve_manifest_paths(manifest: Dict, part_dir: Path) -> None:
        """Resolve each subclade's members_file/sketch_file against part_dir.

        subclade_partition.py writes these as bare basenames (relative to
        part_dir) so the manifest survives a different bind-mount mapping
        than at creation time. A legacy manifest with an absolute path that
        no longer exists falls back to part_dir/<basename> -- the file was
        always written there, only the recorded path changed.
        """
        for sc in manifest.get('subclades', []):
            for key in ('members_file', 'sketch_file'):
                val = sc.get(key)
                if not val:
                    continue
                p = Path(val)
                if not p.is_absolute():
                    sc[key] = str(part_dir / p)
                elif not p.exists():
                    sc[key] = str(part_dir / p.name)

    @staticmethod
    def _read_members_file(members_file: Optional[str]) -> List[str]:
        """Read a subclade .members.txt (one basename per line).

        Raises FileNotFoundError if a path is given but missing -- silently
        returning [] would make the caller treat the subclade as having zero
        members, which (in _build_subclade) falls back to treating the
        *entire* raw genome directory as the subclade's membership.
        """
        if not members_file:
            return []
        p = Path(members_file)
        if not p.exists():
            raise FileNotFoundError(f"Subclade members file not found: {p}")
        with open(p) as f:
            return [ln.strip() for ln in f if ln.strip()]
    
    _TREE_METHOD_FLAG = {'iqtree': 'iqtree', 'fasttree': 'fasttree', 'both': 'fasttree iqtree'}

    def _tree_control_file(self, taxon_name: str) -> Optional[Path]:
        """Write a small OrthoPhyl.sh control file overriding
        IQtree_CDS_speciestree_options, if any --iqtree-* flag was given.

        Returns None (no control file, no -c flag) when no --iqtree-* flag
        is set, so the OrthoPhyl.sh command is byte-identical to before.

        OrthoPhyl.sh sources control_file.defaults (which sets the base
        IQtree_CDS_speciestree_options string) BEFORE any -c control file
        (OrthoPhyl.sh:79-116), so referencing $IQtree_CDS_speciestree_options
        here appends to that default rather than guessing its contents.
        --iqtree-options replaces the base outright instead of appending.
        The wrapper always passes -o CDS, so only the CDS variable is set.
        """
        if not any([self.iqtree_model, self.iqtree_mset, self.iqtree_fast, self.iqtree_options]):
            return None
        # The assembled value is embedded in a double-quoted bash string, so
        # user-supplied text is escaped for THAT context (\, ", $, ` are
        # special inside double quotes) -- NOT shlex-quoted, which would wrap
        # tokens in single quotes that bash would then treat as literal
        # characters once nested inside the outer double quotes rather than
        # being stripped. The literal $IQtree_CDS_speciestree_options
        # reference is left unescaped so it still expands from the default
        # control_file.defaults source'd earlier in OrthoPhyl.sh.
        def _dq_escape(s: str) -> str:
            return s.replace('\\', '\\\\').replace('"', '\\"').replace('$', '\\$').replace('`', '\\`')

        base = _dq_escape(self.iqtree_options) if self.iqtree_options else '$IQtree_CDS_speciestree_options'
        extra = []
        if self.iqtree_model:
            extra += ['-m', _dq_escape(self.iqtree_model)]
        if self.iqtree_mset:
            extra += ['--mset', _dq_escape(self.iqtree_mset)]
        if self.iqtree_fast:
            extra.append('--fast')
        value = base if not extra else f"{base} {' '.join(extra)}"
        safe_name = re.sub(r'[^A-Za-z0-9_.-]', '_', taxon_name)
        control_path = self.logs_dir / f"tree_options_{safe_name}.control"
        content = f'export IQtree_CDS_speciestree_options="{value}"\n'
        if self.dry_run:
            logger.info(f"  [DRY RUN] Would write tree-options control file {control_path}:")
            logger.info(f"    {content.strip()}")
            return control_path
        self.logs_dir.mkdir(parents=True, exist_ok=True)
        control_path.write_text(content)
        return control_path

    def _run_orthophyl(
        self,
        input_dir: Optional[Path],
        output_dir: Path,
        taxon_name: str,
        assemblies: List[Dict],
        hmm_assign_dir: Optional[Path] = None,
        skip_hmm_assign_leftover: bool = False,
        annotation_dirs: Optional[Tuple[Path, Path]] = None,
    ):
        """Run OrthoPhyl on combined genome set.

        hmm_assign_dir (optional): a directory of precomputed <OG_id>.hmm
        files (e.g. a megatree backbone's hmms_final/). When given, passed
        through as OrthoPhyl.sh's --hmm-assign-dir, which skips MASH-
        shortlisting/OrthoFinder entirely and assigns this run's genes into
        the EXTERNAL orthogroup set via hmmsearch, aligning each from
        scratch -- this run still computes its own alignment/trim/tree model,
        only orthogroup identity is shared. -n/ani_n below is irrelevant on
        that path (OrthoPhyl.sh's --hmm-assign-dir branch never reaches the
        MASH-shortlist size check), so it's passed unconditionally for
        simplicity rather than conditionally omitted.

        skip_hmm_assign_leftover: only meaningful alongside hmm_assign_dir.
        OrthoPhyl.sh now routes HMM-unmatched genes through a real
        OrthoFinder run by default; set this to pass --skip-hmm-assign-leftover
        and restore the old log-and-drop behavior for this run.

        annotation_dirs (optional): (nucl_dir, prot_dir) of pre-annotated
        CDS+protein FASTAs (e.g. from _download_viral_genomes), passed as
        OrthoPhyl.sh's -a nucl_dir,prot_dir instead of -g input_dir -- this
        bypasses Prodigal/VADR/VIGOR4 entirely since the genomes are already
        annotated. Mutually exclusive with input_dir; exactly one must be
        given. The self.annotator == 'viral' raw-assembly annotation flags
        below never apply here, since there's nothing left to annotate.
        """
        if (input_dir is None) == (annotation_dirs is None):
            raise ValueError(
                "_run_orthophyl requires exactly one of input_dir or "
                "annotation_dirs")

        # Force the MASH-shortlist/HMM-building branch of OrthoPhyl.sh's MAIN_PIPE
        # (ANI_ORTHOFINDER_TO_ALL_SEQS) regardless of input size -- see ani_shortlist's
        # docstring in __init__. n_genomes - 1 guarantees OrthoPhyl.sh's own
        # `$(ls $ANI_dataset | wc -l) -gt $ANI_shortlist` check fires even for a run of
        # exactly n_genomes; min(self.ani_shortlist, ...) keeps behavior byte-identical
        # to before for any input already larger than the configured ceiling.
        if annotation_dirs is not None:
            nucl_dir, prot_dir = annotation_dirs
            n_genomes = len(list(nucl_dir.glob("*.fna")) + list(nucl_dir.glob("*.fasta")))
        else:
            n_genomes = len(list(input_dir.glob("*.fna")) + list(input_dir.glob("*.fasta")))
        ani_n = min(self.ani_shortlist, max(1, n_genomes - 1))
        cmd = [str(self.orthophyl_script)]
        if annotation_dirs is not None:
            cmd.extend(['-a', f"{nucl_dir},{prot_dir}"])
        else:
            cmd.extend(['-g', str(input_dir)])
        cmd.extend([
            '-s', str(output_dir),
            '-t', str(self.threads),
            '-p', self._TREE_METHOD_FLAG[self.tree_method],
            '-o', 'CDS',
            '-n', str(ani_n),
        ])
        tree_control_file = self._tree_control_file(taxon_name)
        if tree_control_file is not None:
            cmd.extend(['-c', str(tree_control_file)])
        if hmm_assign_dir is not None:
            cmd.extend(['--hmm-assign-dir', str(hmm_assign_dir)])
            if skip_hmm_assign_leftover:
                cmd.append('--skip-hmm-assign-leftover')
        if annotation_dirs is None and self.annotator == 'viral':
            cmd.extend(['--annotator', 'viral',
                        '--vadr-models', self.vadr_model_libs,
                        '--vigor-db', self.vigor_db,
                        '--vigor-db-dir', str(self.vigor_db_dir)])

        logger.info(f"\n  Running OrthoPhyl for {taxon_name}...")
        self._log_command(cmd)
        logger.info(f"    Input: {input_dir if annotation_dirs is None else annotation_dirs}")
        logger.info(f"    Output: {output_dir}")
        logger.info(f"    INCLUDES {len(assemblies)} query genomes!")

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would run OrthoPhyl for {taxon_name}")
            return
        
        log_file = self.logs_dir / f"orthophyl_{taxon_name}.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(
                    cmd,
                    stderr=f,
                    text=True
                )
            elif self.verbose >= 2:
                result = subprocess.run(
                    cmd,
                    text=True
                )
            else:
                result = subprocess.run(
                    cmd,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    text=True
                )
        
        if result.returncode != 0:
            error_msg = f"OrthoPhyl failed for {taxon_name}. Check log: {log_file}"
            self.pipeline_status['failures'].append({
                'type': 'orthophyl',
                'taxon': taxon_name,
                'error': error_msg,
                'log': str(log_file)
            })
            raise RuntimeError(error_msg)
        
        logger.info(f"  ✓ OrthoPhyl complete for {taxon_name}")

        # SCO_strict can fail non-fatally (OrthoPhyl.sh falls back to
        # SCO_relaxed and still exits 0) -- surface that in the wrapper log
        # and pipeline_status instead of letting it pass silently.
        sco_strict_failed = output_dir / "SCO_strict.FAILED"
        if sco_strict_failed.exists():
            reason = sco_strict_failed.read_text().strip()
            warning_msg = (
                f"SCO_strict dataset failed for {taxon_name}, only "
                f"SCO_relaxed trees were built ({reason})"
            )
            logger.warning(f"  ⚠ {warning_msg}")
            self.pipeline_status['warnings'].append({
                'type': 'orthophyl_sco_strict_failed',
                'taxon': taxon_name,
                'warning': warning_msg,
            })

        # Verify queries are in tree
        tree_file = self._locate_species_tree(output_dir)
        if tree_file.exists():
            self._verify_queries_in_tree(tree_file, assemblies)
        else:
            logger.warning(f"  ⚠ Tree file not found: {tree_file}")
        
        # Track success
        self.pipeline_status['successes'].append({
            'type': 'orthophyl',
            'taxon': taxon_name,
            'assemblies': len(assemblies)
        })
    
    def _verify_queries_in_tree(self, tree_file: Path, assemblies: List[Dict]):
        """Verify that query assemblies appear in the tree."""
        with open(tree_file, 'r') as f:
            tree_content = f.read()
        
        all_found = True
        for asm in assemblies:
            if asm['assembly_id'] in tree_content:
                logger.info(f"    ✓ Query {asm['assembly_id']} found in tree")
            else:
                logger.warning(f"    ⚠ Query {asm['assembly_id']} NOT found in tree")
                all_found = False
        
        if all_found:
            logger.info(f"  ✓ All {len(assemblies)} queries verified in tree")
        else:
            logger.warning(f"  ⚠ Some queries missing from tree")
    
    def _create_database_entry(
        self,
        taxon_name: str,
        orthophyl_output: Path,
        taxonomy: str,
        subclade_meta: Optional[Dict] = None,
        force: bool = False,
        taxonomy_source: str = 'ncbi',
        qc_applied: bool = True,
        metadata_file: Optional[Path] = None,
        annotator: str = 'prodigal',
        input_type: str = 'genomes',
    ):
        """Create new database entry from OrthoPhyl run.

        When subclade_meta is given, the entry is written as a built subclade
        (is_subclade + parent_taxon + sketch/members recorded) via the DB creator's
        --single-clade path; otherwise the classic TSV --update path is used.

        force=True passes --force so an existing DB dir is overwritten (e.g.
        rebuilding a subclade); without it the DB creator refuses (FileExistsError).

        taxonomy_source/qc_applied are provenance flags (default 'ncbi'/True keep
        every existing caller byte-identical); the local-genome-ingest mode passes
        'user_supplied' and the actual QC status.

        metadata_file (optional): an assembly metadata TSV (e.g.
        all_asm_acc_metadata) to copy into the DB, for later --geo figure use.
        Omitted by default so every existing caller stays byte-identical.

        annotator ('prodigal' default, or 'viral'): which annotator built
        this DB's genomes, recorded so a later query ReLeaf'd onto it is
        always annotated the same way (see _run_releaf).

        input_type ('genomes' default, or 'annotations'): whether this run
        was built from raw assemblies or pre-annotated CDS+protein
        directories (the viral NCBI-annotation download path).
        """
        logger.info(f"\n  Creating database entry for {taxon_name}...")
        # taxon_name can carry a batch TSV's free-text taxonomy value verbatim;
        # sanitize before it's used in a log_file path (the subprocess argv
        # below intentionally keeps the raw taxon_name -- OP_database_tool.py
        # applies its own equivalent sanitization when it creates the actual
        # DB directory, so changing what's passed there is out of scope here).
        safe_taxon_name = sanitize_path_component(taxon_name)

        if subclade_meta is not None:
            # Built subclade (or megatree backbone): register a single clade
            # carrying subclade/backbone metadata.
            is_backbone = subclade_meta.get('is_backbone', False)
            cmd = [
                sys.executable, str(self.database_creator),
                '--single-clade', taxon_name, taxonomy, str(orthophyl_output),
                '--output-dir', str(self.database_dir),
                '--is-backbone' if is_backbone else '--is-subclade',
                '--parent-taxon', str(subclade_meta.get('parent_taxon')),
                '--taxonomy-source', taxonomy_source,
                '--annotator', annotator,
                '--input-type', input_type,
            ]
            if not qc_applied:
                cmd.append('--qc-not-applied')
            if force:
                cmd.append('--force')
            if subclade_meta.get('subclade_id') is not None:
                cmd.extend(['--subclade-id', str(subclade_meta['subclade_id'])])
            if subclade_meta.get('sketch_file'):
                cmd.extend(['--sketch-file', str(subclade_meta['sketch_file'])])
            if subclade_meta.get('members_file'):
                cmd.extend(['--members-file', str(subclade_meta['members_file'])])
            if subclade_meta.get('source_genome_dir'):
                cmd.extend(['--source-genome-dir', str(subclade_meta['source_genome_dir'])])
            if metadata_file:
                cmd.extend(['--metadata-file', str(metadata_file)])

            self._log_command(cmd)
            if self.dry_run:
                logger.info(f"  [DRY RUN] Would create "
                            f"{'backbone' if is_backbone else 'subclade'} "
                            f"database for {taxon_name}")
                return

            log_file = self.logs_dir / f"database_{safe_taxon_name}.log"
            with open(log_file, 'w') as f:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
            if result.returncode != 0:
                raise RuntimeError(
                    f"Database creation failed for {taxon_name}. Check log: {log_file}")
            logger.info(f"  ✓ Database created: {taxon_name}_db "
                        f"({'backbone' if is_backbone else 'subclade'} of "
                        f"{subclade_meta.get('parent_taxon')})")
            return

        # Update orthophyl_runs.tsv
        tsv_file = self.database_dir / "orthophyl_runs.tsv"

        # Append new entry. orthophyl_output is stored relative to the TSV's
        # own directory (database_dir) so the TSV survives a different
        # bind-mount mapping than at write time -- OP_database_tool.py's
        # parse_input_table resolves it back against the TSV's directory.
        rel_output = os.path.relpath(Path(orthophyl_output).resolve(), self.database_dir.resolve())
        with open(tsv_file, 'a') as f:
            f.write(f"{taxon_name}\t{rel_output}\t{taxonomy}\n")

        if self.verbose:
            logger.info(f"    Added to orthophyl_runs.tsv: {taxon_name}")

        # Run database creator in update mode
        cmd = [
            sys.executable, str(self.database_creator),
            '--input', str(tsv_file),
            '--output-dir', str(self.database_dir),
            '--update',
            '--taxonomy-source', taxonomy_source,
            '--annotator', annotator,
            '--input-type', input_type,
        ]
        if not qc_applied:
            cmd.append('--qc-not-applied')
        if metadata_file:
            cmd.extend(['--metadata-file', str(metadata_file)])

        self._log_command(cmd)

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would create database for {taxon_name}")
            return
        
        log_file = self.logs_dir / f"database_{safe_taxon_name}.log"
        with open(log_file, 'w') as f:
            if self.verbose == 1:
                result = subprocess.run(cmd, stderr=f, text=True)
            elif self.verbose >= 2:
                result = subprocess.run(cmd, text=True)
            else:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, text=True)
        
        if result.returncode != 0:
            # OP_database_tool.py's --update mode processes every not-yet-
            # registered row in orthophyl_runs.tsv, not just the one just
            # appended above -- that TSV is a permanent, ever-growing log
            # shared across every wrapper invocation. It catches each row's
            # failure individually and keeps going, but still exits 1 if ANY
            # row failed (e.g. a stale row from an old, never-cleaned-up
            # failed OrthoPhyl run whose output dir never got a tree). A
            # nonzero exit here does NOT mean THIS taxon's entry failed, so
            # check for that specifically before treating it as a failure --
            # otherwise one permanently-broken old row fails every future
            # run's database step forever, even on a run that fully succeeded.
            # Must match OP_database_tool.py's clade_name.replace(' ', '_')
            # .replace('/', '_') exactly -- see _create_taxon_database's
            # identical comment.
            safe_name = taxon_name.replace(' ', '_').replace('/', '_')
            own_config = self.database_dir / f"{safe_name}_db" / "database_config.json"
            if own_config.exists():
                logger.warning(
                    f"  ⚠ Database build reported failures for other (likely "
                    f"stale) entries in orthophyl_runs.tsv, but {taxon_name}'s "
                    f"own database was created successfully. Check log: "
                    f"{log_file}")
            else:
                raise RuntimeError(
                    f"Database creation failed for {taxon_name}. Check log: {log_file}")

        logger.info(f"  ✓ Database created: {taxon_name}_db")
    
    def _phase_aggregation(self):
        """Phase 4: Aggregate all results."""
        logger.info("\n" + "=" * 70)
        logger.info("PHASE 4: RESULTS AGGREGATION")
        logger.info("=" * 70)
        
        # Create results directories
        trees_dir = self.results_dir / "trees"
        (trees_dir / "releaf").mkdir(parents=True, exist_ok=True)
        (trees_dir / "orthophyl").mkdir(parents=True, exist_ok=True)
        
        # Collect ReLeaf trees - look in database's ReLeaf_dir (where ReLeaf actually writes)
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import iter_database_dirs
        releaf_trees = []
        for db_dir in iter_database_dirs(self.database_dir):
            releaf_output = db_dir / 'orthophyl_run' / 'ReLeaf_dir'
            tree_file = self._locate_releaf_tree(releaf_output)
            if tree_file is not None:
                dst = trees_dir / "releaf" / f"{db_dir.name}_phylogeny.nwk"
                shutil.copy(tree_file, dst)
                releaf_trees.append(db_dir.name)
                logger.info(f"  ✓ Collected ReLeaf tree: {db_dir.name} ({tree_file.name})")

                # ReLeaf trees combine the DB's original (NCBI-downloaded)
                # genomes with newly-placed query genomes, which have no NCBI
                # row -- the DB's own persisted metadata_file (task #14,
                # relative to db_dir) covers the former; --geo-tsv is the
                # only source for the latter.
                metadata_file = None
                config_file = db_dir / "database_config.json"
                if config_file.exists():
                    try:
                        with open(config_file) as f:
                            db_config = json.load(f)
                        rel_metadata = db_config.get('metadata_file')
                        if rel_metadata:
                            candidate = db_dir / rel_metadata
                            if candidate.exists():
                                metadata_file = candidate
                    except (json.JSONDecodeError, OSError):
                        pass
                self._generate_geo_figures(dst, db_dir.name, metadata_file=metadata_file)

        # Collect OrthoPhyl trees
        orthophyl_trees = []
        for taxon_dir in (self.orthophyl_dir / "orthophyl_runs").glob("*/"):
            tree_file = self._locate_species_tree(taxon_dir)
            if tree_file.exists():
                dst = trees_dir / "orthophyl" / f"{taxon_dir.name}_phylogeny.nwk"
                shutil.copy(tree_file, dst)
                orthophyl_trees.append(taxon_dir.name)
                logger.info(f"  ✓ Collected OrthoPhyl tree: {taxon_dir.name}")

                # Novel-taxon trees from batch mode download to
                # orthophyl_dir/downloads/<taxon>/, same layout as
                # _process_orthophyl_taxon's own download_dir.
                metadata_file = self.orthophyl_dir / "downloads" / taxon_dir.name / "all_asm_acc_metadata"
                if not metadata_file.exists():
                    metadata_file = None
                self._generate_geo_figures(dst, taxon_dir.name, metadata_file=metadata_file)
        
        # Generate summary report
        self._generate_summary_report(releaf_trees, orthophyl_trees)
        
        logger.info(f"\n✓ Results aggregated in: {self.results_dir}")
        
        self.pipeline_status['phases']['aggregation'] = {
            'status': 'complete',
            'releaf_trees': len(releaf_trees),
            'orthophyl_trees': len(orthophyl_trees)
        }
    
    def _generate_summary_report(self, releaf_trees: List[str], orthophyl_trees: List[str]):
        """Generate human-readable summary report with actual success/failure counts."""
        report_file = self.results_dir / "pipeline_summary.txt"
        
        successes = self.pipeline_status.get('successes', [])
        failures = self.pipeline_status.get('failures', [])
        
        with open(report_file, 'w') as f:
            f.write("=" * 70 + "\n")
            f.write("ORTHOPHYL PIPELINE - SUMMARY REPORT\n")
            f.write("=" * 70 + "\n\n")
            
            f.write(f"Input File: {self.input_file}\n")
            f.write(f"Database Directory: {self.database_dir}\n")
            f.write(f"Output Directory: {self.output_dir}\n\n")
            
            f.write("RESULTS:\n")
            f.write("-" * 70 + "\n\n")
            
            # Success counts
            f.write(f"✓ Successful placements: {len(successes)}\n")
            if successes:
                for s in successes:
                    if s['type'] == 'releaf':
                        f.write(f"  - ReLeaf: {s['database']} ({s.get('assemblies', '?')} assemblies)\n")
                    else:
                        f.write(f"  - OrthoPhyl: {s['taxon']} ({s.get('assemblies', '?')} assemblies)\n")
                f.write("\n")
            
            # Failure counts
            if failures:
                f.write(f"✗ Failed placements: {len(failures)}\n")
                for fail in failures:
                    if fail['type'] == 'releaf':
                        f.write(f"  - ReLeaf: {fail['database']}\n")
                    else:
                        f.write(f"  - OrthoPhyl: {fail['taxon']}\n")
                    f.write(f"    Error: {fail['error']}\n")
                    f.write(f"    Log: {fail['log']}\n")
                f.write("\n")
            
            f.write("OUTPUT LOCATIONS:\n")
            f.write(f"  Trees: {self.results_dir}/trees/\n")
            f.write(f"  Logs: {self.logs_dir}/\n")
            f.write(f"  Routing decisions: {self.routing_dir}/\n")
            f.write("\n")
            
            # Only show success banner if no failures
            f.write("=" * 70 + "\n")
            if not failures:
                f.write("All assemblies have been placed in phylogenetic trees!\n")
            else:
                f.write(f"PIPELINE COMPLETED WITH {len(failures)} FAILURE(S)\n")
                f.write("Please review the errors above and check the log files.\n")
            f.write("=" * 70 + "\n")
        
        logger.info(f"  Summary report: {report_file}")
        
        # Return failure count for exit code
        return len(failures)
    
    def _check_checkpoint(self, name: str) -> bool:
        """Check if a checkpoint exists."""
        checkpoint_file = self.checkpoint_dir / f"{name}.flag"
        return checkpoint_file.exists()
    
    def _write_checkpoint(self, name: str):
        """Write a checkpoint flag."""
        checkpoint_file = self.checkpoint_dir / f"{name}.flag"
        checkpoint_file.write_text(datetime.now().isoformat())
    
    def _verify_download_complete(self, download_dir: Path, taxon_name: str) -> bool:
        """Verify that genome download completed successfully.
        
        Checks for:
        1. Checkpoint flag exists
        2. Download success marker exists
        3. genomes_to_keep directory exists and contains genomes
        
        Returns:
            bool: True if download is complete and valid
        """
        # Check checkpoint
        if not self._check_checkpoint(f"download_{taxon_name}"):
            return False
        
        # Check success marker
        success_file = download_dir / ".download_complete"
        if not success_file.exists():
            logger.warning(f"  ⚠ Checkpoint exists but no success marker found")
            logger.warning(f"    Download may have been interrupted")
            return False
        
        # Check genomes_to_keep directory
        genomes_to_keep = download_dir / "genomes_to_keep"
        if not genomes_to_keep.exists():
            logger.warning(f"  ⚠ Success marker exists but genomes_to_keep directory not found")
            return False
        
        # Check for genome files
        genome_files = list(genomes_to_keep.glob("*.fna")) + list(genomes_to_keep.glob("*.fasta"))
        if len(genome_files) == 0:
            logger.warning(f"  ⚠ genomes_to_keep directory exists but contains no genomes")
            return False
        
        # All checks passed
        return True
    
    def _load_routing_results(self) -> Dict:
        """Load previously computed routing results."""
        return self._parse_routing_results()
    
    def _create_mock_routing_results(self) -> Dict:
        """Create mock routing results for dry run preview."""
        logger.info("\n  [DRY RUN] Parsing input file to preview routing...")
        
        # This is a simplified preview - in real mode, assembly_router does this
        releaf_batch = []
        orthophyl_batch = defaultdict(list)
        
        # Parse input file
        with open(self.input_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                
                fields = line.strip().split('\t')
                if len(fields) < 2:
                    continue
                
                assembly_path = fields[0]
                taxonomy = fields[1]
                assembly_id = fields[2] if len(fields) > 2 else Path(assembly_path).stem
                
                # Simple heuristic: if taxonomy is very specific, might match a database
                # In reality, assembly_router checks actual databases
                logger.info(f"    Preview: {assembly_id} - {taxonomy[:50]}...")
        
        logger.info("\n  [DRY RUN] In real mode, assembly_router would determine:")
        logger.info("    - Which assemblies match existing databases (→ ReLeaf)")
        logger.info("    - Which assemblies need new databases (→ OrthoPhyl)")
        logger.info("    Run without --dry-run to see actual routing decisions\n")

        return {'releaf_batch': releaf_batch, 'orthophyl_batch': dict(orthophyl_batch),
                'subclade_build_batch': {}}
    
    def _check_existing_taxon_database(self) -> Optional[Dict]:
        """Check if a database exists for the specified taxon.
        
        Returns:
            Dict with database info if found, None otherwise
        """
        logger.info(f"\nChecking for existing database for taxon: {self.taxon}")
        
        if not self.database_dir or not self.database_dir.exists():
            return None

        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import iter_database_dirs

        # Search all databases for matching taxon. Skip a megatree *dense*
        # subclade (is_subclade and not is_backbone) -- it shares its parent
        # taxon's clade_name/taxonomy, so without this a "--taxon 632" check
        # could wrongly match "632_1" instead of the taxon's own backbone/
        # non-megatree DB.
        for db_dir in iter_database_dirs(self.database_dir):
            config_file = db_dir / "database_config.json"
            if not config_file.exists():
                continue

            try:
                with open(config_file, 'r') as f:
                    config = json.load(f)

                if config.get('is_subclade') and not config.get('is_backbone'):
                    continue

                # Check if source_taxon_name matches
                if config.get('source_taxon_name') == self.taxon:
                    logger.info(f"  ✓ Found matching database by taxon name")
                    return {
                        'db_dir': db_dir,
                        'config': config,
                        'n_assemblies': len(config.get('assembly_accessions', [])),
                        'clade_name': config.get('clade_name')
                    }
                
                # Also check clade_name for fuzzy match
                if config.get('clade_name', '').lower() == self.taxon.lower():
                    logger.info(f"  ✓ Found matching database by clade name")
                    return {
                        'db_dir': db_dir,
                        'config': config,
                        'n_assemblies': config.get('n_genomes', 0),
                        'clade_name': config.get('clade_name')
                    }
            except Exception as e:
                logger.warning(f"  ⚠ Error reading {config_file}: {e}")
                continue
        
        return None
    
    def _run_taxon_create_mode(self) -> int:
        """Create new database from taxon query."""
        logger.info("\n" + "=" * 70)
        logger.info("TAXON MODE: CREATE NEW DATABASE")
        logger.info("=" * 70)

        # self.taxon (e.g. "Yersinia pestis") is used VERBATIM for NCBI
        # queries/taxonomy resolution/logging below -- only path-building
        # calls (download dirs, log files, subprocess argv components) use
        # this sanitized form, mirroring batch mode's existing pattern in
        # _parse_routing_results (sanitize_path_component's own docstring).
        # Without this, a two-word taxon name breaks every "cd $wd"-style
        # path the wrapper builds downstream (confirmed in production).
        safe_taxon = sanitize_path_component(self.taxon)

        # Import taxon gatherer
        sys.path.insert(0, str(self.script_dir / "utils"))
        try:
            from taxon_assembly_gatherer import TaxonAssemblyGatherer
        except ImportError as e:
            raise ImportError(f"Failed to import TaxonAssemblyGatherer: {e}")
        
        # Resolve taxon identity (taxid/rank/lineage) for database metadata.
        # This constructor does NOT download the assembly_summary tables; those
        # are only fetched by query_ncbi(), which create mode no longer calls.
        logger.info(f"\nResolving taxonomy for {self.taxon}...")
        gatherer = TaxonAssemblyGatherer(
            taxon=self.taxon,
            rank=self.taxon_rank,
            output_dir=self.output_dir / "taxon_query"
        )

        # Checked immediately after gatherer construction (before the dry-run
        # short-circuit below) so a dry run surfaces this conflict right away
        # rather than only on a real run. Viral taxa have no megatree/partition
        # support yet (CLAUDE.md: "--megatree for viral taxa ... out of scope").
        if gatherer.is_viral and self.megatree:
            logger.error(
                f"\n❌ ERROR: {self.taxon} resolved to a viral taxon "
                f"(NCBI Viruses lineage); --megatree is not yet supported "
                f"for viral taxa.")
            return 1

        if self.dry_run:
            logger.info("  [DRY RUN] Would download and QC-filter assemblies")
            logger.info("=" * 70)
            logger.info("PIPELINE COMPLETE (DRY RUN)!")
            logger.info("=" * 70)
            self._save_final_status()
            return 0

        if gatherer.is_viral:
            return self._run_taxon_create_mode_viral(gatherer, safe_taxon)

        # NOTE: We intentionally do NOT call gatherer.query_ncbi() here. In create
        # mode the genomes are downloaded and QC-filtered entirely by
        # gather_filter_asms.sh (below); query_ncbi() would re-download the full
        # assembly_summary tables just to build a metadata accession list. We
        # instead derive that list from the QC-filtered genomes_to_keep/ output,
        # which is both cheaper and more accurate (post-QC, not pre-QC candidates).
        # The gatherer object is still used for taxonomy metadata (taxid, rank,
        # lineage) resolved in its constructor. Empty-taxon detection is handled
        # by the genomes_to_keep QC check below.

        # Verify gather script is available (required for create mode)
        if not self.gather_script or not self.gather_script.exists():
            logger.error(f"\n❌ ERROR: Genome download script is required for taxon create mode")
            logger.error(f"  Please provide --gather-script utils/gather_filter_asms.sh")
            return 1
        
        # Download the RAW assemblies (no QC yet) so we can MASH-partition before
        # spending CheckM2 compute -- same pre-QC ordering as batch mode.
        logger.info(f"\nDownloading {self.taxon} assemblies (raw, pre-QC)...")
        logger.info(f"  Using: {self.gather_script}")
        download_dir = self.output_dir / "downloaded_assemblies"
        raw_dir = download_dir / "assemblies_all.TMP"

        if (self.skip_download or
                (self._check_checkpoint(f"download_{safe_taxon}") and self.resume
                 and raw_dir.exists())):
            logger.info(f"  ✓ Raw download already complete, skipping")
        else:
            raw_dir = self._download_raw(self.taxon, download_dir)
            self._write_checkpoint(f"download_{safe_taxon}")

        raw_files = (list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
                     if raw_dir.exists() else [])
        raw_count = len(raw_files)
        if raw_count == 0:
            logger.error(f"\n❌ ERROR: No genomes downloaded for {self.taxon}")
            logger.error(f"  Check {download_dir} for logs")
            return 1
        logger.info(f"  ✓ {raw_count} raw genomes downloaded")

        taxonomy = gatherer.get_taxonomy_string()

        # Taxon create mode has a real NCBI taxid (gatherer.taxid) plus its
        # NCBITaxonomy instance (gatherer.taxonomy), so this gets the full
        # taxid-chain + synonym treatment, not just the GTDB-string parse.
        checkm_taxon = self._checkm_taxon_candidates(
            taxonomy=taxonomy, taxid=gatherer.taxid, taxonomy_db=gatherer.taxonomy)

        # Opt-in megatree: full-coverage partition -> per-subclade trees -> graft.
        # Create mode has no query, so every subclade is built. Under the ceiling
        # this falls through to the normal single-tree path.
        if self.megatree and raw_count > self.max_tree_genomes:
            self._run_megatree(
                taxon_name=safe_taxon, raw_dir=raw_dir,
                query_assemblies=[], taxonomy=taxonomy,
                checkm_taxon=checkm_taxon)
            logger.info("=" * 70)
            logger.info("TAXON MODE COMPLETE (megatree)!")
            logger.info("=" * 70)
            self._save_final_status()
            return 0

        # Over the ceiling, the DEFAULT is to diverse-subsample to one tree (no
        # O(n^2) matrix). Create mode has no query; must-keep accessions (if any)
        # seed the pick so they are retained. The subsampled dir replaces raw_dir/
        # raw_files, then flows through the single-tree QC+build path below.
        if raw_count > self.max_tree_genomes:
            logger.info(f"  Raw count {raw_count} > max_tree_genomes "
                        f"{self.max_tree_genomes}: diverse-subsampling to "
                        f"{self.subsample_size} genomes")
            raw_dir = self._subsample_genomes(
                safe_taxon, raw_dir, self.subsample_size,
                must_keep_stems=self._must_keep_stems())
            raw_files = (list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
                         if raw_dir.exists() else [])
            raw_count = len(raw_files)

        # Single tree: QC the whole (possibly subsampled) raw set, build, and
        # create the taxon-flavored DB.
        genomes_to_keep = self._qc_subclade(
            download_dir, raw_files, taxon_label=safe_taxon, query_assemblies=[],
            checkm_taxon=checkm_taxon)
        kept = (list(genomes_to_keep.glob("*.fna")) +
                list(genomes_to_keep.glob("*.fasta")))
        if len(kept) < 4:
            logger.error(f"\n❌ ERROR: only {len(kept)} genomes passed QC (<4)")
            return 1
        orthophyl_output = self.output_dir / "orthophyl_run"
        self._run_orthophyl(
            input_dir=genomes_to_keep, output_dir=orthophyl_output,
            taxon_name=safe_taxon, assemblies=[])
        logger.info(f"\nCreating database for {self.taxon}...")
        metadata_file = download_dir / "all_asm_acc_metadata"
        if not metadata_file.exists():
            metadata_file = None
        self._create_taxon_database(
            taxon_name=self.taxon, orthophyl_output=orthophyl_output,
            gatherer=gatherer, genomes_to_keep=genomes_to_keep,
            metadata_file=metadata_file)

        # ---- Publish the tree into 03_results ----
        tree_dir = self.results_dir / "trees" / "orthophyl"
        tree_dir.mkdir(parents=True, exist_ok=True)
        tree_file = self._locate_species_tree(orthophyl_output)
        if tree_file.exists():
            published_tree = tree_dir / f"{safe_taxon}_phylogeny.nwk"
            shutil.copy(tree_file, published_tree)
            logger.info(f"  ✓ Published tree: {published_tree}")
            self._generate_geo_figures(published_tree, safe_taxon,
                                       metadata_file=metadata_file)
        else:
            logger.warning(f"  ⚠ Species tree not found at expected location: {tree_file}")

        logger.info("=" * 70)
        logger.info("TAXON MODE COMPLETE!")
        logger.info("=" * 70)
        logger.info(f"  Database created: {self.taxon}_db")
        logger.info(f"  Assemblies: {len(kept)}")
        self._save_final_status()
        return 0

    def _run_taxon_create_mode_viral(self, gatherer, safe_taxon: str) -> int:
        """Create-mode taxon build for a taxon gatherer detected as viral.

        Mirrors the raw-assembly path in _run_taxon_create_mode (download ->
        QC -> _run_orthophyl -> _create_taxon_database -> publish tree), but
        downloads NCBI's existing CDS+protein annotations instead of raw
        assemblies (no CheckM2 QC step exists for viral genomes yet -- see
        CLAUDE.md), and passes annotation_dirs through to _run_orthophyl
        instead of input_dir. Deliberately not merged with the bacterial
        path: the two diverge at nearly every step (download mechanism, no
        QC, -a vs -g, annotator='viral'), so a shared helper would mostly be
        branching rather than shared logic.
        """
        logger.info(f"\n{self.taxon} detected as a viral taxon "
                    f"(NCBI Viruses lineage) -- downloading NCBI annotations")

        download_dir = self.output_dir / "downloaded_assemblies"
        nucl_dir = download_dir / "annots_nucls"
        prot_dir = download_dir / "annots_prots"

        if (self.skip_download or
                (self._check_checkpoint(f"download_{safe_taxon}") and self.resume
                 and nucl_dir.exists())):
            logger.info(f"  ✓ Viral annotation download already complete, skipping")
        else:
            nucl_dir, prot_dir = self._download_viral_genomes(self.taxon, download_dir)
            self._write_checkpoint(f"download_{safe_taxon}")

        genome_count = len(list(nucl_dir.glob("*.fna"))) if nucl_dir.exists() else 0
        if genome_count < 4:
            logger.error(
                f"\n❌ ERROR: only {genome_count} viral genomes downloaded for "
                f"{self.taxon} (<4)")
            return 1

        # Oversized viral taxa: no megatree support yet (rejected earlier in
        # _run_taxon_create_mode), so the only large-taxon strategy here is
        # the same diverse-subsample path bacterial create mode uses -- MASH
        # greedy max-min on the CDS set, then stage the matching .faa files
        # into the same selection via _stage_selected_viral_prots.
        if genome_count > self.max_tree_genomes:
            logger.info(f"  Genome count {genome_count} > max_tree_genomes "
                        f"{self.max_tree_genomes}: diverse-subsampling to "
                        f"{self.subsample_size} genomes")
            selected_nucl = self._subsample_genomes(
                safe_taxon, nucl_dir, self.subsample_size,
                must_keep_stems=self._must_keep_stems())
            prot_dir = self._stage_selected_viral_prots(selected_nucl, prot_dir)
            nucl_dir = selected_nucl
            genome_count = len(list(nucl_dir.glob("*.fna")))

        orthophyl_output = self.output_dir / "orthophyl_run"
        self._run_orthophyl(
            input_dir=None, output_dir=orthophyl_output,
            taxon_name=safe_taxon, assemblies=[],
            annotation_dirs=(nucl_dir, prot_dir))

        logger.info(f"\nCreating database for {self.taxon}...")
        metadata_file = download_dir / "all_asm_acc_metadata"
        if not metadata_file.exists():
            metadata_file = None
        self._create_taxon_database(
            taxon_name=self.taxon, orthophyl_output=orthophyl_output,
            gatherer=gatherer, genomes_to_keep=nucl_dir,
            metadata_file=metadata_file, annotator='viral',
            qc_applied=False, input_type='annotations')

        # ---- Publish the tree into 03_results ----
        tree_dir = self.results_dir / "trees" / "orthophyl"
        tree_dir.mkdir(parents=True, exist_ok=True)
        tree_file = self._locate_species_tree(orthophyl_output)
        if tree_file.exists():
            published_tree = tree_dir / f"{safe_taxon}_phylogeny.nwk"
            shutil.copy(tree_file, published_tree)
            logger.info(f"  ✓ Published tree: {published_tree}")
            self._generate_geo_figures(published_tree, safe_taxon,
                                       metadata_file=metadata_file)
        else:
            logger.warning(f"  ⚠ Species tree not found at expected location: {tree_file}")

        logger.info("=" * 70)
        logger.info("TAXON MODE COMPLETE (viral)!")
        logger.info("=" * 70)
        logger.info(f"  Database created: {self.taxon}_db")
        logger.info(f"  Assemblies: {genome_count}")
        self._save_final_status()
        return 0

    def _run_taxon_update_mode(self, existing_db: Dict) -> int:
        """Update existing database with new assemblies."""
        if existing_db['config'].get('annotator') == 'viral':
            return self._run_taxon_update_mode_viral(existing_db)

        logger.info("\n" + "=" * 70)
        logger.info("TAXON MODE: UPDATE EXISTING DATABASE")
        logger.info("=" * 70)

        # See _run_taxon_create_mode's identical comment: self.taxon stays
        # verbatim for NCBI/logging, safe_taxon is only for path-building.
        safe_taxon = sanitize_path_component(self.taxon)

        # Import taxon gatherer
        sys.path.insert(0, str(self.script_dir / "utils"))
        try:
            from taxon_assembly_gatherer import TaxonAssemblyGatherer
        except ImportError as e:
            raise ImportError(f"Failed to import TaxonAssemblyGatherer: {e}")
        
        # Query NCBI for assemblies
        logger.info(f"\nQuerying NCBI for {self.taxon} assemblies...")
        gatherer = TaxonAssemblyGatherer(
            taxon=self.taxon,
            rank=self.taxon_rank,
            output_dir=self.output_dir / "taxon_query"
        )

        if self.dry_run:
            logger.info("  [DRY RUN] Would check for new assemblies and update database")
            logger.info("=" * 70)
            logger.info("PIPELINE COMPLETE (DRY RUN)!")
            logger.info("=" * 70)
            self._save_final_status()
            return 0
        
        # Get all assemblies
        all_assemblies = gatherer.query_ncbi()
        
        if not all_assemblies:
            logger.error(f"✗ No assemblies found for taxon '{self.taxon}'")
            return 1
        
        logger.info(f"  ✓ Found {len(all_assemblies)} total assemblies in NCBI")
        
        # Compare with existing database
        existing_accessions = set(existing_db['config'].get('assembly_accessions', []))
        new_assemblies = [a for a in all_assemblies if a['accession'] not in existing_accessions]
        
        if not new_assemblies:
            logger.info(f"\n✓ Database is up to date! No new assemblies found.")
            logger.info(f"  Current assemblies: {len(existing_accessions)}")
            logger.info(f"  NCBI assemblies: {len(all_assemblies)}")
            self._save_final_status()
            return 0
        
        logger.info(f"\n→ Found {len(new_assemblies)} new assemblies to add")
        logger.info(f"  Existing: {len(existing_accessions)}")
        logger.info(f"  New: {len(new_assemblies)}")
        
        # Download new assemblies (raw, unfiltered) into assemblies_all.TMP so the
        # shared QC helper can stage + filter them exactly like create mode does.
        logger.info(f"\nDownloading {len(new_assemblies)} new assemblies...")
        download_dir = self.output_dir / "new_assemblies"
        raw_dir = download_dir / "assemblies_all.TMP"
        raw_dir.mkdir(parents=True, exist_ok=True)

        gatherer.download_assemblies(new_assemblies, raw_dir)

        raw_files = list(raw_dir.glob("*.fna")) + list(raw_dir.glob("*.fasta"))
        if not raw_files:
            raise RuntimeError(
                f"Downloaded {len(new_assemblies)} new assemblies but no FASTAs "
                f"landed in {raw_dir}. Check the gatherer's download step.")

        # QC-filter the new downloads (CheckM2 completeness/contamination/N50),
        # consistent with the create-mode filtered path. These are NCBI reference
        # genomes being added to grow the DB -- not user queries -- so dropping
        # low-quality ones is the intended behaviour. Falls back to unfiltered when
        # no gather script is configured (CheckM2 unavailable).
        if self.gather_script:
            logger.info(f"\nQC-filtering {len(raw_files)} new assemblies (CheckM2)...")
            checkm_taxon = self._checkm_taxon_candidates(
                taxid=gatherer.taxid, taxonomy_db=gatherer.taxonomy)
            genomes_to_keep = self._qc_subclade(
                download_dir, raw_files, taxon_label=safe_taxon,
                checkm_taxon=checkm_taxon)
            kept = (list(genomes_to_keep.glob("*.fna")) +
                    list(genomes_to_keep.glob("*.fasta")))
            n_kept = len(kept)
            logger.info(f"  New assemblies passing QC: {n_kept} / {len(raw_files)}")
            if n_kept == 0:
                logger.warning(
                    f"\n⚠ All {len(raw_files)} new assemblies were dropped by QC; "
                    f"nothing to add. Database left unchanged.")
                self._save_final_status()
                return 0
            releaf_input = genomes_to_keep
        else:
            logger.warning(
                "  ⚠ No gather script configured: skipping CheckM2 QC on new "
                "assemblies (adding unfiltered).")
            releaf_input = raw_dir

        # Run ReLeaf to add to existing database
        logger.info(f"\nRunning ReLeaf to add new assemblies to database...")

        db_dir = existing_db['db_dir']
        config = existing_db['config']

        # Get tree method and data type from config
        tree_methods = config.get('available_tree_methods', ['iqtree'])
        tree_data_types = config.get('available_data_types', ['CDS'])
        tree_method = tree_methods[0] if tree_methods else 'iqtree'
        tree_data = tree_data_types[0] if tree_data_types else 'CDS'

        releaf_output = self.output_dir / "releaf_update"

        self._run_releaf(
            database_dir=db_dir,
            input_genomes=releaf_input,
            output_dir=releaf_output,
            tree_method=tree_method,
            tree_data=tree_data,
            database_name=existing_db['clade_name'],
            annotator=config.get('annotator', 'prodigal'),
        )
        
        # Update database metadata. Record only the accessions that actually
        # survived QC and entered ReLeaf (filenames in releaf_input are
        # accessions), NOT the full pre-QC candidate list -- otherwise dropped
        # genomes would be marked present and never re-tried on a later update.
        added_accessions = sorted(
            p.stem for p in
            list(releaf_input.glob("*.fna")) + list(releaf_input.glob("*.fasta")))
        logger.info(f"\nUpdating database metadata...")
        self._update_taxon_database_metadata(
            db_dir=db_dir,
            added_accessions=added_accessions
        )

        logger.info("=" * 70)
        logger.info("TAXON UPDATE COMPLETE!")
        logger.info("=" * 70)
        logger.info(f"  Database: {existing_db['clade_name']}")
        logger.info(f"  Added assemblies: {len(added_accessions)}")
        logger.info(f"  Total assemblies: {len(existing_accessions) + len(added_accessions)}")

        self._save_final_status()
        return 0

    def _run_taxon_update_mode_viral(self, existing_db: Dict) -> int:
        """Update an existing viral database with newly-released NCBI genomes.

        There is no bacteria-style assembly_summary.txt for viruses, so this
        does not reuse TaxonAssemblyGatherer.query_ncbi() at all. Instead it
        re-runs the same NCBI Assembly-DB download _run_taxon_create_mode_viral
        used to build the DB (_download_viral_genomes), and diffs the resulting
        genome IDs (annots_nucls/<id>.fna filenames) against the database's
        stored assembly_accessions -- those IDs ARE the diff key here, and
        since gather_viral_annots.py now downloads real GC[AF] assemblies
        (not NCBI Virus nucleotide records grouped by isolate name), the
        filename stem is always a genuine assembly accession. Diffing by the
        same genome-ID scheme the DB was created with avoids a false "new"
        result on every update.

        A DB built under the old NCBI-Virus/isolate-grouping scheme has
        assembly_accessions that are isolate names or bare nucleotide
        accessions, not GC[AF]_* -- every genome in it would look "new"
        against a fresh GC[AF]-keyed download, silently re-adding the whole
        taxon. Guarded below: fail fast and tell the user to rebuild with
        --force instead of producing a bloated/duplicated database.

        New genomes are already NCBI-annotated CDS+protein, so they're added
        via ReLeaf's -a (annotation_dirs), not -g -- no VADR/VIGOR4 involved,
        matching how the DB's own genomes were built.
        """
        logger.info("\n" + "=" * 70)
        logger.info("TAXON MODE: UPDATE EXISTING DATABASE (viral)")
        logger.info("=" * 70)

        if self.dry_run:
            logger.info("  [DRY RUN] Would check for new NCBI Assembly-DB genomes and update database")
            logger.info("=" * 70)
            logger.info("PIPELINE COMPLETE (DRY RUN)!")
            logger.info("=" * 70)
            self._save_final_status()
            return 0

        logger.info(f"\nQuerying NCBI Assembly DB for {self.taxon} annotations...")
        download_dir = self.output_dir / "new_assemblies"
        nucl_dir, prot_dir = self._download_viral_genomes(self.taxon, download_dir)

        all_genome_ids = {p.stem for p in nucl_dir.glob("*.fna")} if nucl_dir.exists() else set()
        if not all_genome_ids:
            logger.error(f"✗ No viral genomes found for taxon '{self.taxon}'")
            return 1

        logger.info(f"  ✓ Found {len(all_genome_ids)} total genomes in NCBI Assembly DB")

        existing_accessions = set(existing_db['config'].get('assembly_accessions', []))
        non_accession = [a for a in existing_accessions if not a.startswith(('GCA_', 'GCF_'))]
        if existing_accessions and len(non_accession) == len(existing_accessions):
            raise RuntimeError(
                f"Database '{existing_db['clade_name']}' was built under the old "
                f"NCBI-Virus/isolate-grouping scheme (its assembly_accessions "
                f"are not GC[AF]_* accessions, e.g. {non_accession[0]!r}). "
                f"Diffing it against a fresh Assembly-DB download would treat "
                f"every existing genome as new. Rebuild this database with "
                f"--force instead of updating it.")

        new_ids = all_genome_ids - existing_accessions

        if not new_ids:
            logger.info(f"\n✓ Database is up to date! No new genomes found.")
            logger.info(f"  Current genomes: {len(existing_accessions)}")
            logger.info(f"  NCBI Assembly DB genomes: {len(all_genome_ids)}")
            self._save_final_status()
            return 0

        logger.info(f"\n→ Found {len(new_ids)} new genomes to add")
        logger.info(f"  Existing: {len(existing_accessions)}")
        logger.info(f"  New: {len(new_ids)}")

        # Stage just the new genomes' .fna/.faa into their own dirs -- ReLeaf
        # should only add what's new, not re-add every genome already in the DB.
        new_nucl_dir = download_dir / "new_selected_nucls"
        new_nucl_dir.mkdir(parents=True, exist_ok=True)
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        from OP_database_tool import relative_symlink
        for gid in sorted(new_ids):
            src = nucl_dir / f"{gid}.fna"
            dst = new_nucl_dir / f"{gid}.fna"
            if not dst.exists():
                relative_symlink(dst, src)
        new_prot_dir = self._stage_selected_viral_prots(new_nucl_dir, prot_dir)

        logger.info(f"\nRunning ReLeaf to add {len(new_ids)} new viral genomes to database...")

        db_dir = existing_db['db_dir']
        config = existing_db['config']

        tree_methods = config.get('available_tree_methods', ['iqtree'])
        tree_data_types = config.get('available_data_types', ['CDS'])
        tree_method = tree_methods[0] if tree_methods else 'iqtree'
        tree_data = tree_data_types[0] if tree_data_types else 'CDS'

        releaf_output = self.output_dir / "releaf_update"

        self._run_releaf(
            database_dir=db_dir,
            input_genomes=None,
            output_dir=releaf_output,
            tree_method=tree_method,
            tree_data=tree_data,
            database_name=existing_db['clade_name'],
            annotator=config.get('annotator', 'prodigal'),
            annotation_dirs=(new_nucl_dir, new_prot_dir),
        )

        logger.info(f"\nUpdating database metadata...")
        self._update_taxon_database_metadata(
            db_dir=db_dir,
            added_accessions=sorted(new_ids)
        )

        logger.info("=" * 70)
        logger.info("TAXON UPDATE COMPLETE (viral)!")
        logger.info("=" * 70)
        logger.info(f"  Database: {existing_db['clade_name']}")
        logger.info(f"  Added genomes: {len(new_ids)}")
        logger.info(f"  Total genomes: {len(existing_accessions) + len(new_ids)}")

        self._save_final_status()
        return 0

    def _run_local_genomes_mode(self) -> int:
        """Build a tree + database from genomes already on disk (--genome-dir).

        Order is cheap-checks-first so nothing expensive precedes a knowable
        failure: DB-collision pre-flight, taxonomy resolution/validation,
        pre-QC genome count, then (skippable) QC, subsampling if oversized,
        OrthoPhyl, and database creation.
        """
        logger.info("\n" + "=" * 70)
        logger.info("LOCAL GENOME-INGEST MODE")
        logger.info("=" * 70)

        safe = self._default_run_name(self.clade_name)

        # ---- DB-collision pre-flight (before any compute) ----
        sys.path.insert(0, str(self.script_dir / "assembly_router"))
        try:
            from OP_database_tool import database_exists
        except ImportError as e:
            raise ImportError(f"Failed to import database_exists: {e}")

        existing = database_exists(self.clade_name, self.database_dir)
        if existing:
            logger.error(
                f"\n✗ Database already exists for clade '{self.clade_name}': {existing}")
            logger.error("  Use a different --clade-name, or remove the existing "
                          "database directory to rebuild.")
            return 1

        # ---- Taxonomy resolution ----
        taxonomy, is_routable = self._resolve_local_taxonomy()
        if not is_routable:
            logger.warning(f"  ⚠ Database '{self.clade_name}' will be created but is "
                            f"NOT NCBI-assigned and will not be matched by fully "
                            f"specified taxonomy queries.")

        # ---- Pre-QC genome count (fail in seconds, not after QC/OrthoPhyl) ----
        raw_candidates = []
        for ext in self._GENOME_EXTENSIONS:
            raw_candidates.extend(self.genome_dir.glob(f"*{ext}"))
        if len(raw_candidates) < 4:
            logger.error(
                f"\n❌ ERROR: --genome-dir has only {len(raw_candidates)} genome "
                f"file(s) (< 4 required for OrthoPhyl): {self.genome_dir}")
            return 1
        logger.info(f"  Found {len(raw_candidates)} genome file(s) in {self.genome_dir}")

        # ---- QC requires the gather script, unless explicitly skipped ----
        if not self.skip_qc and (not self.gather_script or not self.gather_script.exists()):
            logger.error(f"\n❌ ERROR: QC is enabled by default but no genome "
                          f"download/QC script is configured")
            logger.error(f"  Please provide --gather-script utils/gather_filter_asms.sh, "
                         f"or pass --skip-qc to skip QC")
            return 1

        local_dir = self.orthophyl_dir / "local_input" / safe

        if self.dry_run:
            logger.info(f"  [DRY RUN] Would stage genomes from {self.genome_dir}")
            logger.info(f"  [DRY RUN] Would QC: {not self.skip_qc}")
            logger.info(f"  [DRY RUN] Would build tree and create database "
                        f"'{self.clade_name}_db' (taxonomy_source=user_supplied, "
                        f"taxonomy={taxonomy!r})")
            self._save_final_status()
            return 0

        # ---- Stage: normalize every input to <stem>.fna, originals untouched ----
        if self._check_checkpoint(f"stage_local_{safe}") and self.resume:
            logger.info(f"  ✓ Staging already complete for {safe} (resuming)")
            staged_dir = local_dir / "assemblies_all.TMP"
        else:
            staged_dir = self._stage_local_genomes(local_dir / "assemblies_all.TMP")
            self._write_checkpoint(f"stage_local_{safe}")

        staged_files = (list(staged_dir.glob("*.fna")) + list(staged_dir.glob("*.fasta")))

        # --genome-dir has no NCBI taxid -- only the taxonomy-string source of
        # _checkm_taxon_candidates applies (None if taxonomy didn't resolve
        # against the local taxdump, i.e. is_routable is False above).
        checkm_taxon = self._checkm_taxon_candidates(taxonomy=taxonomy)

        # ---- Opt-in megatree: full-coverage partition -> per-subclade trees ----
        # -> graft, instead of subsampling to one tree. Mirrors
        # _run_taxon_create_mode's megatree fork: local mode has no query
        # (the whole --genome-dir IS the input), so every subclade is built
        # (or, with --megatree-lazy, registered) exactly like --taxon create
        # mode's all-query-less case. main()'s validation rejects
        # --skip-qc + --megatree together, so qc_applied is always True here.
        if self.megatree and len(staged_files) > self.max_tree_genomes:
            self._enforce_total_genome_ceiling(safe, len(staged_files))
            logger.info(f"  Genome count {len(staged_files)} > max_tree_genomes "
                        f"{self.max_tree_genomes}: building a full-coverage "
                        f"megatree (--megatree)")
            self._run_megatree(
                taxon_name=safe, raw_dir=staged_dir,
                query_assemblies=[], taxonomy=taxonomy,
                taxonomy_source='user_supplied', qc_applied=True,
                checkm_taxon=checkm_taxon)

            tree_dir = self.results_dir / "trees" / "orthophyl"
            tree_dir.mkdir(parents=True, exist_ok=True)
            # _run_megatree names the merged tree from taxon_name as given --
            # now the sanitized `safe` (NOT self.clade_name, which may
            # contain spaces/other chars that break path construction
            # downstream, e.g. subclade_partition.py's "{taxon}_N" naming
            # and gather_filter_asms.sh's `cd $wd`) -- match it here.
            merged_tree = tree_dir / f"{safe}_megatree.nwk"
            if merged_tree.exists():
                logger.info(f"  ✓ Published megatree: {merged_tree}")
            else:
                logger.warning(f"  ⚠ Megatree not found at expected location: {merged_tree}")

            logger.info("=" * 70)
            logger.info("LOCAL GENOME-INGEST MODE COMPLETE (megatree)!")
            logger.info("*** NOTE: clade name/taxonomy is user-supplied, not assigned "
                         "by NCBI ***")
            logger.info("=" * 70)
            logger.info(f"  Taxonomy routable: {is_routable}")
            self._save_final_status()
            return 0

        # ---- Oversized: diverse-subsample before QC ----
        qc_source_dir = local_dir
        if len(staged_files) > self.max_tree_genomes:
            logger.info(f"  Genome count {len(staged_files)} > max_tree_genomes "
                        f"{self.max_tree_genomes}: diverse-subsampling to "
                        f"{self.subsample_size} genomes")
            staged_dir = self._subsample_genomes(
                safe, staged_dir, self.subsample_size,
                must_keep_stems=self._must_keep_stems())
            staged_files = (list(staged_dir.glob("*.fna")) +
                             list(staged_dir.glob("*.fasta")))
            # Use a distinct qc/ dir -- reusing local_dir would re-stage the FULL
            # (pre-subsample) set into assemblies_all.TMP and QC everything.
            qc_source_dir = local_dir / "qc"

        # ---- QC (default on; --skip-qc bypasses it entirely) ----
        qc_applied = not self.skip_qc
        if self.skip_qc:
            logger.warning("  ⚠ --skip-qc: genomes will NOT be quality-checked "
                            "(no CheckM2 completeness/contamination/N50 filtering)")
            genomes_dir = staged_dir
        else:
            if self._check_checkpoint(f"qc_{safe}") and self.resume:
                logger.info(f"  ✓ QC already complete for {safe} (resuming)")
                genomes_dir = qc_source_dir / "genomes_to_keep"
            else:
                genomes_dir = self._qc_subclade(
                    qc_source_dir, staged_files, taxon_label=safe,
                    checkm_taxon=checkm_taxon)
                self._write_checkpoint(f"qc_{safe}")

        kept = list(genomes_dir.glob("*.fna")) + list(genomes_dir.glob("*.fasta"))
        if len(kept) < 4:
            logger.error(f"\n❌ ERROR: only {len(kept)} genomes remain "
                         f"(< 4 required for OrthoPhyl)")
            self._save_final_status()
            return 1
        logger.info(f"  Genomes proceeding to OrthoPhyl: {len(kept)}")

        # ---- OrthoPhyl ----
        orthophyl_output = self.output_dir / "orthophyl_run"
        if self._check_checkpoint(f"orthophyl_{safe}") and self.resume:
            logger.info(f"  ✓ OrthoPhyl already complete for {safe} (resuming)")
        else:
            self._run_orthophyl(
                input_dir=genomes_dir, output_dir=orthophyl_output,
                taxon_name=safe, assemblies=[])
            self._write_checkpoint(f"orthophyl_{safe}")

        # ---- Database ----
        logger.info(f"\nCreating database for {self.clade_name}...")
        if self._check_checkpoint(f"database_{safe}") and self.resume:
            logger.info(f"  ✓ Database already created for {safe} (resuming)")
        else:
            self._create_local_database(
                clade_name=self.clade_name,
                orthophyl_output=orthophyl_output,
                taxonomy=taxonomy,
                taxonomy_source='user_supplied',
                qc_applied=qc_applied,
                genomes_to_keep=genomes_dir,
                source_genome_dir=self.genome_dir)
            self._write_checkpoint(f"database_{safe}")

        # ---- Publish the tree into 03_results ----
        tree_dir = self.results_dir / "trees" / "orthophyl"
        tree_dir.mkdir(parents=True, exist_ok=True)
        tree_file = self._locate_species_tree(orthophyl_output)
        if tree_file.exists():
            published_tree = tree_dir / f"{safe}_phylogeny.nwk"
            shutil.copy(tree_file, published_tree)
            logger.info(f"  ✓ Published tree: {published_tree}")
            # Local genome-dir mode has no NCBI metadata -- geo figures rely
            # entirely on --geo-tsv (main()'s validation requires it with --geo).
            self._generate_geo_figures(published_tree, safe)
        else:
            logger.warning(f"  ⚠ Species tree not found at expected location: {tree_file}")

        logger.info("=" * 70)
        logger.info("LOCAL GENOME-INGEST MODE COMPLETE!")
        logger.info("*** NOTE: clade name/taxonomy is user-supplied, not assigned "
                     "by NCBI ***")
        logger.info("=" * 70)
        logger.info(f"  Database created: {self.clade_name}_db")
        logger.info(f"  Assemblies: {len(kept)}")
        logger.info(f"  QC applied: {qc_applied}")
        logger.info(f"  Taxonomy routable: {is_routable}")
        self._save_final_status()
        return 0

    @staticmethod
    def _accessions_from_dir(d: Path) -> List[str]:
        """Sorted list of genome stems (accessions) from a genomes_to_keep-style dir."""
        return sorted(
            p.stem for p in
            list(d.glob("*.fna")) + list(d.glob("*.fasta")))

    def _create_taxon_database(
        self,
        taxon_name: str,
        orthophyl_output: Path,
        gatherer,
        genomes_to_keep: Path,
        metadata_file: Optional[Path] = None,
        annotator: str = 'prodigal',
        qc_applied: bool = True,
        input_type: str = 'genomes',
    ):
        """Create database with taxon metadata.

        Accession metadata is derived from the QC-filtered ``genomes_to_keep/``
        directory produced by gather_filter_asms.sh (each ``.fna``/``.fasta``
        filename is an assembly accession). This records exactly the genomes
        that went into the tree, rather than the pre-QC NCBI candidate list.

        metadata_file (optional): all_asm_acc_metadata from the raw download,
        copied into the DB for later --geo figure use.

        qc_applied defaults True (the NCBI bacterial download path always runs
        CheckM2 via gather_filter_asms.sh); the viral download path has no QC
        step yet and passes False.

        input_type defaults 'genomes' (raw assemblies); the viral download
        path passes 'annotations' (pre-annotated CDS+protein directories).
        """
        # Get taxonomy from gatherer
        taxonomy = gatherer.get_taxonomy_string()

        # Create database entry
        self._create_database_entry(
            taxon_name=taxon_name,
            orthophyl_output=orthophyl_output,
            taxonomy=taxonomy,
            metadata_file=metadata_file,
            annotator=annotator,
            qc_applied=qc_applied,
            input_type=input_type,
        )

        # Update database config with taxon metadata. Must match
        # OP_database_tool.py's create_database_for_run/database_exists exactly
        # (clade_name.replace(' ', '_').replace('/', '_')) -- that's the
        # transform actually applied when the directory below was created;
        # without it, a taxon_name containing '/' would silently look up the
        # wrong (nonexistent) path and this metadata update would no-op.
        safe_taxon_name = taxon_name.replace(' ', '_').replace('/', '_')
        db_dir = self.database_dir / f"{safe_taxon_name}_db"
        if db_dir.exists():
            config_file = db_dir / "database_config.json"
            if config_file.exists():
                with open(config_file, 'r') as f:
                    config = json.load(f)

                # Derive the accession list from the QC-filtered genomes.
                accessions = self._accessions_from_dir(genomes_to_keep)

                # Add taxon metadata
                config['source_taxon_name'] = taxon_name
                config['source_taxid'] = gatherer.taxid
                config['source_rank'] = gatherer.taxon_rank
                config['assembly_accessions'] = accessions
                config['n_assemblies_at_creation'] = len(accessions)
                config['last_updated'] = datetime.now().isoformat()

                # Save updated config
                with open(config_file, 'w') as f:
                    json.dump(config, f, indent=2)

                logger.info(f"  ✓ Updated database metadata with taxon info")

    def _create_local_database(
        self,
        clade_name: str,
        orthophyl_output: Path,
        taxonomy: str,
        taxonomy_source: str,
        qc_applied: bool,
        genomes_to_keep: Path,
        source_genome_dir: Path,
    ):
        """Create database for local genome-ingest mode.

        Unlike _create_taxon_database, there is no gatherer/taxid -- the clade
        name/taxonomy is user-supplied (or resolved offline against the local
        taxdump, see _resolve_local_taxonomy). source_taxon_name is still set to
        clade_name so a later `--taxon <same name> --update-existing` run finds
        this database (_check_existing_taxon_database matches on it).
        """
        self._create_database_entry(
            taxon_name=clade_name,
            orthophyl_output=orthophyl_output,
            taxonomy=taxonomy,
            taxonomy_source=taxonomy_source,
            qc_applied=qc_applied,
            annotator=self.annotator,
        )

        # Must match OP_database_tool.py's clade_name.replace(' ', '_').replace(
        # '/', '_') exactly -- see _create_taxon_database's identical comment.
        safe_clade_name = clade_name.replace(' ', '_').replace('/', '_')
        db_dir = self.database_dir / f"{safe_clade_name}_db"
        config_file = db_dir / "database_config.json"
        if not config_file.exists():
            return
        with open(config_file, 'r') as f:
            config = json.load(f)

        accessions = self._accessions_from_dir(genomes_to_keep)

        config['source_taxon_name'] = clade_name
        config['source_taxid'] = None
        config['source_rank'] = None
        # Relative to db_dir, matching OP_database_tool.py's convention -- so
        # this survives a different bind-mount mapping than at creation time
        # (see assembly_router.py's _load_single_database, which resolves it
        # against db_dir).
        config['source_genome_dir'] = os.path.relpath(
            source_genome_dir.resolve(), db_dir.resolve())
        config['assembly_accessions'] = accessions
        config['n_assemblies_at_creation'] = len(accessions)
        config['last_updated'] = datetime.now().isoformat()

        with open(config_file, 'w') as f:
            json.dump(config, f, indent=2)

        logger.info(f"  ✓ Updated database metadata with local genome-ingest info")
    
    def _update_taxon_database_metadata(
        self,
        db_dir: Path,
        added_accessions: List[str]
    ):
        """Update database metadata after adding new assemblies.

        added_accessions are the accessions that actually entered ReLeaf (i.e.
        survived QC), so the config reflects the true DB contents.
        """
        config_file = db_dir / "database_config.json"
        if not config_file.exists():
            logger.warning(f"  ⚠ Config file not found: {config_file}")
            return

        with open(config_file, 'r') as f:
            config = json.load(f)

        # Update metadata (dedupe in case an accession was somehow already listed)
        existing_accessions = config.get('assembly_accessions', [])
        merged = existing_accessions + [
            a for a in added_accessions if a not in set(existing_accessions)]
        config['assembly_accessions'] = merged
        config['last_updated'] = datetime.now().isoformat()
        config['n_genomes'] = len(config['assembly_accessions'])
        
        # Save updated config
        with open(config_file, 'w') as f:
            json.dump(config, f, indent=2)
        
        logger.info(f"  ✓ Updated database metadata")
        logger.info(f"    Total assemblies: {len(config['assembly_accessions'])}")
    
    def _save_final_status(self):
        """Save final pipeline status."""
        self.pipeline_status['end_time'] = datetime.now().isoformat()
        self.pipeline_status['dry_run'] = self.dry_run
        status_file = self.output_dir / "pipeline_status.json"
        
        with open(status_file, 'w') as f:
            json.dump(self.pipeline_status, f, indent=2)
        
        if self.dry_run:
            logger.info(f"\n[DRY RUN] Pipeline status would be saved to: {status_file}")
        else:
            logger.info(f"\nPipeline status saved: {status_file}")


def main():
    parser = argparse.ArgumentParser(
        description="OrthoPhyl Pipeline Wrapper - Automated routing and phylogenetic placement",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage
  python orthophyl_pipeline_wrapper.py \\
      --input assemblies.tsv \\
      --database-dir databases/ \\
      --output-dir results/ \\
      --threads 32
  
  # With genome downloading
  python orthophyl_pipeline_wrapper.py \\
      --input assemblies.tsv \\
      --database-dir databases/ \\
      --output-dir results/ \\
      --gather-script utils/gather_filter_asms.sh \\
      --threads 32
  
  # Initial setup with database creation
  python orthophyl_pipeline_wrapper.py \\
      --input assemblies.tsv \\
      --database-dir databases/ \\
      --output-dir results/ \\
      --orthophyl-runs orthophyl_runs.tsv \\
      --threads 32
  
  # Resume from checkpoint
  python orthophyl_pipeline_wrapper.py \\
      --input assemblies.tsv \\
      --database-dir databases/ \\
      --output-dir results/ \\
      --resume

  # Build a database from genomes already on disk (QC runs by default; the
  # clade name/taxonomy here is user-supplied, not assigned by NCBI, unless
  # --clade-name happens to resolve against the NCBI taxdump)
  python orthophyl_pipeline_wrapper.py \\
      --genome-dir my_isolates/ \\
      --clade-name MyNovelClade \\
      --database-dir databases/ \\
      --gather-script utils/gather_filter_asms.sh \\
      --threads 32
        """
    )

    # Mode selection: batch mode (--input) vs taxon mode (--taxon)
    mode_group = parser.add_mutually_exclusive_group(required=True)
    mode_group.add_argument(
        '--input',
        help='Input TSV: assembly_path, taxonomy, [id]. For batch mode.'
    )
    mode_group.add_argument(
        '--taxon',
        help='Taxon name for auto-gather mode (e.g., "Methylorubrum"). For taxon mode.'
    )
    mode_group.add_argument(
        '--genome-dir',
        help='Directory of genome FASTAs already on disk (.fna/.fa/.fasta, optionally '
             '.gz). Builds a tree and database under --clade-name, QC-ing by default. '
             'For local genome-ingest mode.'
    )

    core_group = parser.add_argument_group(
        'Core', 'Where things are and where output goes')
    core_group.add_argument(
        '--database-dir',
        required=True,
        help='Directory containing *_db databases, flat or (for megatree '
             'backbone/subclade DBs) one level nested under a parent-taxon '
             'grouping dir, e.g. <database-dir>/<Taxon>/<Taxon>_1_db'
    )
    core_group.add_argument(
        '--output-dir',
        help='Output directory for all results (default: <database-dir>/.pipeline_runs/<taxon>_<timestamp>, '
             'where <taxon> is the --taxon name, "TaxID<num>" for a numeric TaxID, or "run" for batch mode). '
             'With --resume and no --output-dir, the newest prior run dir matching that '
             'same <taxon>_* pattern under .pipeline_runs/ is reused automatically instead '
             'of starting a fresh timestamped run'
    )

    run_control_group = parser.add_argument_group(
        'Run control', 'Checkpointing, resuming, and dry-running a pipeline invocation')
    run_control_group.add_argument(
        '--resume',
        action='store_true',
        help='Resume from last checkpoint. If --output-dir is also omitted, automatically '
             'resumes the newest prior run dir for this taxon/clade under '
             '<database-dir>/.pipeline_runs/ (falls back to a fresh run with a warning if '
             'none is found); pass --output-dir explicitly to resume a specific one'
    )
    run_control_group.add_argument(
        '--dry-run',
        action='store_true',
        help='Show what would be executed without running anything'
    )
    run_control_group.add_argument(
        '--skip-download',
        action='store_true',
        help='Skip genome downloading (use existing genomes)'
    )
    run_control_group.add_argument(
        '--update-existing',
        action='store_true',
        help='Update existing database with new assemblies (taxon mode only)'
    )

    performance_group = parser.add_argument_group(
        'Performance', 'CPU/RAM tradeoffs')
    performance_group.add_argument(
        '--threads',
        type=int,
        default=8,
        help='Number of threads (default: 8)'
    )
    performance_group.add_argument(
        '--low-ram',
        action='store_true',
        help='Use reduced memory mode for CheckM2 (passes --lowmem to gather_filter_asms.sh; '
             'no effect under --qc-tool checkm1, use --gplace-max-memory instead)'
    )
    performance_group.add_argument(
        '--checkm-threads',
        type=int,
        default=None,
        help="Threads for CheckM's internal search -- CheckM2's DIAMOND call or CheckM1's "
             "marker-ID (overrides auto-sizing from available RAM; independent of --threads, "
             "since DIAMOND's memory scales heavily with thread count separately from --low-ram)"
    )
    performance_group.add_argument(
        '--use-bbmap',
        action='store_true',
        help='Use bbmap statswrapper instead of CheckM for genome statistics (faster, less RAM, but no completeness/contamination filtering)'
    )
    performance_group.add_argument(
        '--qc-tool',
        choices=['checkm1', 'checkm2'],
        default=None,
        help="Genome QC engine (passed to gather_filter_asms.sh's --qc-tool). Default: let "
             "gather_filter_asms.sh auto-pick (CheckM1+gPlace if 'checkm' is on PATH, else "
             "CheckM2) so a CheckM2-only container keeps working unchanged. CheckM1 avoids "
             "DIAMOND's unbounded per-block memory spikes but is slower and restores a real "
             "duplication_ratio metric that CheckM2 could not compute (CheckM2 always wrote "
             "a 0.00 placeholder) -- existing --max-dup/--max-contam-style thresholds can now "
             "flag genomes CheckM2 never would."
    )
    performance_group.add_argument(
        '--gplace-max-memory',
        type=str,
        default=None,
        help="CheckM1-only: value for checkm lineage_wf's --gplace_max_memory (e.g. '3G'). "
             "This is a SOFT hint, not an enforced cap -- empirically ~2-3x overshoot observed "
             "(a 3G cap peaked at 8.68GB on a 15GB-RAM host). Default: let "
             "gather_filter_asms.sh auto-size it from available RAM. Ignored under CheckM2."
    )
    performance_group.add_argument(
        '--checkm-marker-set',
        choices=['auto', 'reps', 'lineage', 'taxon'],
        default=None,
        help="CheckM1-only: how to pick each genome's marker set, passed to "
             "gather_filter_asms.sh's --checkm-marker-set. 'lineage' is today's "
             "behavior (checkm lineage_wf placing every genome -- the memory-"
             "hungry gPlace step). 'reps' places only --checkm-reps diverse "
             "MASH representatives and copies each rep's marker-set chain onto "
             "its nearest non-rep genomes, rescuing (re-placing) any genome "
             "that comes up short under its borrowed set. 'auto' (the gather "
             "script's own default) tries 'reps' and falls back to 'lineage' "
             "whole-input if the reps disagree on a marker set -- the safety "
             "net for a deep/heterogeneous clade (e.g. a class containing "
             "multiple valid marker sets, like Rickettsiales within "
             "Alphaproteobacteria) where nearest-rep borrowing would be wrong. "
             "'taxon' instead runs checkm taxonomy_wf against the most "
             "specific --checkm-taxon-min-genomes-qualifying named taxon "
             "(computed automatically from the resolved NCBI/GTDB lineage) -- "
             "coarser than 'reps'/'auto', explicit opt-in only. Default: let "
             "gather_filter_asms.sh auto-pick ('auto'). Rejected together "
             "with --qc-tool checkm2 / --use-bbmap (CheckM2 has no marker-"
             "set-selection concept; bbmap skips CheckM entirely)."
    )
    performance_group.add_argument(
        '--checkm-reps',
        type=int,
        default=None,
        help="CheckM1 'reps'/'auto' marker-set modes only: how many diverse "
             "MASH representatives to place with real checkm lineage_wf "
             "(default: gather_filter_asms.sh's own default, 10)."
    )
    performance_group.add_argument(
        '--checkm-taxon-min-genomes',
        type=int,
        default=None,
        help="CheckM1 'taxon' marker-set mode only: minimum genome count a "
             "named CheckM taxon_list entry must have to qualify as this "
             "build's marker set (default: gather_filter_asms.sh's own "
             "default, 20). Falls back to 'auto' if no candidate qualifies."
    )
    performance_group.add_argument(
        '--ani-shortlist',
        type=int,
        default=20,
        help='Passed to every OrthoPhyl.sh run as -n/--num_OF_annots, capped to the '
             'input genome count minus 1 so the MASH-shortlist/HMM-building branch '
             '(ANI_ORTHOFINDER_TO_ALL_SEQS) always fires, even for small inputs -- '
             'without it, a database built from too few genomes never gets HMMs and '
             'can never be ReLeaf\'d onto. Matches OrthoPhyl.sh\'s own ANI_shortlist '
             'default. Default 20.'
    )

    tree_group = parser.add_argument_group(
        'Tree building', 'Species-tree method and IQ-TREE ModelFinder speed controls '
                          '(OrthoPhyl builds only -- ReLeaf placement is unaffected)')
    tree_group.add_argument(
        '--tree-method',
        choices=['iqtree', 'fasttree', 'both'],
        default='iqtree',
        help='Species-tree program(s) passed to OrthoPhyl.sh -p (default: iqtree). '
             'fasttree is much faster but ReLeaf cannot yet extend a FastTree '
             'species tree (functions_addem.sh\'s ADD_2_fasttree is unfinished) -- '
             'use "both" if you need a ReLeaf-compatible IQ-TREE tree alongside it.'
    )
    tree_group.add_argument(
        '--iqtree-model',
        help='Fix the IQ-TREE substitution model (e.g. GTR+F+G4) instead of running '
             'ModelFinder, which is the single biggest IQ-TREE speedup for large '
             'alignments. Mutually exclusive with --iqtree-mset. Requires '
             '--tree-method iqtree or both.'
    )
    tree_group.add_argument(
        '--iqtree-mset',
        help='Restrict ModelFinder to this comma-separated model set (IQ-TREE\'s '
             '--mset), e.g. "GTR" or "HKY,GTR", instead of testing every model. '
             'Mutually exclusive with --iqtree-model. Requires --tree-method '
             'iqtree or both.'
    )
    tree_group.add_argument(
        '--iqtree-fast',
        action='store_true',
        help='Pass IQ-TREE\'s --fast (reduced-search quick mode). Requires '
             '--tree-method iqtree or both. IQ-TREE refuses to combine --fast '
             'with UltraFast Bootstrap (-B/-bb), and the default '
             'IQtree_CDS_speciestree_options always includes "-B 1000" -- so '
             'this also requires --iqtree-options without -B/-bb (e.g. '
             '--iqtree-options "--symtest --lmap 2000 -t PARS --ninit 2").'
    )
    tree_group.add_argument(
        '--iqtree-options',
        help='Replace the default IQ-TREE species-tree argument string '
             '(control_file.defaults\' IQtree_CDS_speciestree_options, normally '
             '"--lmap 2000 --symtest -B 1000 -t PARS --ninit 2") outright, e.g. to '
             'drop --symtest/-B 1000 for a faster run. --iqtree-model/--iqtree-mset/'
             '--iqtree-fast are still appended after this string. Requires '
             '--tree-method iqtree or both.'
    )

    viral_group = parser.add_argument_group(
        'Viral annotation', 'VADR -> VIGOR4 annotation for raw eukaryotic viral '
                             'genome assemblies, instead of Prodigal. Only '
                             '--genome-dir is supported right now -- NCBI viral '
                             'annotation download is not yet implemented.')
    viral_group.add_argument(
        '--annotator',
        choices=['prodigal', 'viral'],
        default='prodigal',
        help='Annotator to run on raw genomes (default: prodigal). "viral" runs '
             'VADR, falling back to VIGOR4 when no VADR model library classifies '
             'the genome. Only supported with --genome-dir.'
    )
    viral_group.add_argument(
        '--vadr-models',
        help='Ordered, space-separated "DIR[:MKEY] DIR[:MKEY] ..." list of VADR '
             'model library directories to try. Required with --annotator viral.'
    )
    viral_group.add_argument(
        '--vigor-db',
        default='auto',
        help='VIGOR_DB reference database name, or "auto" to pick one '
             'automatically via diamond blastx against pooled reference '
             'proteins (default: auto).'
    )
    viral_group.add_argument(
        '--vigor-db-dir',
        type=Path,
        help='Path to VIGOR_DB\'s Reference_DBs directory. Required with '
             '--annotator viral.'
    )

    gather_group = parser.add_argument_group(
        'Gather / QC', 'Genome downloading and quality-control options')
    gather_group.add_argument(
        '--gather-script',
        help='Path to gather_filter_asms.sh for genome downloading '
             '(default: utils/gather_filter_asms.sh next to this script)'
    )
    gather_group.add_argument(
        '--orthophyl-runs',
        help='TSV for initial database creation (if databases don\'t exist)'
    )
    gather_group.add_argument(
        '--must-keep',
        help='Accessions that MUST survive QC or the run aborts with a clear per-metric '
             'report. Supply either a comma-separated list (e.g. GCF_000...,GCF_001...) '
             'or a path to a file with one accession per line.'
    )
    gather_group.add_argument(
        '--keep-failing-query',
        action='store_true',
        help='Let query/input genomes that fail QC through with a loud warning instead '
             'of aborting (default: a query genome failing QC aborts the run).'
    )
    gather_group.add_argument(
        '--skip-qc',
        action='store_true',
        help='Skip CheckM2 QC on --genome-dir genomes (default: QC runs). Use this '
             'only for genomes you have already quality-checked. Not yet supported '
             'together with --megatree.'
    )

    taxon_group = parser.add_argument_group(
        'Taxon mode', 'Only meaningful with --taxon')
    taxon_group.add_argument(
        '--taxon-rank',
        choices=['species', 'genus', 'family', 'order', 'class', 'phylum'],
        help='Taxonomic rank for --taxon query (default: auto-detect)'
    )

    local_genome_group = parser.add_argument_group(
        'Local genome-ingest mode', 'Only meaningful with --genome-dir')
    local_genome_group.add_argument(
        '--clade-name',
        help='Required with --genome-dir. Names the clade/database. Auto-resolved '
             'against the local NCBI taxdump when it is a real taxon; otherwise the '
             'database is built under this name and NOTE: it was not assigned by '
             'NCBI (use --clade-taxonomy for a full, routable lineage).'
    )
    local_genome_group.add_argument(
        '--clade-taxonomy',
        help='Optional escape hatch: a full GTDB taxonomy string '
             '(e.g. "d__Bacteria;p__...;g__MyClade"), used verbatim. Needed only '
             'when --clade-name does not resolve to a known NCBI taxon and you '
             'know the real lineage.'
    )
    local_genome_group.add_argument(
        '--clade-rank',
        choices=list(PipelineWrapper._GTDB_RANK_LETTERS),
        default='g',
        help='Rank letter at which an unresolvable --clade-name is attached '
             '(GTDB single-letter rank, d..s). Default: g (genus).'
    )

    large_taxon_group = parser.add_argument_group(
        'Large-taxon handling', 'Capping tree size for oversized taxa (default: diverse subsampling)')
    large_taxon_group.add_argument(
        '--max-tree-genomes',
        type=int,
        default=2000,
        help='Regular single-tree ceiling. When a taxon downloads more raw genomes '
             'than this, the default behavior is to build ONE tree from a diverse '
             'MASH subsample of --subsample-size genomes (greedy max-min; query '
             'genomes are always kept). Default 2000.'
    )
    large_taxon_group.add_argument(
        '--subsample-size',
        type=int,
        default=500,
        help='Target genome count when a taxon exceeds --max-tree-genomes: a MASH '
             'greedy max-min diverse subset of this size is used to build one tree. '
             'Sketches genomes linearly (no O(n^2) matrix), so it scales to very '
             'large taxa. Default 500.'
    )
    large_taxon_group.add_argument(
        '--max-total-genomes',
        type=int,
        default=25000,
        help='Guardrail for the opt-in per-subclade partition/megatree path only. '
             'Partitioning builds an all-vs-all distance array that grows O(n^2) in '
             'both time and memory (~8 hours and ~22 GB RAM at 75k genomes; '
             'measured), so it is refused above this ceiling. The default subsample '
             'path never builds this array and is unaffected. Default 25000.'
    )

    megatree_group = parser.add_argument_group(
        'Megatree (opt-in, --megatree)', 'Full-coverage partition/graft strategy for oversized taxa')
    megatree_group.add_argument(
        '--megatree',
        action='store_true',
        help='Opt-in large-taxon strategy: instead of subsampling an oversized taxon '
             'to one tree, partition the raw set into size-bounded subclades '
             '(--subclade-size each), build a full tree per subclade, build a small '
             'BACKBONE tree from --backbone-reps diverse reps per subclade, and graft '
             'each subclade tree onto its reps -> one merged tree containing every '
             'genome. High-support bipartition disagreements are flagged (not '
             'resolved). Enforces --max-total-genomes. Overrides the default subsample. '
             'Supported with --genome-dir (local mode has no query, so every subclade '
             'is built/registered immediately, like --taxon create mode); not '
             'combinable with --genome-dir --skip-qc.'
    )
    megatree_group.add_argument(
        '--backbone-reps',
        type=int,
        default=5,
        help='Megatree only: number of diverse representatives each subclade '
             'contributes to the backbone tree (min(subclade_size, this)); '
             'guarantees every subclade several backbone anchors. Default 5.'
    )
    megatree_group.add_argument(
        '--subclade-size',
        type=int,
        default=150,
        help='Megatree only: per-subclade genome ceiling passed to the partitioner '
             '(--max-size). Distinct from --max-tree-genomes (the single-tree '
             'ceiling). Default 150.'
    )
    megatree_group.add_argument(
        '--conflict-min-support',
        type=int,
        default=90,
        help='Megatree only: support threshold for flagging a bipartition conflict '
             'between a subclade tree and the backbone (0-100 scale, e.g. IQ-TREE '
             'UFBoot). Default 90.'
    )
    megatree_group.add_argument(
        '--megatree-lazy',
        action='store_true',
        help='Implies --megatree. Subclades with NO query at partition time are only '
             'REGISTERED (built=false placeholder: sketch, members, and source dir '
             'recorded) instead of built immediately. A later run whose query '
             'MASH-matches an unbuilt subclade builds it on demand, then ReLeafs. '
             'Lets an oversized taxon be partitioned once and covered incrementally. '
             'Default off (every subclade is built eagerly).'
    )
    megatree_group.add_argument(
        '--megatree-hmm-reuse',
        action='store_true',
        help='Implies --megatree. Gives every subclade the BACKBONE run\'s orthogroup '
             'HMMs (via OrthoPhyl.sh --hmm-assign-dir) instead of each subclade '
             'running its own independent OrthoFinder orthogroup inference -- '
             'each subclade still computes its OWN alignment/trim/tree model. '
             'Requires building the backbone BEFORE any subclade (reordered from '
             'the default --megatree flow), so it is opt-in rather than silently '
             'changing --megatree\'s existing runtime shape. Default off. Genes a '
             'subclade has that match none of the backbone\'s HMMs are, by '
             'OrthoPhyl.sh\'s own default, routed through a real OrthoFinder run '
             'of their own (see --megatree-hmm-reuse-skip-leftover to disable).'
    )
    megatree_group.add_argument(
        '--megatree-hmm-reuse-skip-leftover',
        action='store_true',
        help='Implies --megatree. Only meaningful with --megatree-hmm-reuse. Passes '
             'OrthoPhyl.sh --skip-hmm-assign-leftover for every subclade build, '
             'restoring the old behavior of dropping genes that match none of the '
             'backbone\'s HMMs instead of running a real OrthoFinder pass on them. '
             'Default off.'
    )
    megatree_group.add_argument(
        '--placement',
        choices=['subclade', 'backbone'],
        default='subclade',
        help='Megatree only: when a query taxonomy-matches a megatree parent whose '
             'subclades and backbone share the same taxonomy string, "subclade" '
             '(default) routes to the MASH-nearest dense subclade for the best '
             'local resolution; "backbone" routes to the sparse overview tree '
             'instead. Threaded to assembly_router.py --placement.'
    )

    geo_group = parser.add_argument_group(
        'Geographic figures (opt-in, --geo)',
        'Auto-generate a country-annotated tree + world map per published tree')
    geo_group.add_argument(
        '--geo',
        action='store_true',
        help='Auto-generate a country-annotated tree, a world map (with lines '
             'joining the --geo-top-k closest cross-country genome pairs by '
             'patristic distance), and a geo-vs-patristic-distance scatter/'
             'density figure for every tree this run publishes. Uses NCBI '
             'geo_loc_name metadata where available; --genome-dir mode has no '
             'such metadata and requires --geo-tsv. Figure generation failures '
             'are logged as warnings and do not fail the run; a missing '
             'matplotlib IS fatal at startup.'
    )
    geo_group.add_argument(
        '--geo-tsv',
        type=Path,
        default=None,
        help='Implies --geo. Optional genome_id<TAB>location TSV supplying '
             'sample locations (required with --genome-dir, since local mode '
             'has no NCBI metadata). Overrides NCBI metadata per-genome when '
             'both are present.'
    )
    geo_group.add_argument(
        '--geo-top-k',
        type=int,
        default=100,
        help='Implies --geo. Number of closest cross-country genome pairs (by '
             'patristic distance) to draw as lines on the world map. Default 100.'
    )
    geo_group.add_argument(
        '--geo-format',
        choices=['png', 'svg', 'pdf'],
        default='png',
        help='Only used with --geo. Image format for the generated tree/map '
             'figures. Default png.'
    )
    geo_group.add_argument(
        '--geo-highlight',
        type=str,
        default=None,
        help='Implies --geo. Comma-separated genome ID list, or a path to a '
             'file with one ID per line, to star/highlight on the tree, the '
             'overview map, and a dedicated query-centric map. In batch '
             '(--input) mode this is UNIONED with the run\'s own routed '
             'query assemblies, which are highlighted by default with no '
             'flag needed; --taxon/--genome-dir runs have no routed '
             'queries, so this is their only way to highlight genomes.'
    )
    geo_group.add_argument(
        '--geo-query-top-k',
        type=int,
        default=25,
        help='Implies --geo. Per highlighted/query genome, number of its '
             'nearest genomes (any country, same-country included) to draw '
             'lines to on the dedicated query-centric map. Default 25.'
    )
    geo_group.add_argument(
        '--geo-scatter-max-pairs',
        type=int,
        default=200000,
        help='Implies --geo. Cap on genome pairs plotted in the geo-vs-'
             'patristic-distance scatter/density figure. Above this, the '
             'full all-pairs set is randomly (reproducibly) subsampled '
             'rather than enumerated in full. Default 200000.'
    )
    geo_group.add_argument(
        '--geo-ror',
        action='store_true',
        help='Does NOT imply --geo (it affects metadata gathering, not '
             'figure rendering). During NCBI genome download, look up each '
             'submitting organization\'s physical location via the ROR API '
             'and flag samples whose lat_lon matches the submitter\'s own '
             'coordinates/country (a common data-entry leak) in '
             'all_asm_acc_metadata / geo_provenance_report.tsv. Network '
             'calls are cached; failures are logged and non-fatal.'
    )

    low_importance_group = parser.add_argument_group('Low importance')
    low_importance_group.add_argument(
        '-v', '--verbose',
        action='count',
        default=0,
        help='Verbose output: -v shows stdout from subprocesses, -vv shows stdout and stderr'
    )

    args = parser.parse_args()

    # Megatree-only boolean flags imply --megatree -- without this, passing
    # e.g. --megatree-lazy alone silently does nothing (every internal check
    # gates on self.megatree). --placement is deliberately excluded: it
    # routes future queries against ANY existing megatree-shaped DB
    # (including ones from prior runs), not behavior gated on self.megatree
    # for this run.
    if not args.megatree and (args.megatree_lazy or args.megatree_hmm_reuse
                               or args.megatree_hmm_reuse_skip_leftover):
        implied_by = [name for name, val in [
            ('--megatree-lazy', args.megatree_lazy),
            ('--megatree-hmm-reuse', args.megatree_hmm_reuse),
            ('--megatree-hmm-reuse-skip-leftover', args.megatree_hmm_reuse_skip_leftover),
        ] if val]
        logger.info(f"  {' / '.join(implied_by)} given without --megatree -- "
                    f"implying --megatree.")
        args.megatree = True

    # --geo-tsv/--geo-top-k/--geo-highlight/--geo-query-top-k/
    # --geo-scatter-max-pairs imply --geo, same pattern as the megatree
    # flags above.
    if not args.geo and (args.geo_tsv is not None or args.geo_top_k != 100
                          or args.geo_highlight is not None
                          or args.geo_query_top_k != 25
                          or args.geo_scatter_max_pairs != 200000):
        implied_by = [name for name, val in [
            ('--geo-tsv', args.geo_tsv is not None),
            ('--geo-top-k', args.geo_top_k != 100),
            ('--geo-highlight', args.geo_highlight is not None),
            ('--geo-query-top-k', args.geo_query_top_k != 25),
            ('--geo-scatter-max-pairs', args.geo_scatter_max_pairs != 200000),
        ] if val]
        logger.info(f"  {' / '.join(implied_by)} given without --geo -- "
                    f"implying --geo.")
        args.geo = True

    # Validate argument combinations (mutually_exclusive_group handles --input vs --taxon vs --genome-dir)
    if args.gplace_max_memory and not re.match(r'^\d+(\.\d+)?[MG]$', args.gplace_max_memory):
        parser.error("--gplace-max-memory must look like '3G' or '512M' "
                      "(checkm lineage_wf's --gplace_max_memory format).")
    if args.gplace_max_memory and args.qc_tool == 'checkm2':
        parser.error("--gplace-max-memory has no effect under --qc-tool checkm2 "
                      "(it configures CheckM1's gPlace step). Drop --qc-tool "
                      "checkm2, or drop --gplace-max-memory.")
    checkm_marker_set_flags_set = any([
        args.checkm_marker_set is not None,
        args.checkm_reps is not None,
        args.checkm_taxon_min_genomes is not None,
    ])
    if checkm_marker_set_flags_set and args.qc_tool == 'checkm2':
        parser.error("--checkm-marker-set/--checkm-reps/--checkm-taxon-min-genomes "
                      "have no effect under --qc-tool checkm2 (CheckM2 has no "
                      "marker-set-selection concept -- it always uses DIAMOND). "
                      "Drop --qc-tool checkm2, or drop these flags.")
    if checkm_marker_set_flags_set and args.use_bbmap:
        parser.error("--checkm-marker-set/--checkm-reps/--checkm-taxon-min-genomes "
                      "have no effect under --use-bbmap (bbmap skips CheckM "
                      "entirely). Drop --use-bbmap, or drop these flags.")
    if args.update_existing and not args.taxon:
        parser.error("--update-existing requires --taxon mode.")
    if args.genome_dir and not args.clade_name:
        parser.error("--clade-name is required with --genome-dir.")
    if args.genome_dir and args.megatree and args.skip_qc:
        parser.error("--skip-qc is not yet supported with --megatree "
                      "--genome-dir (every subclade/backbone build QCs its "
                      "own genomes). Drop --skip-qc, or use --megatree "
                      "without --skip-qc.")
    if args.genome_dir and args.geo and not args.geo_tsv:
        parser.error("--genome-dir --geo requires --geo-tsv (local mode has "
                      "no NCBI geo_loc_name metadata to fall back on).")
    iqtree_flags_given = any([args.iqtree_model, args.iqtree_mset, args.iqtree_fast,
                               args.iqtree_options])
    if args.tree_method == 'fasttree' and iqtree_flags_given:
        parser.error("--iqtree-model/--iqtree-mset/--iqtree-fast/--iqtree-options "
                      "require --tree-method iqtree or both (not fasttree).")
    if args.iqtree_model and args.iqtree_mset:
        parser.error("--iqtree-model and --iqtree-mset are mutually exclusive -- "
                      "a fixed model skips ModelFinder, so there is nothing for "
                      "--mset to constrain.")
    if args.iqtree_fast:
        effective_base = (args.iqtree_options if args.iqtree_options is not None
                           else PipelineWrapper._DEFAULT_IQTREE_CDS_OPTIONS)
        if set(effective_base.split()) & {'-B', '-bb'}:
            parser.error(
                "--iqtree-fast is incompatible with UltraFast Bootstrap (-B/-bb) "
                "-- IQ-TREE refuses to run --fast together with -B/-bb. The "
                "default IQtree_CDS_speciestree_options includes \"-B 1000\", "
                "so --iqtree-fast alone always crashes. Pass --iqtree-options "
                "without -B/-bb, e.g. --iqtree-options \"--symtest --lmap 2000 "
                "-t PARS --ninit 2\", to use --iqtree-fast.")

    # Configure logging based on verbosity
    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)
        logger.setLevel(logging.DEBUG)
    
    # Create and run wrapper
    wrapper = PipelineWrapper(
        input_file=args.input,
        database_dir=args.database_dir,
        output_dir=args.output_dir,
        threads=args.threads,
        gather_script=args.gather_script,
        orthophyl_runs_tsv=args.orthophyl_runs,
        resume=args.resume,
        skip_download=args.skip_download,
        dry_run=args.dry_run,
        verbose=args.verbose,
        low_ram=args.low_ram,
        use_bbmap=args.use_bbmap,
        checkm_threads=args.checkm_threads,
        qc_tool=args.qc_tool,
        gplace_max_memory=args.gplace_max_memory,
        checkm_marker_set=args.checkm_marker_set,
        checkm_reps=args.checkm_reps,
        checkm_taxon_min_genomes=args.checkm_taxon_min_genomes,
        must_keep=args.must_keep,
        keep_failing_query=args.keep_failing_query,
        ani_shortlist=args.ani_shortlist,
        tree_method=args.tree_method,
        iqtree_model=args.iqtree_model,
        iqtree_mset=args.iqtree_mset,
        iqtree_fast=args.iqtree_fast,
        iqtree_options=args.iqtree_options,
        taxon=args.taxon,
        taxon_rank=args.taxon_rank,
        update_existing=args.update_existing,
        max_tree_genomes=args.max_tree_genomes,
        max_total_genomes=args.max_total_genomes,
        subsample_size=args.subsample_size,
        megatree=args.megatree,
        backbone_reps=args.backbone_reps,
        subclade_size=args.subclade_size,
        conflict_min_support=args.conflict_min_support,
        megatree_lazy=args.megatree_lazy,
        megatree_hmm_reuse=args.megatree_hmm_reuse,
        megatree_hmm_reuse_skip_leftover=args.megatree_hmm_reuse_skip_leftover,
        placement=args.placement,
        genome_dir=args.genome_dir,
        clade_name=args.clade_name,
        clade_rank=args.clade_rank,
        clade_taxonomy=args.clade_taxonomy,
        skip_qc=args.skip_qc,
        annotator=args.annotator,
        vadr_model_libs=args.vadr_models,
        vigor_db=args.vigor_db,
        vigor_db_dir=args.vigor_db_dir,
        geo=args.geo,
        geo_tsv=args.geo_tsv,
        geo_top_k=args.geo_top_k,
        geo_format=args.geo_format,
        geo_highlight=args.geo_highlight,
        geo_query_top_k=args.geo_query_top_k,
        geo_ror=args.geo_ror,
        geo_scatter_max_pairs=args.geo_scatter_max_pairs,
    )

    return wrapper.run()


if __name__ == "__main__":
    sys.exit(main())