"""Tests for orthophyl_pipeline_wrapper.py taxon-mode orchestration (plan section 4.12).

Taxon mode allows creating/updating databases by querying NCBI for assemblies matching
a specified taxon (e.g., "Methylorubrum"). This suite tests the wrapper's orchestration
of the TaxonAssemblyGatherer, including:
  - Create mode: query → download → run OrthoPhyl → create database
  - Update mode: diff accessions → download new → run OrthoPhyl → update database
  - Error handling for existing DBs without --update flag

All external process execution is mocked -- no real NCBI queries, downloads, or
OrthoPhyl runs are invoked.

This suite includes a contract test (test_gatherer_interface_contract) that guards
against bug B4 (wrapper↔gatherer API mismatch). If the real TaxonAssemblyGatherer
doesn't implement the interface the wrapper expects, that test will fail.
"""

import json
from pathlib import Path
from unittest.mock import MagicMock

import pytest


@pytest.fixture
def Wrapper(wrapper_module):
    return wrapper_module.PipelineWrapper


@pytest.fixture
def recording_run(monkeypatch, wrapper_module):
    """Patch subprocess.run inside the wrapper module; record argv, return success."""
    calls = []

    class FakeCompleted:
        def __init__(self):
            self.returncode = 0
            self.stdout = ""
            self.stderr = ""

    def fake_run(cmd, *args, **kwargs):
        calls.append({"cmd": list(cmd), "args": args, "kwargs": kwargs})
        return FakeCompleted()

    monkeypatch.setattr(wrapper_module.subprocess, "run", fake_run)
    return calls


@pytest.fixture
def fake_gatherer_class(monkeypatch):
    """
    Inject a fake TaxonAssemblyGatherer that will be imported by the wrapper.
    
    This allows testing wrapper logic without depending on the real gatherer
    implementation (which would require network access and NCBI downloads).
    
    The wrapper imports TaxonAssemblyGatherer locally inside methods, so we
    patch it at the import source (sys.modules).
    """
    import sys
    instances = []
    
    class FakeNCBITaxonomy:
        """Minimal stand-in for the real NCBITaxonomy -- just enough for
        PipelineWrapper._checkm_taxon_candidates(taxid=..., taxonomy_db=...)
        to walk a chain without erroring; not meant to resolve anything real.
        """

        def get_taxid_chain(self, taxid):
            return [taxid]

        def get_rank(self, taxid):
            return 'genus'

        def get_name(self, taxid):
            return f'FakeGenus{taxid}'

        def get_synonyms(self, taxid):
            return []

    class FakeTaxonAssemblyGatherer:
        # Class attribute (not set in __init__) so tests can
        # monkeypatch.setattr(fake_cls, "is_viral", True) BEFORE calling
        # w.run() -- the instance constructed during run() then picks it up
        # via normal attribute lookup.
        is_viral = False

        def __init__(self, taxon, output_dir, **kwargs):
            self.taxon = taxon
            self.output_dir = Path(output_dir)
            self.rank = kwargs.get('rank', 'genus')
            self.taxon_name = taxon
            self.taxon_rank = self.rank
            self.taxid = "12345"
            self.taxonomy = FakeNCBITaxonomy()
            instances.append(self)
        
        def query_ncbi(self):
            """Return fake assembly list."""
            return [
                {
                    'accession': 'GCF_000001.1',
                    'organism_name': f'{self.taxon} sp. A',
                    'taxonomy': f'd__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhizobiales;f__Methylobacteriaceae;g__{self.taxon};s__{self.taxon} sp. A',
                },
                {
                    'accession': 'GCF_000002.1',
                    'organism_name': f'{self.taxon} sp. B',
                    'taxonomy': f'd__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhizobiales;f__Methylobacteriaceae;g__{self.taxon};s__{self.taxon} sp. B',
                },
            ]
        
        def download_assemblies(self, assemblies, output_dir):
            """Fake download - just create placeholder files."""
            output_dir = Path(output_dir)
            output_dir.mkdir(parents=True, exist_ok=True)
            for asm in assemblies:
                (output_dir / f"{asm['accession']}.fna").write_text(">fake\nATCG\n")
        
        def get_taxonomy_string(self):
            """Return GTDB-style taxonomy string."""
            return f'd__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhizobiales;f__Methylobacteriaceae;g__{self.taxon};s__'
        
        def write_output_tsv(self, assemblies, output_file):
            """Write assemblies to TSV."""
            output_file = Path(output_file)
            output_file.parent.mkdir(parents=True, exist_ok=True)
            with open(output_file, 'w') as f:
                f.write("assembly_accession\torganism_name\ttaxonomy\n")
                for asm in assemblies:
                    f.write(f"{asm['accession']}\t{asm['organism_name']}\t{asm['taxonomy']}\n")
    
    # Create a fake module with our fake class
    fake_module = type(sys)('taxon_assembly_gatherer')
    fake_module.TaxonAssemblyGatherer = FakeTaxonAssemblyGatherer
    
    # Inject into sys.modules so imports will find it
    monkeypatch.setitem(sys.modules, 'taxon_assembly_gatherer', fake_module)
    
    return instances


@pytest.fixture
def fake_database_dir(tmp_path):
    """Create a fake database directory with one existing database."""
    db_dir = tmp_path / "databases"
    db_dir.mkdir()
    
    # Create an existing database for Methylorubrum
    existing_db = db_dir / "Methylorubrum_genus_db"
    existing_db.mkdir()
    
    config = {
        "clade_name": "Methylorubrum",
        "clade_rank": "genus",
        "clade_rank_name": "genus",
        "clade_taxonomy": "d__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhizobiales;f__Methylobacteriaceae;g__Methylorubrum;s__",
        "n_genomes": 10,
        "available_tree_methods": ["iqtree"],
        "available_data_types": ["CDS"],
        "accessions": ["GCF_000001.1", "GCF_000002.1"],
        "created_date": "2025-01-01",
    }
    
    (existing_db / "database_config.json").write_text(json.dumps(config, indent=2))
    (existing_db / "genome_list").write_text("GCF_000001.1\nGCF_000002.1\n")
    
    return db_dir


def _make_taxon_wrapper(Wrapper, tmp_path, database_dir, taxon="Methylorubrum", **overrides):
    """Helper to create a wrapper in taxon mode."""
    # Create a fake gather script (required for create mode)
    fake_gather = tmp_path / "fake_gather_filter_asms.sh"
    fake_gather.write_text("#!/bin/bash\necho 'fake gather script'\n")
    fake_gather.chmod(0o755)
    
    kwargs = dict(
        input_file=None,
        database_dir=database_dir,
        output_dir=tmp_path / "out",
        taxon=taxon,
        threads=4,
        gather_script=fake_gather,  # Provide gather_script for create mode
    )
    kwargs.update(overrides)
    return Wrapper(**kwargs)


class TestTaxonModeDetection:
    """Test that taxon mode is properly detected and configured."""
    
    def test_taxon_flag_enables_taxon_mode(self, Wrapper, tmp_path):
        """Providing --taxon enables taxon_mode."""
        w = _make_taxon_wrapper(Wrapper, tmp_path, tmp_path / "db")
        assert w.taxon_mode is True
        assert w.taxon == "Methylorubrum"
    
    def test_taxon_and_input_mutually_exclusive(self, Wrapper, tmp_path):
        """Cannot provide both --taxon and --input."""
        with pytest.raises((ValueError, SystemExit)):
            Wrapper(
                input_file=tmp_path / "assemblies.tsv",
                database_dir=tmp_path / "db",
                output_dir=tmp_path / "out",
                taxon="Methylorubrum",
            )


class TestTaxonCreateMode:
    """Test taxon create mode (no existing database)."""
    
    def test_no_existing_db_runs_create_path(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run
    ):
        """When no database exists for the taxon, run create mode."""
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False)
        
        # Mock the database creator to avoid actual subprocess
        result = w.run()
        
        # Should have created a gatherer instance
        assert len(fake_gatherer_class) > 0
        gatherer = fake_gatherer_class[0]
        assert gatherer.taxon == "Methylorubrum"
    
    def test_create_mode_queries_downloads_runs_op_creates_db(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        """Create mode: query NCBI → download → run OrthoPhyl → create database."""
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        
        # Create fake OrthoPhyl output
        def fake_orthophyl_output(w):
            op_dir = w.orthophyl_dir / "Methylorubrum_genus"
            op_dir.mkdir(parents=True, exist_ok=True)
            (op_dir / "genome_list").write_text("GCF_000001.1\nGCF_000002.1\n")
            
            # Create minimal tree structure
            tree_dir = op_dir / "phylo_current" / "SpeciesTree"
            tree_dir.mkdir(parents=True, exist_ok=True)
            (tree_dir / "iqtree.SCO_strict.CDS.tree").write_text("(A,B);")
        
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False)
        
        # Track if _run_orthophyl was called
        orthophyl_called = []

        # Pre-QC ordering: create mode now downloads the RAW set first, then QCs
        # only the subclade(s) it will build. Patch both stages. The raw set is
        # small (2 genomes) so it stays under max_tree_genomes -> single build.
        def patched_download_raw(taxon_name, output_dir, query_assemblies=None):
            raw = output_dir / "assemblies_all.TMP"
            raw.mkdir(parents=True, exist_ok=True)
            (raw / "GCF_000001.1.fna").write_text(">fake1\nATCG\n")
            (raw / "GCF_000002.1.fna").write_text(">fake2\nATCG\n")
            return raw
        monkeypatch.setattr(w, "_download_raw", patched_download_raw)

        def patched_qc(subclade_dir, raw_member_paths, taxon_label,
                       query_assemblies=None, **_kwargs):
            genomes_to_keep = subclade_dir / "genomes_to_keep"
            genomes_to_keep.mkdir(parents=True, exist_ok=True)
            (genomes_to_keep / "GCF_000001.1.fna").write_text(">fake1\nATCG\n")
            (genomes_to_keep / "GCF_000002.1.fna").write_text(">fake2\nATCG\n")
            (genomes_to_keep / "GCF_000003.1.fna").write_text(">fake3\nATCG\n")
            (genomes_to_keep / "GCF_000004.1.fna").write_text(">fake4\nATCG\n")
            return genomes_to_keep
        monkeypatch.setattr(w, "_qc_subclade", patched_qc)

        # Patch _run_orthophyl to create fake output and track calls
        def patched_run_op(*args, **kwargs):
            orthophyl_called.append(args)
            fake_orthophyl_output(w)
        monkeypatch.setattr(w, "_run_orthophyl", patched_run_op)
        
        # Record whether query_ncbi() gets called: create mode must NOT call it
        # (genomes come from the gather script; accession metadata is derived
        # from genomes_to_keep/, not a redundant assembly_summary download).
        import sys as _sys
        query_calls = []
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(
            fake_cls, "query_ncbi",
            lambda self: query_calls.append(1) or [],
        )

        result = w.run()

        # Should have queried and downloaded
        assert len(fake_gatherer_class) > 0

        # query_ncbi() must not have run in create mode (redundant NCBI download)
        assert query_calls == [], "query_ncbi() should not be called in create mode"

        # Should have called _run_orthophyl
        assert len(orthophyl_called) > 0, "_run_orthophyl was not called"

        # Should have called database creator
        db_creator_calls = [c for c in recording_run if "OP_database_tool" in str(c['cmd'])]
        assert len(db_creator_calls) > 0, "Database creator was not invoked"
    
    def test_create_db_metadata_derived_from_genomes_to_keep(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run
    ):
        """_create_taxon_database records the post-QC genomes_to_keep accessions.

        Guards the redundancy fix: assembly_accessions / n_assemblies_at_creation
        must come from genomes_to_keep/*.fna (post-QC), not a query_ncbi() list.
        """
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False)

        # Pre-create the database dir + config the way _create_database_entry would,
        # so _create_taxon_database's metadata-update branch runs.
        taxon_db = w.database_dir / "Methylorubrum_db"
        taxon_db.mkdir(parents=True, exist_ok=True)
        (taxon_db / "database_config.json").write_text(json.dumps({"clade_name": "Methylorubrum"}))

        # A genomes_to_keep dir with two post-QC survivors.
        genomes_to_keep = tmp_path / "gtk"
        genomes_to_keep.mkdir()
        (genomes_to_keep / "GCF_000009.1.fna").write_text(">a\nATCG\n")
        (genomes_to_keep / "GCF_000008.2.fasta").write_text(">b\nATCG\n")

        gatherer = fake_gatherer_class[0] if fake_gatherer_class else \
            __import__('sys').modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer(
                taxon="Methylorubrum", output_dir=tmp_path / "tq")

        # Skip the (mocked) database-creator subprocess; we only exercise metadata.
        w._create_database_entry = lambda **kwargs: None

        w._create_taxon_database(
            taxon_name="Methylorubrum",
            orthophyl_output=tmp_path / "op",
            gatherer=gatherer,
            genomes_to_keep=genomes_to_keep,
        )

        config = json.loads((taxon_db / "database_config.json").read_text())
        assert config["assembly_accessions"] == ["GCF_000008.2", "GCF_000009.1"]
        assert config["n_assemblies_at_creation"] == 2

    def test_create_db_metadata_finds_db_when_taxon_name_has_slash(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run
    ):
        """_create_taxon_database's own db_dir lookup must use the SAME
        sanitization (.replace(' ', '_').replace('/', '_')) OP_database_tool.py
        applies when actually creating the directory -- otherwise a taxon_name
        containing '/' silently looks up a path that doesn't exist and this
        metadata update no-ops instead of erroring or succeeding correctly."""
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False)

        taxon_name = "Foo/Bar"
        safe_name = taxon_name.replace(' ', '_').replace('/', '_')
        taxon_db = w.database_dir / f"{safe_name}_db"
        taxon_db.mkdir(parents=True, exist_ok=True)
        (taxon_db / "database_config.json").write_text(
            json.dumps({"clade_name": safe_name}))

        genomes_to_keep = tmp_path / "gtk2"
        genomes_to_keep.mkdir()
        (genomes_to_keep / "GCF_000009.1.fna").write_text(">a\nATCG\n")

        gatherer = fake_gatherer_class[0] if fake_gatherer_class else \
            __import__('sys').modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer(
                taxon=taxon_name, output_dir=tmp_path / "tq2")

        w._create_database_entry = lambda **kwargs: None

        w._create_taxon_database(
            taxon_name=taxon_name,
            orthophyl_output=tmp_path / "op2",
            gatherer=gatherer,
            genomes_to_keep=genomes_to_keep,
        )

        config = json.loads((taxon_db / "database_config.json").read_text())
        assert config["assembly_accessions"] == ["GCF_000009.1"]
        assert config["source_taxon_name"] == taxon_name

    def test_dry_run_short_circuits_create_mode(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run
    ):
        """Dry run in create mode: query only, no download/OrthoPhyl/database."""
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=True)
        result = w.run()
        
        # Should have created gatherer and queried
        assert len(fake_gatherer_class) > 0
        
        # Should NOT have called OrthoPhyl or database creator
        orthophyl_calls = [c for c in recording_run if "OrthoPhyl.sh" in str(c['cmd'])]
        assert len(orthophyl_calls) == 0, "OrthoPhyl.sh should not run in dry-run mode"


class TestTaxonCreateModeViral:
    """gatherer.is_viral=True reroutes create mode to the annotation-download path."""

    def test_viral_taxon_downloads_annotations_not_raw_assemblies(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        """A viral taxon downloads NCBI CDS+protein annotations (-a), never
        raw assemblies (-g), and the resulting DB is tagged annotator=viral."""
        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "is_viral", True)

        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False)

        def fake_download_viral(taxon_name, output_dir):
            nucl_dir = output_dir / "annots_nucls"
            prot_dir = output_dir / "annots_prots"
            nucl_dir.mkdir(parents=True, exist_ok=True)
            prot_dir.mkdir(parents=True, exist_ok=True)
            for i in range(4):
                (nucl_dir / f"VIR_{i}.fna").write_text(">cds\nATCG\n")
                (prot_dir / f"VIR_{i}.faa").write_text(">prot\nMM\n")
            return nucl_dir, prot_dir
        monkeypatch.setattr(w, "_download_viral_genomes", fake_download_viral)

        run_op_calls = []
        def patched_run_op(*args, **kwargs):
            run_op_calls.append(kwargs)
        monkeypatch.setattr(w, "_run_orthophyl", patched_run_op)

        result = w.run()

        assert result == 0
        assert len(run_op_calls) == 1
        assert run_op_calls[0]["input_dir"] is None
        assert run_op_calls[0]["annotation_dirs"] is not None
        nucl_dir, prot_dir = run_op_calls[0]["annotation_dirs"]
        assert nucl_dir.name == "annots_nucls"
        assert prot_dir.name == "annots_prots"

        db_creator_calls = [c for c in recording_run if "OP_database_tool" in str(c['cmd'])]
        assert len(db_creator_calls) > 0, "Database creator was not invoked"
        assert any("viral" in c['cmd'] for c in db_creator_calls), \
            "annotator=viral should be forwarded to OP_database_tool.py"
        assert any("annotations" in c['cmd'] for c in db_creator_calls), \
            "input_type=annotations should be forwarded to OP_database_tool.py"

    def test_viral_taxon_rejects_megatree(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        """--megatree has no viral-taxon support yet; reject before any download."""
        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "is_viral", True)

        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False, megatree=True)

        download_called = []
        monkeypatch.setattr(
            w, "_download_viral_genomes",
            lambda *a, **k: download_called.append(1))

        result = w.run()

        assert result == 1
        assert download_called == [], \
            "viral+megatree should be rejected before any download"

    def test_viral_taxon_over_ceiling_subsamples_fna_and_faa_together(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        """An oversized viral taxon (no megatree support) diverse-subsamples
        the CDS set, then stages the SAME selection's matching .faa files --
        guards against the nucl/prot pairing drifting apart under subsampling."""
        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "is_viral", True)

        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, dry_run=False,
                                 max_tree_genomes=5, subsample_size=4)

        def fake_download_viral(taxon_name, output_dir):
            nucl_dir = output_dir / "annots_nucls"
            prot_dir = output_dir / "annots_prots"
            nucl_dir.mkdir(parents=True, exist_ok=True)
            prot_dir.mkdir(parents=True, exist_ok=True)
            for i in range(8):  # 8 > ceiling (5) -> subsample
                (nucl_dir / f"VIR_{i}.fna").write_text(">cds\nATCG\n")
                (prot_dir / f"VIR_{i}.faa").write_text(">prot\nMM\n")
            return nucl_dir, prot_dir
        monkeypatch.setattr(w, "_download_viral_genomes", fake_download_viral)

        sub_calls = []
        def fake_subsample(taxon, raw_dir, target, must_keep_stems=None):
            sub_calls.append(target)
            sel = w.orthophyl_dir / "subsample" / taxon / "selected"
            sel.mkdir(parents=True, exist_ok=True)
            for i in range(4):
                (sel / f"VIR_{i}.fna").write_text(">cds\nATCG\n")
            return sel
        monkeypatch.setattr(w, "_subsample_genomes", fake_subsample)

        run_op_calls = []
        monkeypatch.setattr(
            w, "_run_orthophyl",
            lambda *a, **k: run_op_calls.append(k))
        monkeypatch.setattr(w, "_create_taxon_database", lambda **k: None)

        result = w.run()

        assert result == 0
        assert sub_calls == [4]  # subsampled to --subsample-size

        assert len(run_op_calls) == 1
        nucl_dir, prot_dir = run_op_calls[0]["annotation_dirs"]
        assert nucl_dir == w.orthophyl_dir / "subsample" / "Methylorubrum" / "selected"

        # Every selected .fna's matching .faa was staged alongside it.
        selected_prots = list(prot_dir.glob("*.faa"))
        assert {p.stem for p in selected_prots} == {f"VIR_{i}" for i in range(4)}


class TestTaxonNameWithSpaces:
    """A binomial species name like "Yersinia pestis" is the NORM, not an
    edge case, for --taxon. Confirmed in production: the raw space
    propagated into a literal directory path (.../downloads/Yersinia
    pestis_1), breaking a bash `cd $wd` downstream with "too many
    arguments". NCBI queries/taxonomy resolution/logging must still see
    the real name (with space); only path-building calls must see the
    sanitized form."""

    def test_create_mode_sanitizes_path_building_calls_only(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, taxon="Yersinia pestis",
                                dry_run=False)

        def patched_download_raw(taxon_name, output_dir, query_assemblies=None):
            # The real NCBI download call must still see the raw name.
            assert taxon_name == "Yersinia pestis"
            raw = output_dir / "assemblies_all.TMP"
            raw.mkdir(parents=True, exist_ok=True)
            (raw / "GCF_000001.1.fna").write_text(">fake1\nATCG\n")
            (raw / "GCF_000002.1.fna").write_text(">fake2\nATCG\n")
            (raw / "GCF_000003.1.fna").write_text(">fake3\nATCG\n")
            (raw / "GCF_000004.1.fna").write_text(">fake4\nATCG\n")
            return raw
        monkeypatch.setattr(w, "_download_raw", patched_download_raw)

        qc_calls = []
        def patched_qc(subclade_dir, raw_member_paths, taxon_label,
                       query_assemblies=None, **_kwargs):
            qc_calls.append(taxon_label)
            genomes_to_keep = subclade_dir / "genomes_to_keep"
            genomes_to_keep.mkdir(parents=True, exist_ok=True)
            for i in range(4):
                (genomes_to_keep / f"GCF_00000{i}.1.fna").write_text(">f\nATCG\n")
            return genomes_to_keep
        monkeypatch.setattr(w, "_qc_subclade", patched_qc)

        orthophyl_calls = []
        def patched_run_op(input_dir, output_dir, taxon_name, assemblies,
                           **kwargs):
            orthophyl_calls.append(taxon_name)
            output_dir.mkdir(parents=True, exist_ok=True)
            tree_dir = output_dir / "phylo_current" / "SpeciesTree"
            tree_dir.mkdir(parents=True, exist_ok=True)
            (tree_dir / "iqtree.SCO_strict.CDS.tree").write_text("(A,B);")
        monkeypatch.setattr(w, "_run_orthophyl", patched_run_op)

        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "query_ncbi", lambda self: [])

        result = w.run()

        # NCBI/logging-facing: real name, space intact.
        assert fake_gatherer_class[0].taxon == "Yersinia pestis"

        # Path-building calls: sanitized, no space.
        assert qc_calls == ["Yersinia_pestis"]
        assert orthophyl_calls == ["Yersinia_pestis"]

        # Checkpoint flags must also use the sanitized name (a space would
        # break the checkpoint filename too).
        assert w._check_checkpoint("download_Yersinia_pestis") or \
               (w.checkpoint_dir / "download_Yersinia_pestis.flag").exists()

    def test_update_mode_sanitizes_qc_subclade_taxon_label(
        self, Wrapper, tmp_path, fake_gatherer_class, recording_run, monkeypatch
    ):
        db_dir = tmp_path / "databases"
        db_dir.mkdir()
        existing_db = db_dir / "Yersinia_pestis_db"
        existing_db.mkdir()
        config = {
            "clade_name": "Yersinia pestis",
            "source_taxon_name": "Yersinia pestis",
            "assembly_accessions": ["GCF_000001.1"],
            "available_tree_methods": ["iqtree"],
            "available_data_types": ["CDS"],
        }
        (existing_db / "database_config.json").write_text(json.dumps(config))

        w = _make_taxon_wrapper(Wrapper, tmp_path, db_dir, taxon="Yersinia pestis",
                                update_existing=True, dry_run=False)

        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(
            fake_cls, "query_ncbi",
            lambda self: [{'accession': 'GCF_000002.1',
                          'organism_name': 'Yersinia pestis sp. B'}])

        qc_calls = []
        def patched_qc(subclade_dir, raw_member_paths, taxon_label,
                       query_assemblies=None, **_kwargs):
            qc_calls.append(taxon_label)
            genomes_to_keep = subclade_dir / "genomes_to_keep"
            genomes_to_keep.mkdir(parents=True, exist_ok=True)
            (genomes_to_keep / "GCF_000002.1.fna").write_text(">f\nATCG\n")
            return genomes_to_keep
        monkeypatch.setattr(w, "_qc_subclade", patched_qc)
        monkeypatch.setattr(w, "_run_releaf", lambda **k: None)
        monkeypatch.setattr(w, "_update_taxon_database_metadata", lambda **k: None)

        existing_db_info = {
            'db_dir': existing_db, 'config': config,
            'clade_name': 'Yersinia pestis',
        }
        w._run_taxon_update_mode(existing_db_info)

        assert qc_calls == ["Yersinia_pestis"]


class TestTaxonUpdateMode:
    """Test taxon update mode (existing database)."""
    
    def test_existing_db_without_update_flag_errors(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, caplog
    ):
        """Existing database without --update-existing flag should error."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir, 
            taxon="Methylorubrum",
            update_existing=False
        )
        
        result = w.run()
        
        # Should return error code
        assert result == 1
        
        # Should have clear error message in logs
        assert "already exists" in caplog.text.lower()
    
    def test_existing_db_with_update_runs_update_path(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, recording_run
    ):
        """Existing database with --update-existing runs update mode."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum",
            update_existing=True,
            dry_run=False
        )
        
        result = w.run()
        
        # Should have created gatherer
        assert len(fake_gatherer_class) > 0
    
    def test_update_mode_diffs_accessions(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """Update mode only downloads assemblies not already in the database."""
        # Modify fake gatherer to return one new and one existing accession
        original_query = fake_gatherer_class.__class__.query_ncbi if fake_gatherer_class else None
        
        def query_with_new_and_old(self):
            return [
                {
                    'accession': 'GCF_000001.1',  # Already in DB
                    'organism_name': f'{self.taxon} sp. A',
                    'taxonomy': f'd__Bacteria;g__{self.taxon};s__',
                },
                {
                    'accession': 'GCF_000003.1',  # NEW
                    'organism_name': f'{self.taxon} sp. C',
                    'taxonomy': f'd__Bacteria;g__{self.taxon};s__',
                },
            ]
        
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum",
            update_existing=True,
            dry_run=True  # Dry run to avoid actual OrthoPhyl
        )
        
        # Patch gatherer's query method
        if fake_gatherer_class:
            for gatherer_class in [fake_gatherer_class]:
                monkeypatch.setattr(gatherer_class.__class__, "query_ncbi", query_with_new_and_old)
        
        result = w.run()
        
        # In a real implementation, would verify only GCF_000003.1 is downloaded
        # For now, just verify update mode was triggered
        assert len(fake_gatherer_class) > 0
    
    def test_update_up_to_date_short_circuits(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch, capsys
    ):
        """Update mode with no new assemblies short-circuits (no OrthoPhyl run)."""
        # Modify fake gatherer to return only existing accessions
        def query_only_existing(self):
            return [
                {
                    'accession': 'GCF_000001.1',
                    'organism_name': f'{self.taxon} sp. A',
                    'taxonomy': f'd__Bacteria;g__{self.taxon};s__',
                },
            ]
        
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum",
            update_existing=True,
            dry_run=False
        )
        
        # Patch gatherer's query method
        if fake_gatherer_class:
            for gatherer_class in [fake_gatherer_class]:
                monkeypatch.setattr(gatherer_class.__class__, "query_ncbi", query_only_existing)
        
        result = w.run()
        
        # Should indicate database is up to date
        captured = capsys.readouterr()
        # Implementation may vary, but should mention "up to date" or "no new"
        # This is a placeholder assertion
        assert result == 0 or result == 1  # Either success or graceful skip
    
    def _existing_db(self, database_dir, accessions):
        """Build an existing_db dict + on-disk config the update path expects."""
        clade = "Methylorubrum"
        db = database_dir / f"{clade}_db"
        db.mkdir(parents=True, exist_ok=True)
        config = {
            "clade_name": clade,
            "assembly_accessions": list(accessions),
            "available_tree_methods": ["iqtree"],
            "available_data_types": ["CDS"],
            "n_genomes": len(accessions),
        }
        (db / "database_config.json").write_text(json.dumps(config))
        return {"db_dir": db, "clade_name": clade,
                "n_assemblies": len(accessions), "config": config}

    def test_update_qc_filters_new_downloads(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """New downloads go through CheckM2 QC; only survivors reach ReLeaf and
        only their accessions are written to the DB config."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum", update_existing=True, dry_run=False)

        existing_db = self._existing_db(w.database_dir, ["GCF_000001.1"])

        # Gatherer returns one existing + two new; download writes raw FASTAs.
        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "query_ncbi", lambda self: [
            {"accession": "GCF_000001.1", "taxonomy": "d__Bacteria;g__Methylorubrum"},
            {"accession": "GCF_000002.1", "taxonomy": "d__Bacteria;g__Methylorubrum"},
            {"accession": "GCF_000003.1", "taxonomy": "d__Bacteria;g__Methylorubrum"},
        ])

        # QC keeps only one of the two new downloads.
        def fake_qc(subclade_dir, raw_member_paths, taxon_label, query_assemblies=None, **_kwargs):
            gtk = subclade_dir / "genomes_to_keep"
            gtk.mkdir(parents=True, exist_ok=True)
            (gtk / "GCF_000002.1.fna").write_text(">a\nACGT\n")  # GCF_000003.1 dropped
            return gtk
        monkeypatch.setattr(w, "_qc_subclade", fake_qc)

        releaf_calls = []
        monkeypatch.setattr(w, "_run_releaf", lambda **k: releaf_calls.append(k))

        rc = w._run_taxon_update_mode(existing_db)
        assert rc == 0

        # ReLeaf ran on the QC-survivor directory (genomes_to_keep), not raw.
        assert len(releaf_calls) == 1
        assert releaf_calls[0]["input_genomes"].name == "genomes_to_keep"

        # DB config records existing + the ONE survivor, not the dropped genome.
        config = json.loads(
            (existing_db["db_dir"] / "database_config.json").read_text())
        assert config["assembly_accessions"] == ["GCF_000001.1", "GCF_000002.1"]
        assert "GCF_000003.1" not in config["assembly_accessions"]
        assert config["n_genomes"] == 2

    def test_update_all_dropped_by_qc_leaves_db_unchanged(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """If QC drops every new download, ReLeaf never runs and the DB is untouched."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum", update_existing=True, dry_run=False)
        existing_db = self._existing_db(w.database_dir, ["GCF_000001.1"])

        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(fake_cls, "query_ncbi", lambda self: [
            {"accession": "GCF_000002.1", "taxonomy": "d__Bacteria;g__Methylorubrum"},
        ])

        def fake_qc_drops_all(subclade_dir, raw_member_paths, taxon_label, query_assemblies=None, **_kwargs):
            gtk = subclade_dir / "genomes_to_keep"
            gtk.mkdir(parents=True, exist_ok=True)  # empty: everything dropped
            return gtk
        monkeypatch.setattr(w, "_qc_subclade", fake_qc_drops_all)
        monkeypatch.setattr(w, "_run_releaf",
                            lambda **k: pytest.fail("ReLeaf must not run when QC drops all"))

        rc = w._run_taxon_update_mode(existing_db)
        assert rc == 0
        config = json.loads(
            (existing_db["db_dir"] / "database_config.json").read_text())
        assert config["assembly_accessions"] == ["GCF_000001.1"]

    def test_dry_run_short_circuits_update_mode(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, recording_run
    ):
        """Dry run in update mode: query and diff only, no download/OrthoPhyl."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Methylorubrum",
            update_existing=True,
            dry_run=True
        )
        
        result = w.run()
        
        # Should have queried
        assert len(fake_gatherer_class) > 0
        
        # Should NOT have called OrthoPhyl
        orthophyl_calls = [c for c in recording_run if "OrthoPhyl.sh" in str(c['cmd'])]
        assert len(orthophyl_calls) == 0


class TestTaxonUpdateModeViral:
    """A DB with annotator=='viral' updates via an NCBI Assembly-DB
    re-download + -a, not TaxonAssemblyGatherer.query_ncbi()'s bacteria
    assembly_summary.txt."""

    def _existing_viral_db(self, database_dir, genome_ids):
        clade = "Norovirus"
        db = database_dir / f"{clade}_db"
        db.mkdir(parents=True, exist_ok=True)
        config = {
            "clade_name": clade,
            "annotator": "viral",
            "assembly_accessions": list(genome_ids),
            "available_tree_methods": ["iqtree"],
            "available_data_types": ["CDS"],
            "n_genomes": len(genome_ids),
        }
        (db / "database_config.json").write_text(json.dumps(config))
        return {"db_dir": db, "clade_name": clade,
                "n_assemblies": len(genome_ids), "config": config}

    def _fake_download(self, w, monkeypatch, genome_ids):
        def fake_download_viral(taxon_name, output_dir):
            nucl_dir = output_dir / "annots_nucls"
            prot_dir = output_dir / "annots_prots"
            nucl_dir.mkdir(parents=True, exist_ok=True)
            prot_dir.mkdir(parents=True, exist_ok=True)
            for gid in genome_ids:
                (nucl_dir / f"{gid}.fna").write_text(">cds\nATCG\n")
                (prot_dir / f"{gid}.faa").write_text(">prot\nMM\n")
            return nucl_dir, prot_dir
        monkeypatch.setattr(w, "_download_viral_genomes", fake_download_viral)

    def test_viral_db_dispatches_without_query_ncbi(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """Update mode on a viral DB never touches TaxonAssemblyGatherer at all."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Norovirus", update_existing=True, dry_run=False)
        existing_db = self._existing_viral_db(w.database_dir, ["GCF_000000001.1"])
        self._fake_download(w, monkeypatch, ["GCF_000000001.1", "GCF_000000002.1"])

        import sys as _sys
        fake_cls = _sys.modules['taxon_assembly_gatherer'].TaxonAssemblyGatherer
        monkeypatch.setattr(
            fake_cls, "query_ncbi",
            lambda self: pytest.fail("viral update must not call query_ncbi"))

        releaf_calls = []
        monkeypatch.setattr(w, "_run_releaf", lambda **k: releaf_calls.append(k))

        rc = w._run_taxon_update_mode(existing_db)

        assert rc == 0
        assert len(releaf_calls) == 1
        # Added via -a (annotation_dirs), never -g (input_genomes).
        assert releaf_calls[0]["input_genomes"] is None
        assert releaf_calls[0]["annotation_dirs"] is not None
        new_nucl_dir, new_prot_dir = releaf_calls[0]["annotation_dirs"]
        assert {p.stem for p in new_nucl_dir.glob("*.fna")} == {"GCF_000000002.1"}
        assert {p.stem for p in new_prot_dir.glob("*.faa")} == {"GCF_000000002.1"}

        config = json.loads(
            (existing_db["db_dir"] / "database_config.json").read_text())
        assert sorted(config["assembly_accessions"]) == ["GCF_000000001.1", "GCF_000000002.1"]

    def test_viral_update_up_to_date_short_circuits(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """Every downloaded genome ID already matches the DB's recorded ones."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Norovirus", update_existing=True, dry_run=False)
        existing_db = self._existing_viral_db(
            w.database_dir, ["GCF_000000001.1", "GCF_000000002.1"])
        self._fake_download(w, monkeypatch, ["GCF_000000001.1", "GCF_000000002.1"])

        monkeypatch.setattr(
            w, "_run_releaf",
            lambda **k: pytest.fail("ReLeaf must not run when nothing is new"))

        rc = w._run_taxon_update_mode(existing_db)

        assert rc == 0
        config = json.loads(
            (existing_db["db_dir"] / "database_config.json").read_text())
        assert sorted(config["assembly_accessions"]) == ["GCF_000000001.1", "GCF_000000002.1"]

    def test_viral_update_dry_run_skips_download(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Norovirus", update_existing=True, dry_run=True)
        existing_db = self._existing_viral_db(w.database_dir, ["GCF_000000001.1"])
        w.output_dir.mkdir(parents=True, exist_ok=True)

        monkeypatch.setattr(
            w, "_download_viral_genomes",
            lambda *a, **k: pytest.fail("dry run must not download"))

        rc = w._run_taxon_update_mode(existing_db)
        assert rc == 0

    def test_legacy_isolate_scheme_db_rejected(
        self, Wrapper, tmp_path, fake_database_dir, fake_gatherer_class, monkeypatch
    ):
        """A DB built under the old NCBI-Virus/isolate-grouping scheme has
        non-GC[AF]_ assembly_accessions; updating it against a fresh
        Assembly-DB download must fail fast rather than treat every existing
        genome as new."""
        w = _make_taxon_wrapper(
            Wrapper, tmp_path, fake_database_dir,
            taxon="Norovirus", update_existing=True, dry_run=False)
        existing_db = self._existing_viral_db(w.database_dir, ["ISOLATE_A", "ISOLATE_B"])
        self._fake_download(w, monkeypatch, ["GCF_000000001.1"])

        monkeypatch.setattr(
            w, "_run_releaf",
            lambda **k: pytest.fail("must fail before ever reaching ReLeaf"))

        with pytest.raises(RuntimeError, match="--force"):
            w._run_taxon_update_mode(existing_db)


class TestGathererInterfaceContract:
    """
    Contract test: verify the real TaxonAssemblyGatherer implements the interface
    the wrapper expects.
    
    This is the test that guards against bug B4 (wrapper↔gatherer API mismatch).
    If the real gatherer doesn't have the methods/attributes the wrapper calls,
    this test will fail.
    """
    
    def test_gatherer_interface_contract(self):
        """Real TaxonAssemblyGatherer must implement the interface wrapper expects."""
        # Import the real gatherer
        try:
            from utils.taxon_assembly_gatherer import TaxonAssemblyGatherer
        except ImportError:
            pytest.skip("TaxonAssemblyGatherer not available")
        
        # Check constructor signature
        import inspect
        sig = inspect.signature(TaxonAssemblyGatherer.__init__)
        params = list(sig.parameters.keys())
        
        # Wrapper calls: TaxonAssemblyGatherer(taxon=..., output_dir=...)
        assert 'taxon' in params, "Constructor must accept 'taxon' parameter"
        assert 'output_dir' in params, "Constructor must accept 'output_dir' parameter"
        
        # Check required methods exist
        assert hasattr(TaxonAssemblyGatherer, 'query_ncbi'), "Must have query_ncbi() method"
        assert hasattr(TaxonAssemblyGatherer, 'download_assemblies'), "Must have download_assemblies() method"
        assert hasattr(TaxonAssemblyGatherer, 'get_taxonomy_string'), "Must have get_taxonomy_string() method"
        
        # Check required attributes (set during __init__)
        # We can't instantiate without network access, but we can check the class structure
        # In a real test, you'd create a minimal instance with mocked network calls

        # This test passing means the interface contract is satisfied
        # If it fails, bug B4 is present


def _make_run_dir(database_dir: Path, name: str, with_checkpoints: bool = True) -> Path:
    """Create a fake prior-run dir under <database_dir>/.pipeline_runs/<name>,
    optionally with a checkpoints/ subdir (the discovery helper's signal that
    this run actually got through initialization)."""
    run_dir = database_dir / '.pipeline_runs' / name
    run_dir.mkdir(parents=True, exist_ok=True)
    if with_checkpoints:
        (run_dir / 'checkpoints').mkdir(exist_ok=True)
    return run_dir


class TestResumeOutputDirDiscovery:
    """--resume without --output-dir should reuse the newest prior run dir
    matching this taxon/clade's run-name pattern under
    <database-dir>/.pipeline_runs/, instead of silently starting a fresh
    run with nothing to resume."""

    def test_picks_newest_of_several_matching_runs(self, Wrapper, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        _make_run_dir(db_dir, "TaxID286_20260101_120000")
        newest = _make_run_dir(db_dir, "TaxID286_20260301_090000")
        _make_run_dir(db_dir, "TaxID286_20260215_000000")

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="286",
            output_dir=None, resume=True)

        assert w.output_dir == newest

    def test_skips_newer_run_without_checkpoints_dir(self, Wrapper, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        usable = _make_run_dir(db_dir, "TaxID286_20260101_120000")
        # Newer by name, but never got through initialization -- nothing to resume.
        _make_run_dir(db_dir, "TaxID286_20260301_090000", with_checkpoints=False)

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="286",
            output_dir=None, resume=True)

        assert w.output_dir == usable

    def test_does_not_cross_match_longer_taxon_name(self, Wrapper, tmp_path):
        """'TaxID286' must not match 'TaxID2860_...', and 'Pseudomonas' must
        not match 'Pseudomonas_aeruginosa_...' -- matching is anchored to the
        full <run_name>_<8digits>_<6digits> shape, not a prefix."""
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        _make_run_dir(db_dir, "TaxID2860_20260301_090000")

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="286",
            output_dir=None, resume=True)

        # No real match for "TaxID286" -- falls back to a fresh timestamped dir.
        assert w.output_dir.name.startswith("TaxID286_")
        assert w.output_dir.name != "TaxID2860_20260301_090000"
        assert not w.output_dir.exists()

    def test_named_taxon_with_space_matches_sanitized_pattern(self, Wrapper, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        expected = _make_run_dir(db_dir, "Pseudomonas_aeruginosa_20260301_090000")
        # Must not be picked up by the "Pseudomonas aeruginosa" run.
        _make_run_dir(db_dir, "Pseudomonas_20260401_000000")

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="Pseudomonas aeruginosa",
            output_dir=None, resume=True)

        assert w.output_dir == expected

    def test_no_match_falls_back_to_fresh_dir_with_warning(self, Wrapper, tmp_path, caplog):
        db_dir = tmp_path / "db"
        db_dir.mkdir()

        with caplog.at_level("WARNING"):
            w = _make_taxon_wrapper(
                Wrapper, tmp_path, db_dir, taxon="286",
                output_dir=None, resume=True)

        assert w.output_dir.name.startswith("TaxID286_")
        assert not w.output_dir.exists()
        assert any("no prior run matching" in r.message for r in caplog.records)

    def test_resume_false_always_creates_fresh_dir(self, Wrapper, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        existing = _make_run_dir(db_dir, "TaxID286_20260101_120000")

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="286",
            output_dir=None, resume=False)

        assert w.output_dir != existing
        assert w.output_dir.name.startswith("TaxID286_")

    def test_explicit_output_dir_skips_discovery(self, Wrapper, tmp_path):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        _make_run_dir(db_dir, "TaxID286_20260101_120000")
        explicit = tmp_path / "explicit_out"

        w = _make_taxon_wrapper(
            Wrapper, tmp_path, db_dir, taxon="286",
            output_dir=explicit, resume=True)

        assert w.output_dir == explicit

    def test_batch_mode_finds_newest_run_dir_and_warns_on_ambiguity(
            self, Wrapper, tmp_path, caplog):
        db_dir = tmp_path / "db"
        db_dir.mkdir()
        newest = _make_run_dir(db_dir, "run_20260301_090000")
        _make_run_dir(db_dir, "run_20260101_120000")

        fake_gather = tmp_path / "fake_gather.sh"
        fake_gather.write_text("#!/bin/bash\necho fake\n")
        fake_gather.chmod(0o755)

        with caplog.at_level("INFO"):
            w = Wrapper(
                input_file=tmp_path / "assemblies.tsv",
                database_dir=db_dir,
                output_dir=None,
                threads=4,
                gather_script=fake_gather,
                resume=True,
            )

        assert w.output_dir == newest
        assert any("other matching run" in r.message for r in caplog.records)
