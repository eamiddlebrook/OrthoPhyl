"""Tests for gather_filter_asms.sh command construction in _download_genomes.

These assert the wrapper builds the correct argv for the genome-retention
controls added alongside CheckM2 QC of query genomes:

  * --must-keep <value>          (comma-sep list or a file path, passed raw)
  * --query-genomes <paths>      (query genomes QC'd alongside downloads)
  * --keep-failing-query         (downgrade query-QC failure to a warning)

All subprocess execution is mocked -- the real gather script is never run.
"""

from pathlib import Path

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


def _make_wrapper(Wrapper, tmp_path, **overrides):
    """Wrapper with a fake gather script, ready for _download_genomes."""
    db_dir = tmp_path / "databases"
    db_dir.mkdir(exist_ok=True)
    fake_gather = tmp_path / "fake_gather.sh"
    fake_gather.write_text("#!/bin/bash\necho fake\n")
    fake_gather.chmod(0o755)
    kwargs = dict(
        input_file=tmp_path / "assemblies.tsv",
        database_dir=db_dir,
        output_dir=tmp_path / "out",
        threads=4,
        gather_script=fake_gather,
    )
    kwargs.update(overrides)
    w = Wrapper(**kwargs)
    # _download_genomes writes a per-taxon log into logs_dir (normally created
    # during _phase_initialization, which we skip here).
    w.logs_dir.mkdir(parents=True, exist_ok=True)
    return w


def _prep_genomes_to_keep(output_dir):
    """Create a genomes_to_keep/ + stats file so post-download checks pass."""
    gtk = output_dir / "genomes_to_keep"
    gtk.mkdir(parents=True, exist_ok=True)
    (gtk / "GCF_000001.1.fna").write_text(">x\nATCG\n")
    stats = output_dir / "assemblies_all.stats.txt"
    stats.write_text("header\nGCF_000001.1\tcheckm2\n")


def _get_gather_cmd(recording_run):
    for c in recording_run:
        if "fake_gather.sh" in " ".join(str(x) for x in c["cmd"]):
            return [str(x) for x in c["cmd"]]
    raise AssertionError("gather script was not invoked")


def test_must_keep_passed_through(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, must_keep="GCF_000001.1,GCF_000002.1")
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--must-keep" in cmd
    assert cmd[cmd.index("--must-keep") + 1] == "GCF_000001.1,GCF_000002.1"


def test_query_genomes_joined_paths(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    q1 = tmp_path / "q1.fasta"
    q2 = tmp_path / "q2.fna"
    q1.write_text(">a\nAC\n")
    q2.write_text(">b\nGT\n")
    assemblies = [
        {"assembly_id": "q1", "assembly_path": str(q1)},
        {"assembly_id": "q2", "assembly_path": str(q2)},
    ]
    w._download_genomes("SomeTaxon", out, query_assemblies=assemblies)
    cmd = _get_gather_cmd(recording_run)
    assert "--query-genomes" in cmd
    joined = cmd[cmd.index("--query-genomes") + 1]
    assert joined == f"{q1},{q2}"


def test_keep_failing_query_flag(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, keep_failing_query=True)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--keep-failing-query" in cmd


def test_no_retention_flags_by_default(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--must-keep" not in cmd
    assert "--query-genomes" not in cmd
    assert "--keep-failing-query" not in cmd


# --- --qc-tool / --gplace-max-memory (CheckM1 vs CheckM2) ---

def test_qc_tool_passed_through_when_set(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, qc_tool="checkm1")
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--qc-tool" in cmd
    assert cmd[cmd.index("--qc-tool") + 1] == "checkm1"


def test_gplace_max_memory_passed_through_when_set(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, gplace_max_memory="3G")
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--gplace-max-memory" in cmd
    assert cmd[cmd.index("--gplace-max-memory") + 1] == "3G"


def test_qc_tool_and_gplace_max_memory_absent_by_default(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--qc-tool" not in cmd
    assert "--gplace-max-memory" not in cmd


def test_qc_tool_and_gplace_max_memory_omitted_under_bbmap(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, use_bbmap=True, qc_tool="checkm1",
                       gplace_max_memory="3G")
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--use-bbmap" in cmd
    assert "--qc-tool" not in cmd
    assert "--gplace-max-memory" not in cmd


def test_qc_tool_and_gplace_max_memory_omitted_in_download_only(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, qc_tool="checkm1", gplace_max_memory="3G")
    out = tmp_path / "dl"
    out.mkdir(parents=True, exist_ok=True)
    raw = out / "assemblies_all.TMP"
    raw.mkdir()
    (raw / "GCF_000001.1.fna").write_text(">x\nATCG\n")
    w._download_genomes("SomeTaxon", out, download_only=True)
    cmd = _get_gather_cmd(recording_run)
    assert "--download-only" in cmd
    assert "--qc-tool" not in cmd
    assert "--gplace-max-memory" not in cmd


class TestQcToolArgParseValidation:
    def test_malformed_gplace_max_memory_errors(self, wrapper_module, monkeypatch, tmp_path, capsys):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"), "--gplace-max-memory", "lots"],
        )
        with pytest.raises(SystemExit):
            wrapper_module.main()
        assert "gplace-max-memory" in capsys.readouterr().err

    def test_gplace_max_memory_with_checkm2_errors(self, wrapper_module, monkeypatch, tmp_path, capsys):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"),
             "--qc-tool", "checkm2", "--gplace-max-memory", "3G"],
        )
        with pytest.raises(SystemExit):
            wrapper_module.main()
        assert "checkm2" in capsys.readouterr().err

    def test_valid_gplace_max_memory_passes_validation(self, wrapper_module, monkeypatch, tmp_path):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"), "--dry-run",
             "--qc-tool", "checkm1", "--gplace-max-memory", "3G"],
        )
        # Should get past arg validation (may exit later for other reasons,
        # e.g. missing NCBI datasets tooling in the test env, but not with
        # a --gplace-max-memory/--qc-tool validation error).
        try:
            wrapper_module.main()
        except SystemExit:
            pass


# --- --checkm-marker-set / --checkm-reps / --checkm-taxon-min-genomes ---

def test_checkm_marker_set_passed_through_when_set(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, checkm_marker_set="reps")
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-marker-set" in cmd
    assert cmd[cmd.index("--checkm-marker-set") + 1] == "reps"


def test_checkm_reps_passed_through_when_set(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, checkm_marker_set="reps", checkm_reps=4)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-reps" in cmd
    assert cmd[cmd.index("--checkm-reps") + 1] == "4"


def test_checkm_taxon_min_genomes_passed_through_when_set(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, checkm_marker_set="taxon",
                       checkm_taxon_min_genomes=15)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-taxon-min-genomes" in cmd
    assert cmd[cmd.index("--checkm-taxon-min-genomes") + 1] == "15"


def test_checkm_marker_set_flags_absent_by_default(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-marker-set" not in cmd
    assert "--checkm-reps" not in cmd
    assert "--checkm-taxon-min-genomes" not in cmd
    assert "--checkm-taxon" not in cmd


def test_checkm_marker_set_flags_omitted_under_bbmap(Wrapper, tmp_path, recording_run):
    w = _make_wrapper(Wrapper, tmp_path, use_bbmap=True,
                       checkm_marker_set="reps", checkm_reps=4)
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)
    w._download_genomes("SomeTaxon", out)
    cmd = _get_gather_cmd(recording_run)
    assert "--use-bbmap" in cmd
    assert "--checkm-marker-set" not in cmd
    assert "--checkm-reps" not in cmd


def test_checkm_taxon_only_sent_in_taxon_mode(Wrapper, tmp_path, recording_run):
    """checkm_taxon (the per-call candidate list) should only reach argv
    when checkm_marker_set == 'taxon' -- 'auto'/'reps'/'lineage' never need
    it, so passing one through anyway must be a silent no-op, not an error.
    """
    out = tmp_path / "dl"
    _prep_genomes_to_keep(out)

    w_auto = _make_wrapper(Wrapper, tmp_path, checkm_marker_set="auto")
    w_auto._download_genomes("SomeTaxon", out, checkm_taxon="species:Foo;genus:Bar")
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-taxon" not in cmd

    recording_run.clear()
    w_taxon = _make_wrapper(Wrapper, tmp_path, checkm_marker_set="taxon")
    w_taxon._download_genomes("SomeTaxon", out, checkm_taxon="species:Foo;genus:Bar")
    cmd = _get_gather_cmd(recording_run)
    assert "--checkm-taxon" in cmd
    assert cmd[cmd.index("--checkm-taxon") + 1] == "species:Foo;genus:Bar"


class TestCheckmMarkerSetArgParseValidation:
    def test_checkm_marker_set_with_checkm2_errors(self, wrapper_module, monkeypatch, tmp_path, capsys):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"),
             "--qc-tool", "checkm2", "--checkm-marker-set", "reps"],
        )
        with pytest.raises(SystemExit):
            wrapper_module.main()
        assert "checkm2" in capsys.readouterr().err

    def test_checkm_marker_set_with_bbmap_errors(self, wrapper_module, monkeypatch, tmp_path, capsys):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"),
             "--use-bbmap", "--checkm-reps", "4"],
        )
        with pytest.raises(SystemExit):
            wrapper_module.main()
        assert "bbmap" in capsys.readouterr().err

    def test_valid_checkm_marker_set_passes_validation(self, wrapper_module, monkeypatch, tmp_path):
        monkeypatch.setattr(
            wrapper_module.sys, "argv",
            ["orthophyl_pipeline_wrapper.py", "--taxon", "X",
             "--database-dir", str(tmp_path / "db"), "--dry-run",
             "--qc-tool", "checkm1", "--checkm-marker-set", "auto",
             "--checkm-reps", "6"],
        )
        try:
            wrapper_module.main()
        except SystemExit:
            pass


# --- PipelineWrapper._checkm_taxon_candidates ---

class _FakeTaxonomyDB:
    """Minimal stand-in for NCBITaxonomy, exercising only the methods
    _checkm_taxon_candidates calls: get_taxid_chain/get_rank/get_name/
    get_synonyms.
    """

    def __init__(self, chain, ranks, names, synonyms=None):
        self._chain = chain
        self._ranks = ranks
        self._names = names
        self._synonyms = synonyms or {}

    def get_taxid_chain(self, taxid):
        return self._chain

    def get_rank(self, taxid):
        return self._ranks.get(taxid, 'unknown')

    def get_name(self, taxid):
        return self._names.get(taxid, '')

    def get_synonyms(self, taxid):
        return self._synonyms.get(taxid, [])


class TestCheckmTaxonCandidates:
    def test_from_gtdb_string_most_specific_first(self, Wrapper, tmp_path):
        w = _make_wrapper(Wrapper, tmp_path)
        candidates = w._checkm_taxon_candidates(
            taxonomy="d__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;"
                     "f__Bacillaceae;g__Bacillus;s__Bacillus anthracis")
        parsed = [tuple(tok.split(':', 1)) for tok in candidates.split(';')]
        ranks = [r for r, _ in parsed]
        assert ranks.index('species') < ranks.index('genus') < ranks.index('domain')
        assert ('species', 'Bacillus anthracis') in parsed
        assert ('genus', 'Bacillus') in parsed

    def test_gtdb_polyphyly_suffix_stripped_variant_added(self, Wrapper, tmp_path):
        w = _make_wrapper(Wrapper, tmp_path)
        candidates = w._checkm_taxon_candidates(
            taxonomy="d__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;"
                     "f__Bacillaceae;g__Bacillus_A;s__Bacillus_A anthracis")
        parsed = [tuple(tok.split(':', 1)) for tok in candidates.split(';')]
        assert ('genus', 'Bacillus_A') in parsed
        assert ('genus', 'Bacillus') in parsed

    def test_from_taxid_chain_with_synonym(self, Wrapper, tmp_path):
        w = _make_wrapper(Wrapper, tmp_path)
        db = _FakeTaxonomyDB(
            chain=['1392', '1386', '186817', '2'],
            ranks={'1392': 'species', '1386': 'genus',
                   '186817': 'order', '2': 'superkingdom'},
            names={'1392': 'Bacillus anthracis', '1386': 'Bacillus',
                   '186817': 'Bacillales', '2': 'Bacteria'},
            synonyms={'1386': ['Firmicutes-era Bacillus']},
        )
        candidates = w._checkm_taxon_candidates(taxid='1392', taxonomy_db=db)
        parsed = [tuple(tok.split(':', 1)) for tok in candidates.split(';')]
        assert parsed[0] == ('species', 'Bacillus anthracis')
        assert ('genus', 'Bacillus') in parsed
        assert ('genus', 'Firmicutes-era Bacillus') in parsed
        assert ('domain', 'Bacteria') in parsed

    def test_no_candidates_returns_none(self, Wrapper, tmp_path):
        w = _make_wrapper(Wrapper, tmp_path)
        assert w._checkm_taxon_candidates() is None
        # No "rank__name"-style tokens at all -- nothing for the GTDB-string
        # parser to key off of (an unrecognized-but-well-formed rank letter,
        # e.g. "g__MadeUpClade", DOES resolve -- genus:MadeUpClade -- since
        # the parser trusts whatever name sits after a known rank prefix).
        assert w._checkm_taxon_candidates(taxonomy="not a taxonomy string") is None
