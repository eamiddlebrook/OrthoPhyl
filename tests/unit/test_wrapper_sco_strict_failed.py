"""Tests that orthophyl_pipeline_wrapper.py surfaces a non-fatal SCO_strict
failure (OrthoPhyl.sh falls back to SCO_relaxed and still exits 0, but drops
a SCO_strict.FAILED marker in the storage dir) instead of passing silently.

Exercises _run_orthophyl directly with subprocess.run mocked to a successful
no-op -- no real OrthoPhyl.sh invocation -- and a hand-written SCO_strict.FAILED
file standing in for what the real pipeline would have written to $store.
"""

import pytest


@pytest.fixture
def Wrapper(wrapper_module):
    return wrapper_module.PipelineWrapper


@pytest.fixture
def recording_run(monkeypatch, wrapper_module):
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


def _make_local_wrapper(Wrapper, tmp_path, **overrides):
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir(exist_ok=True)
    (genome_dir / "g1.fna").write_text(">g1\nATCG\n")
    (genome_dir / "g2.fna").write_text(">g2\nATCG\n")

    kwargs = dict(
        input_file=None,
        database_dir=tmp_path / "db",
        output_dir=tmp_path / "out",
        genome_dir=genome_dir,
        clade_name="TestClade",
        threads=4,
        dry_run=False,
    )
    kwargs.update(overrides)
    w = Wrapper(**kwargs)
    w.logs_dir.mkdir(parents=True, exist_ok=True)
    return w


def test_sco_strict_failed_marker_surfaces_as_warning(Wrapper, tmp_path, recording_run):
    """A SCO_strict.FAILED file in the OrthoPhyl output dir should produce a
    pipeline_status['warnings'] entry and NOT raise -- the run itself (exit 0)
    succeeded, only the strict SCO set failed non-fatally."""
    w = _make_local_wrapper(Wrapper, tmp_path)

    input_dir = tmp_path / "genomes"
    output_dir = tmp_path / "op_out"
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "SCO_strict.FAILED").write_text(
        "reason: HMM expansion to the full genome set produced zero alignments\n"
    )

    w._run_orthophyl(
        input_dir=input_dir,
        output_dir=output_dir,
        taxon_name="TestClade",
        assemblies=[],
    )

    assert len(recording_run) == 1, "subprocess.run (OrthoPhyl.sh) should have been invoked once"

    warnings = w.pipeline_status['warnings']
    assert len(warnings) == 1
    assert warnings[0]['type'] == 'orthophyl_sco_strict_failed'
    assert warnings[0]['taxon'] == "TestClade"
    assert "HMM expansion" in warnings[0]['warning']

    # run is still recorded as an overall success -- SCO_strict failing is non-fatal
    successes = [s for s in w.pipeline_status['successes'] if s['type'] == 'orthophyl']
    assert len(successes) == 1


def test_no_sco_strict_failed_marker_means_no_warning(Wrapper, tmp_path, recording_run):
    """When SCO_strict.FAILED is absent (the common case), no warning is recorded."""
    w = _make_local_wrapper(Wrapper, tmp_path)

    input_dir = tmp_path / "genomes"
    output_dir = tmp_path / "op_out"
    output_dir.mkdir(parents=True, exist_ok=True)

    w._run_orthophyl(
        input_dir=input_dir,
        output_dir=output_dir,
        taxon_name="TestClade",
        assemblies=[],
    )

    assert w.pipeline_status['warnings'] == []
