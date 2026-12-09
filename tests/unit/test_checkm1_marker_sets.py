"""Tests for python_scripts/checkm1_marker_sets.py.

These are pure stdlib-only functions with no subprocess/checkm/mash
dependency, so they're tested directly (no mocking needed): UID parsing,
lineage.ms round-trip, nearest-rep assignment, and taxon_list parsing /
pick_taxon floor-and-fallback logic.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

_MODULE_PATH = (
    Path(__file__).resolve().parents[2] / "python_scripts" / "checkm1_marker_sets.py"
)


@pytest.fixture(scope="module")
def cms():
    spec = importlib.util.spec_from_file_location("checkm1_marker_sets", _MODULE_PATH)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


# --- parse_selected_uid ---

def test_parse_selected_uid_extracts_uid(cms):
    assert cms.parse_selected_uid("g__Bacillus (UID902)") == "UID902"


def test_parse_selected_uid_species_level(cms):
    assert cms.parse_selected_uid("s__anthracis (UID940)") == "UID940"


def test_parse_selected_uid_no_uid_returns_none(cms):
    # Taxonomic/HMM marker sets have no parenthesized UID.
    assert cms.parse_selected_uid("genus (Bacillus)") is None
    assert cms.parse_selected_uid("") is None
    assert cms.parse_selected_uid(None) is None


# --- read_lineage_ms / write_lineage_ms / build_lineage_ms round-trip ---

def test_lineage_ms_round_trip(cms, tmp_path):
    header = "# [Lineage Marker File]\n"
    bin_to_rest = {
        "genomeA": "1\tUID902\tg__Bacillus\t122\t44\t1171",
        "genomeB": "2\tUID940\ts__anthracis\t11\t50\t1200\tUID902\tg__Bacillus\t122\t44\t1171",
    }
    out = tmp_path / "lineage.ms"
    cms.write_lineage_ms(out, header, bin_to_rest)
    read_header, read_bins = cms.read_lineage_ms(out)
    assert read_header == header
    assert read_bins == bin_to_rest


def test_lineage_ms_round_trip_gzip(cms, tmp_path):
    header = "# [Lineage Marker File]\n"
    bin_to_rest = {"genomeA": "1\tUID902\tg__Bacillus\t122\t44\t1171"}
    out = tmp_path / "lineage.ms.gz"
    cms.write_lineage_ms(out, header, bin_to_rest)
    read_header, read_bins = cms.read_lineage_ms(out)
    assert read_header == header
    assert read_bins == bin_to_rest


def test_build_lineage_ms_copies_rep_line_onto_assigned_genomes(cms, tmp_path):
    rep_lines = {
        "repA": "1\tUID902\tg__Bacillus\t122\t44\t1171",
        "repB": "1\tUID500\tg__Rickettsia\t30\t20\t500",
    }
    assignment = {
        "repA": "repA",
        "genome1": "repA",
        "genome2": "repA",
        "repB": "repB",
        "genome3": "repB",
    }
    out = tmp_path / "lineage.ms"
    bin_to_rest = cms.build_lineage_ms(rep_lines, assignment, out)
    assert bin_to_rest["genome1"] == rep_lines["repA"]
    assert bin_to_rest["genome2"] == rep_lines["repA"]
    assert bin_to_rest["genome3"] == rep_lines["repB"]
    _header, read_bins = cms.read_lineage_ms(out)
    assert read_bins == bin_to_rest


def test_build_lineage_ms_missing_rep_raises_keyerror(cms, tmp_path):
    rep_lines = {"repA": "1\tUID902\tg__Bacillus\t122\t44\t1171"}
    assignment = {"genome1": "repB"}  # repB not in rep_lines
    with pytest.raises(KeyError):
        cms.build_lineage_ms(rep_lines, assignment, tmp_path / "lineage.ms")


# --- rep_selected_uids / reps_agree ---

def test_rep_selected_uids_extracts_from_quality_report_rows(cms):
    rows = {"repA": "g__Bacillus (UID902)", "repB": "g__Bacillus (UID902)"}
    assert cms.rep_selected_uids(rows) == {"repA": "UID902", "repB": "UID902"}


def test_reps_agree_true_when_all_match(cms):
    assert cms.reps_agree({"repA": "UID902", "repB": "UID902", "repC": "UID902"}) is True


def test_reps_agree_false_when_disagree(cms):
    assert cms.reps_agree({"repA": "UID902", "repB": "UID500"}) is False


def test_reps_agree_false_when_any_none(cms):
    assert cms.reps_agree({"repA": "UID902", "repB": None}) is False


def test_reps_agree_false_when_empty(cms):
    assert cms.reps_agree({}) is False


# --- assign_nearest_rep / parse_dist_rows ---

def test_parse_dist_rows_basic(cms):
    text = (
        "genome1\trepA\t0.05\n"
        "genome1\trepB\t0.10\n"
        "genome2\trepA\t0.20\n"
    )
    rows = cms.parse_dist_rows(text)
    assert rows == {
        "genome1": {"repA": 0.05, "repB": 0.10},
        "genome2": {"repA": 0.20},
    }


def test_parse_dist_rows_skips_malformed_lines(cms):
    text = "genome1\trepA\t0.05\nnot\tenough\nalso not valid\t1\t2\t3\n\n"
    rows = cms.parse_dist_rows(text)
    assert rows == {"genome1": {"repA": 0.05}}


def test_assign_nearest_rep_picks_minimum_distance(cms):
    dist_rows = {
        "genome1": {"repA": 0.05, "repB": 0.10},
        "genome2": {"repA": 0.20, "repB": 0.02},
    }
    assignment = cms.assign_nearest_rep(dist_rows)
    assert assignment == {"genome1": "repA", "genome2": "repB"}


def test_assign_nearest_rep_ties_broken_lexicographically(cms):
    dist_rows = {"genome1": {"repB": 0.05, "repA": 0.05}}
    assert cms.assign_nearest_rep(dist_rows) == {"genome1": "repA"}


def test_assign_nearest_rep_restricts_to_rep_names(cms):
    dist_rows = {"genome1": {"repA": 0.01, "stale_rep": 0.001}}
    assignment = cms.assign_nearest_rep(dist_rows, rep_names={"repA"})
    assert assignment == {"genome1": "repA"}


def test_assign_nearest_rep_skips_genome_with_no_valid_candidates(cms):
    dist_rows = {"genome1": {"stale_rep": 0.001}}
    assignment = cms.assign_nearest_rep(dist_rows, rep_names={"repA"})
    assert assignment == {}


# --- parse_checkm_taxon_spec ---

def test_parse_checkm_taxon_spec_order_and_strip(cms):
    spec = "species:Bacillus anthracis ; genus:Bacillus; domain:Bacteria"
    assert cms.parse_checkm_taxon_spec(spec) == [
        ("species", "Bacillus anthracis"),
        ("genus", "Bacillus"),
        ("domain", "Bacteria"),
    ]


def test_parse_checkm_taxon_spec_skips_blank_chunks(cms):
    assert cms.parse_checkm_taxon_spec("genus:Bacillus;;  ;") == [("genus", "Bacillus")]


def test_parse_checkm_taxon_spec_empty(cms):
    assert cms.parse_checkm_taxon_spec("") == []
    assert cms.parse_checkm_taxon_spec(None) == []


# --- parse_taxon_list / pick_taxon ---

_TAXON_LIST_TEXT = """\
Rank    Taxon                               # of genomes   # of marker genes   # of marker sets
----    -----                               ------------   -----------------   ----------------
domain  Bacteria                                   5656                 104                  2
phylum  Firmicutes                                  828                 211                  5
class   Bacilli                                      633                 216                  8
order   Bacillales                                   274                 268                 15
family  Bacillaceae                                  180                 356                 29
genus   Bacillus                                     122                 491                170
species Bacillus anthracis                            11                1465                354
"""


def test_parse_taxon_list_basic(cms):
    counts = cms.parse_taxon_list(_TAXON_LIST_TEXT)
    assert counts[("genus", "Bacillus")] == 122
    assert counts[("species", "Bacillus anthracis")] == 11
    assert counts[("domain", "Bacteria")] == 5656


def test_pick_taxon_skips_candidate_below_floor(cms):
    candidates = [("species", "Bacillus anthracis"), ("genus", "Bacillus")]
    hit = cms.pick_taxon(_TAXON_LIST_TEXT, candidates, min_genomes=20)
    # species has only 11 genomes (< 20) -- should skip to genus (122).
    assert hit == ("genus", "Bacillus", 122)


def test_pick_taxon_returns_most_specific_when_it_qualifies(cms):
    candidates = [("species", "Bacillus anthracis"), ("genus", "Bacillus")]
    hit = cms.pick_taxon(_TAXON_LIST_TEXT, candidates, min_genomes=5)
    assert hit == ("species", "Bacillus anthracis", 11)


def test_pick_taxon_case_insensitive_name_match(cms):
    candidates = [("genus", "bacillus")]
    hit = cms.pick_taxon(_TAXON_LIST_TEXT, candidates, min_genomes=20)
    assert hit == ("genus", "Bacillus", 122)


def test_pick_taxon_returns_none_when_nothing_qualifies(cms):
    candidates = [("species", "Bacillus anthracis")]
    assert cms.pick_taxon(_TAXON_LIST_TEXT, candidates, min_genomes=20) is None


def test_pick_taxon_returns_none_for_unknown_candidate(cms):
    candidates = [("genus", "NotARealGenus")]
    assert cms.pick_taxon(_TAXON_LIST_TEXT, candidates, min_genomes=1) is None
