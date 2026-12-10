"""Tests for utils/gather_viral_annots.py (NCBI viral annotation download
via the Assembly DB -- `datasets ... genome taxon ... --annotated`, not the
NCBI Virus `virus genome taxon` endpoint; see the module docstring for why).

Fixtures mirror real `datasets download genome taxon ... --annotated
--include cds,protein` package output confirmed by hand against a real
package (GCF_004285195.1, an Anelloviridae assembly) -- see the module
docstring for the exact format facts.
"""

import json

import pytest

from conftest import load_module, REPO_ROOT


@pytest.fixture(scope="module")
def gva():
    return load_module(REPO_ROOT / "utils" / "gather_viral_annots.py",
                        name="gather_viral_annots_test")


# --------------------------------------------------------------------------- #
# parse_jsonlines / load_fasta                                               #
# --------------------------------------------------------------------------- #

class TestParseJsonlines:
    def test_parses_each_line(self, gva):
        text = '{"a": 1}\n{"a": 2}\n'
        assert gva.parse_jsonlines(text) == [{"a": 1}, {"a": 2}]

    def test_skips_blank_lines(self, gva):
        text = '{"a": 1}\n\n\n{"a": 2}\n'
        assert gva.parse_jsonlines(text) == [{"a": 1}, {"a": 2}]

    def test_skips_unparseable_lines(self, gva):
        text = '{"a": 1}\nnot json\n{"a": 2}\n'
        assert gva.parse_jsonlines(text) == [{"a": 1}, {"a": 2}]

    def test_empty_text(self, gva):
        assert gva.parse_jsonlines("") == []


class TestLoadFasta:
    def test_basic_single_line(self, gva, tmp_path):
        f = tmp_path / "x.fna"
        f.write_text(">lcl|NC_075369.1_cds_YP_010790221.1_1 [protein_id=YP_010790221.1]\nACGTACGT\n")
        recs = gva.load_fasta(f)
        key = "lcl|NC_075369.1_cds_YP_010790221.1_1"
        assert recs[key][1] == "ACGTACGT"

    def test_multiline_sequence_is_joined(self, gva, tmp_path):
        f = tmp_path / "x.fna"
        f.write_text(">id1\nACGT\nACGT\n>id2\nTTTT\n")
        recs = gva.load_fasta(f)
        assert recs["id1"] == ("id1", "ACGTACGT")
        assert recs["id2"] == ("id2", "TTTT")

    def test_seqid_is_first_whitespace_token(self, gva, tmp_path):
        f = tmp_path / "x.faa"
        f.write_text(">YP_010790221.1 hypothetical protein [Anelloviridae sp.]\nMAAA\n")
        recs = gva.load_fasta(f)
        assert "YP_010790221.1" in recs


# --------------------------------------------------------------------------- #
# sanitize_genome_id                                                         #
# --------------------------------------------------------------------------- #

class TestSanitizeGenomeId:
    def test_leaves_assembly_accessions_unchanged(self, gva):
        assert gva.sanitize_genome_id("GCF_004285195.1") == "GCF_004285195.1"

    def test_replaces_unsafe_characters(self, gva):
        result = gva.sanitize_genome_id("weird/name[1]")
        assert "/" not in result and "[" not in result and "]" not in result

    def test_empty_string_falls_back(self, gva):
        assert gva.sanitize_genome_id("") == "unnamed"

    def test_strips_leading_trailing_dots_underscores(self, gva):
        assert gva.sanitize_genome_id("..weird__") == "weird"


# --------------------------------------------------------------------------- #
# load_assembly_report / dedupe_paired_assemblies / discover_assembly_dirs   #
# --------------------------------------------------------------------------- #

def _assembly_rec(accession, paired_accession=None, organism_name="Anelloviridae sp.",
                   taxid=2055263):
    rec = {
        "accession": accession,
        "organism": {"organismName": organism_name, "taxId": taxid},
        "assemblyInfo": {
            "submitter": "Some Lab",
            "biosample": {
                "accession": f"SAMN_{accession}",
                "geoLocName": "USA: Bethesda, MD",
                "collectedBy": "NIAID/NIH/USA",
                "latLon": "38.98 N 77.09 W",
                "owner": {"name": "National Cancer Institute"},
            },
        },
    }
    if paired_accession:
        rec["assemblyInfo"]["pairedAssembly"] = {"accession": paired_accession}
    return rec


class TestLoadAssemblyReport:
    def test_keys_by_accession(self, gva, tmp_path):
        data_dir = tmp_path
        recs = [_assembly_rec("GCF_1.1"), _assembly_rec("GCF_2.1")]
        (data_dir / "assembly_data_report.jsonl").write_text(
            "".join(json.dumps(r) + "\n" for r in recs))
        report = gva.load_assembly_report(data_dir)
        assert set(report.keys()) == {"GCF_1.1", "GCF_2.1"}

    def test_records_missing_accession_are_skipped(self, gva, tmp_path):
        (tmp_path / "assembly_data_report.jsonl").write_text(
            json.dumps({"organism": {}}) + "\n")
        assert gva.load_assembly_report(tmp_path) == {}


class TestDedupePairedAssemblies:
    def test_keeps_refseq_over_genbank_pair(self, gva):
        recs = {
            "GCA_1.1": _assembly_rec("GCA_1.1", paired_accession="GCF_1.1"),
            "GCF_1.1": _assembly_rec("GCF_1.1", paired_accession="GCA_1.1"),
        }
        kept = gva.dedupe_paired_assemblies(recs)
        assert set(kept.keys()) == {"GCF_1.1"}

    def test_order_independent_refseq_still_wins(self, gva):
        recs = {
            "GCF_1.1": _assembly_rec("GCF_1.1", paired_accession="GCA_1.1"),
            "GCA_1.1": _assembly_rec("GCA_1.1", paired_accession="GCF_1.1"),
        }
        kept = gva.dedupe_paired_assemblies(recs)
        assert set(kept.keys()) == {"GCF_1.1"}

    def test_unpaired_assemblies_both_kept(self, gva):
        recs = {
            "GCF_1.1": _assembly_rec("GCF_1.1"),
            "GCF_2.1": _assembly_rec("GCF_2.1"),
        }
        kept = gva.dedupe_paired_assemblies(recs)
        assert set(kept.keys()) == {"GCF_1.1", "GCF_2.1"}

    def test_pair_partner_not_in_result_set_is_kept(self, gva):
        # paired_accession points at an assembly that didn't match the
        # taxon query (e.g. it was filtered out by --assembly-source) --
        # nothing to dedupe against.
        recs = {"GCA_1.1": _assembly_rec("GCA_1.1", paired_accession="GCF_1.1")}
        kept = gva.dedupe_paired_assemblies(recs)
        assert set(kept.keys()) == {"GCA_1.1"}


class TestDiscoverAssemblyDirs:
    def test_finds_existing_accession_dirs(self, gva, tmp_path):
        (tmp_path / "GCF_1.1").mkdir()
        (tmp_path / "GCF_2.1").mkdir()
        dirs = gva.discover_assembly_dirs(tmp_path, ["GCF_1.1", "GCF_2.1", "GCF_3.1"])
        assert set(dirs.keys()) == {"GCF_1.1", "GCF_2.1"}
        assert dirs["GCF_1.1"] == tmp_path / "GCF_1.1"


# --------------------------------------------------------------------------- #
# parse_cds_protein_id / build_assembly_genes                                #
# --------------------------------------------------------------------------- #

class TestParseCdsProteinId:
    def test_extracts_protein_id(self, gva):
        header = ("lcl|NC_075369.1_cds_YP_010790221.1_1 [locus_tag=QKC56_gp1] "
                   "[protein_id=YP_010790221.1] [location=219..539]")
        assert gva.parse_cds_protein_id(header) == "YP_010790221.1"

    def test_missing_protein_id_returns_none(self, gva):
        header = "lcl|NC_000001.1_cds_1 [locus_tag=XYZ] [pseudo=true]"
        assert gva.parse_cds_protein_id(header) is None


class TestBuildAssemblyGenes:
    def test_pairs_cds_with_matching_protein(self, gva):
        cds_seqs = {
            "lcl|cds1": ("lcl|cds1 [protein_id=YP_1.1]", "ATGAAATAA"),
            "lcl|cds2": ("lcl|cds2 [protein_id=YP_2.1]", "ATGGCTTAA"),
        }
        prot_seqs = {
            "YP_1.1": ("YP_1.1 hypothetical protein", "MK"),
            "YP_2.1": ("YP_2.1 hypothetical protein", "MA"),
        }
        genes = gva.build_assembly_genes(cds_seqs, prot_seqs)
        assert genes == [("ATGAAATAA", "MK"), ("ATGGCTTAA", "MA")]

    def test_cds_without_protein_id_is_skipped(self, gva):
        cds_seqs = {"lcl|cds1": ("lcl|cds1 [pseudo=true]", "ATGAAATAA")}
        prot_seqs = {}
        assert gva.build_assembly_genes(cds_seqs, prot_seqs) == []

    def test_protein_id_with_no_matching_protein_record_is_skipped(self, gva):
        cds_seqs = {"lcl|cds1": ("lcl|cds1 [protein_id=YP_missing.1]", "ATGAAATAA")}
        prot_seqs = {"YP_other.1": ("YP_other.1", "MK")}
        assert gva.build_assembly_genes(cds_seqs, prot_seqs) == []

    def test_no_cds_entries_yields_nothing(self, gva):
        assert gva.build_assembly_genes({}, {}) == []


# --------------------------------------------------------------------------- #
# filter_genomes_by_gene_count                                               #
# --------------------------------------------------------------------------- #

class TestFilterGenomesByGeneCount:
    def test_drops_low_count_genome(self, gva):
        genomes = {
            "g1": {"entries": [1, 2, 3, 4]},
            "g2": {"entries": [1, 2, 3, 4]},
            "g3": {"entries": [1]},
        }
        kept, dropped = gva.filter_genomes_by_gene_count(genomes, min_frac=0.5)
        assert "g3" in dropped
        assert set(kept.keys()) == {"g1", "g2"}

    def test_empty_input(self, gva):
        kept, dropped = gva.filter_genomes_by_gene_count({})
        assert kept == {} and dropped == []

    def test_uniform_counts_keeps_all(self, gva):
        genomes = {"g1": {"entries": [1, 2]}, "g2": {"entries": [1, 2]}}
        kept, dropped = gva.filter_genomes_by_gene_count(genomes)
        assert set(kept.keys()) == {"g1", "g2"}
        assert dropped == []


# --------------------------------------------------------------------------- #
# has_internal_stop / ambiguous_base_fraction                                #
# --------------------------------------------------------------------------- #

class TestHasInternalStop:
    def test_no_stop_until_the_end(self, gva):
        assert gva.has_internal_stop("ATGAAATAA") is False

    def test_stop_before_the_end_is_flagged(self, gva):
        assert gva.has_internal_stop("ATGTAAAAA") is True

    def test_empty_sequence(self, gva):
        assert gva.has_internal_stop("") is False


class TestAmbiguousBaseFraction:
    def test_pure_acgt_is_zero(self, gva):
        assert gva.ambiguous_base_fraction("ACGTACGT") == 0.0

    def test_counts_non_acgt(self, gva):
        assert gva.ambiguous_base_fraction("ACGTNNNN") == 0.5

    def test_empty_sequence(self, gva):
        assert gva.ambiguous_base_fraction("") == 0.0


# --------------------------------------------------------------------------- #
# write_genome_fastas / write_metadata_tsv                                   #
# --------------------------------------------------------------------------- #

_CORRECT_CDS = "ATGGCTAAAGAATAA"
_CORRECT_AA = "MAKE*"


class TestWriteGenomeFastas:
    def test_writes_genes_in_order(self, gva, tmp_path):
        genomes = {
            "GCF_1.1": {"entries": [
                (_CORRECT_CDS, _CORRECT_AA),
                (_CORRECT_CDS, _CORRECT_AA),
            ]},
        }
        nucl_dir = tmp_path / "nucl"
        prot_dir = tmp_path / "prot"
        written = gva.write_genome_fastas(genomes, nucl_dir, prot_dir)
        assert written == {"GCF_1.1": 2}
        nt_out = (nucl_dir / "GCF_1.1.fna").read_text()
        assert ">GCF_1.1_1" in nt_out and ">GCF_1.1_2" in nt_out
        aa_out = (prot_dir / "GCF_1.1.faa").read_text()
        # trailing stop stripped from protein sequence
        assert aa_out == ">GCF_1.1_1\nMAKE\n>GCF_1.1_2\nMAKE\n"

    def test_internal_stop_gene_is_skipped(self, gva, tmp_path):
        nt_with_early_stop = "ATGTAAGCTAAAGAATAA"  # M * A K E *
        genomes = {"g1": {"entries": [(nt_with_early_stop, "MAKE*")]}}
        written = gva.write_genome_fastas(genomes, tmp_path / "nucl", tmp_path / "prot")
        assert written == {}
        assert not (tmp_path / "nucl" / "g1.fna").exists()

    def test_too_ambiguous_gene_is_skipped(self, gva, tmp_path):
        nt_ambiguous = "ATGNNNNNNNNNNNNNN"
        genomes = {"g1": {"entries": [(nt_ambiguous, "MAKE")]}}
        written = gva.write_genome_fastas(genomes, tmp_path / "nucl", tmp_path / "prot")
        assert written == {}

    def test_genome_with_zero_usable_genes_is_dropped(self, gva, tmp_path):
        genomes = {"g1": {"entries": [("ATGTAAGCTAAA", "MAKE")]}}  # internal stop
        written = gva.write_genome_fastas(genomes, tmp_path / "nucl", tmp_path / "prot")
        assert written == {}

    def test_genome_id_sanitized(self, gva, tmp_path):
        genomes = {"weird/id[1]": {"entries": [(_CORRECT_CDS, _CORRECT_AA)]}}
        written = gva.write_genome_fastas(genomes, tmp_path / "nucl", tmp_path / "prot")
        genome_id = next(iter(written))
        assert genome_id == gva.sanitize_genome_id("weird/id[1]")
        assert "/" not in genome_id and "[" not in genome_id


class TestWriteMetadataTsv:
    def test_columns_and_order(self, gva, tmp_path):
        assembly_report = {"GCF_1.1": _assembly_rec("GCF_1.1")}
        out = tmp_path / "all_asm_acc_metadata"
        gva.write_metadata_tsv(["GCF_1.1"], assembly_report, out)
        fields = out.read_text().strip().split(" ")
        # Exactly 13 columns -- a raw space in species/geo would silently
        # produce more, shifting every later column for a whitespace-split
        # reader (see annotate_tree_by_country.py's parse_metadata).
        assert len(fields) == 13
        assert fields[0] == "GCF_1.1"
        assert fields[1] == "Anelloviridae_sp."
        assert fields[3] == "SAMN_GCF_1.1"  # real biosample accession
        assert fields[4] == "2055263"
        assert fields[7] == "USA:_Bethesda,_MD"  # geo_loc
        assert fields[8] == "NIAID/NIH/USA"  # collected_by
        assert fields[10] == "National_Cancer_Institute"  # biosample_owner
        assert fields[11] == "Some_Lab"  # asm_submitter
        assert fields[12] == "38.98_N_77.09_W"  # lat_lon

    def test_missing_fields_fall_back_to_na(self, gva, tmp_path):
        assembly_report = {"GCF_1.1": {"accession": "GCF_1.1"}}
        out = tmp_path / "all_asm_acc_metadata"
        gva.write_metadata_tsv(["GCF_1.1"], assembly_report, out)
        fields = out.read_text().strip().split(" ")
        assert len(fields) == 13
        assert fields[3] == "GCF_1.1"  # biosample falls back to genome_id
        assert fields[7:13] == ["NA", "NA", "NA", "NA", "NA", "NA"]

    def test_missing_report_entry_writes_blank_species_and_taxid(self, gva, tmp_path):
        out = tmp_path / "all_asm_acc_metadata"
        gva.write_metadata_tsv(["UNKNOWN_ACC"], {}, out)
        fields = out.read_text().strip().split(" ")
        assert len(fields) == 13
        assert fields[0] == "UNKNOWN_ACC"
        assert fields[4] == ""  # taxid blank, no report entry
