#!/usr/bin/env python3
"""Fetch NCBI's existing CDS+protein annotations for a viral taxon.

Pulls from NCBI's **Assembly database** -- the same resource bacterial
genomes come from -- via `datasets ... genome taxon ... --annotated
--include cds,protein`, not NCBI Virus's `virus genome taxon` endpoint.
NCBI Virus is a nucleotide-*record* resource: it pools in every submitted
GenBank/RefSeq sequence under a taxon, including partial/single-gene
surveillance sequences that were never assembled as a genome, so it can
return 100x+ more "genomes" than the taxon actually has real assemblies
(confirmed against a real family: 36,586 NCBI Virus records vs 843
Assembly-DB entries, only 195 of them annotated). The Assembly endpoint
gives exactly the GenBank/RefSeq assemblies a user sees in NCBI's taxonomy
browser genome count.

This script splits a `datasets download genome taxon` package -- one
`<accession>/cds_from_genomic.fna` + `<accession>/protein.faa` pair per
assembly, already bundled together -- into `annots_nucls/<accession>.fna` +
`annots_prots/<accession>.faa` pairs suitable for OrthoPhyl.sh's/
ReLeaf.sh's `-a trans_dir,prots_dir` input, so the expensive VADR/VIGOR4
annotation path (see `python_scripts/viral_annotate.py`) only ever runs on
user-supplied query genomes, never on all of NCBI.

Key format facts this module's logic depends on, confirmed against a real
`datasets download genome taxon ... --annotated --include cds,protein`
package (not guessed):

- Each matching assembly gets its own subdirectory named exactly by its
  accession (e.g. ``GCF_004285195.1/``), containing `cds_from_genomic.fna`
  and `protein.faa` already correctly spliced/oriented by NCBI's own
  annotation pipeline (RefSeq/PGAP or GenBank-submitter annotation) -- unlike
  NCBI Virus's pooled `cds.fna`, there is no strand/frame guessing needed
  here; a segmented virus's segments arrive as multiple contigs/sequences
  within ONE assembly directory, so there's no isolate-name cross-accession
  grouping to do either.
- `cds_from_genomic.fna` headers carry the matching protein's accession as
  ``[protein_id=...]``, e.g.
  ``>lcl|NC_075369.1_cds_YP_010790221.1_1 [locus_tag=...]
  [protein_id=YP_010790221.1] ...`` -- this is the join key back to
  `protein.faa`, whose headers are keyed by that same protein accession
  (``>YP_010790221.1 ...``). A CDS with no `protein_id` (e.g. a pseudogene)
  has no protein product and is skipped.
- The package's `assembly_data_report.jsonl` carries one record per
  assembly, keyed by top-level ``accession``, with real BioSample metadata
  (``assemblyInfo.biosample.accession/geoLocName/collectedBy/latLon/owner``)
  and ``assemblyInfo.submitter`` -- richer than NCBI Virus's packages, which
  carry no BioSample at all.
- A genome-taxon query can return both halves of a RefSeq/GenBank assembly
  pair (each lists the other under ``assemblyInfo.pairedAssembly.accession``);
  `dedupe_paired_assemblies` keeps the RefSeq (GCF_) copy.
"""

import argparse
import json
import re
import statistics
import subprocess
import sys
import zipfile
from pathlib import Path

STOP_CODONS = {"TAA", "TAG", "TGA"}
_UNSAFE_CHARS = re.compile(r"[^A-Za-z0-9_.-]")
_PROTEIN_ID_RE = re.compile(r"\[protein_id=([^\]]+)\]")


# --------------------------------------------------------------------------- #
# Pure parsing / grouping / QC (unit-tested directly, no subprocess/network). #
# --------------------------------------------------------------------------- #

def parse_jsonlines(text):
    """Parse newline-delimited JSON, skipping blank lines and unparseable
    noise (e.g. a stray `datasets` CLI update notice sharing the stream)."""
    records = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return records


def load_fasta(path):
    """Parse a multi-FASTA into ``{seqid: (header, sequence)}``.

    ``seqid`` is the token up to the first whitespace after '>' -- matches
    how `datasets`' per-assembly cds_from_genomic.fna/protein.faa key each
    record.
    """
    records = {}
    seqid = None
    header = None
    chunks = []
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith(">"):
                if seqid is not None:
                    records[seqid] = (header, "".join(chunks))
                header = line[1:]
                seqid = header.split(None, 1)[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if seqid is not None:
            records[seqid] = (header, "".join(chunks))
    return records


def sanitize_genome_id(raw):
    """Turn an accession (or any free text) into a safe filename stem."""
    safe = _UNSAFE_CHARS.sub("_", raw.strip())
    safe = safe.strip("_.")
    return safe or "unnamed"


def load_assembly_report(data_dir):
    """Parse a downloaded package's `assembly_data_report.jsonl` into
    ``{accession: record}``."""
    path = Path(data_dir) / "assembly_data_report.jsonl"
    recs = parse_jsonlines(path.read_text())
    return {r["accession"]: r for r in recs if r.get("accession")}


def dedupe_paired_assemblies(records_by_accession):
    """Drop the GenBank half of a RefSeq/GenBank assembly pair, keeping the
    RefSeq (GCF_) copy when both are present in the query results.

    Each half lists the other under ``assemblyInfo.pairedAssembly.accession``.
    Returns a new ``{accession: record}`` dict.
    """
    kept = dict(records_by_accession)
    for acc, rec in records_by_accession.items():
        paired = (rec.get("assemblyInfo") or {}).get("pairedAssembly") or {}
        paired_acc = paired.get("accession")
        if not paired_acc or paired_acc not in kept:
            continue
        if acc.startswith("GCA_") and paired_acc.startswith("GCF_"):
            kept.pop(acc, None)
        elif acc.startswith("GCF_") and paired_acc.startswith("GCA_"):
            kept.pop(paired_acc, None)
    return kept


def discover_assembly_dirs(data_dir, accessions):
    """Return ``{accession: directory}`` for each requested accession present
    as a per-assembly subdirectory of a downloaded
    `datasets download genome ...` package."""
    data_dir = Path(data_dir)
    return {acc: data_dir / acc for acc in accessions if (data_dir / acc).is_dir()}


def parse_cds_protein_id(header):
    """Pull the protein accession out of a cds_from_genomic.fna header, e.g.
    ``[protein_id=YP_010790221.1]``. Returns ``None`` if absent -- a CDS with
    no protein product (e.g. a pseudogene) has nothing to pair."""
    m = _PROTEIN_ID_RE.search(header)
    return m.group(1) if m else None


def build_assembly_genes(cds_seqs, prot_seqs):
    """Pair each CDS in one assembly's cds_from_genomic.fna with its protein
    in the sibling protein.faa, by protein_id.

    ``cds_seqs``/``prot_seqs`` are ``{seqid: (header, sequence)}`` dicts from
    `load_fasta`, in file order. Returns an ordered list of
    ``(nt_seq, aa_seq)`` tuples; a CDS with no protein_id or no matching
    protein record is skipped.
    """
    genes = []
    for header, nt_seq in cds_seqs.values():
        protein_id = parse_cds_protein_id(header)
        if protein_id is None:
            continue
        prot_rec = prot_seqs.get(protein_id)
        if prot_rec is None:
            continue
        genes.append((nt_seq, prot_rec[1]))
    return genes


def filter_genomes_by_gene_count(genomes, min_frac=0.5):
    """Drop genomes with unusually few CDS relative to the taxon's norm.

    A crude per-genome QC stand-in for CheckM2 (which only works on cellular
    genomes, see ``viral_min_genomes``/the wrapper's auto-``skip_qc`` for
    viral `--genome-dir` builds): drop any genome whose CDS count is below
    ``min_frac`` times the across-genome median. Returns ``(kept, dropped_ids)``.
    """
    if not genomes:
        return {}, []
    counts = {gid: len(g["entries"]) for gid, g in genomes.items()}
    median = statistics.median(counts.values())
    threshold = median * min_frac
    kept = {gid: g for gid, g in genomes.items() if counts[gid] >= threshold}
    dropped = [gid for gid in genomes if gid not in kept]
    return kept, dropped


def has_internal_stop(nt_seq):
    """True if an in-frame stop codon appears before the final codon."""
    seq = nt_seq.upper().replace("\n", "")
    usable_len = len(seq) - (len(seq) % 3)
    codons = [seq[i:i + 3] for i in range(0, usable_len, 3)]
    if not codons:
        return False
    return any(c in STOP_CODONS for c in codons[:-1])


def ambiguous_base_fraction(nt_seq):
    """Fraction of non-ACGT characters in a nucleotide sequence."""
    seq = nt_seq.upper()
    if not seq:
        return 0.0
    n_ambig = sum(1 for c in seq if c not in "ACGT")
    return n_ambig / len(seq)


def write_genome_fastas(genomes, nucl_dir, prot_dir, max_ambiguous_frac=0.05):
    """Write one ``<genome_id>.fna``/``.faa`` pair per genome.

    Genes are renumbered ``<genome_id>_<n>`` (1-based, in entry order) so
    nucleotide and protein headers match exactly, mirroring the convention
    the rest of OrthoPhyl expects from an annotator
    (`python_scripts/viral_annotate.py`'s ``normalize_records`` does the same
    for the VADR/VIGOR4 path). A gene is skipped (and logged) when its
    nucleotide sequence contains an in-frame stop before its end, or exceeds
    ``max_ambiguous_frac`` non-ACGT bases. A genome that loses every gene
    this way is dropped entirely.

    Returns ``{genome_id: n_genes_written}``.
    """
    nucl_dir = Path(nucl_dir)
    prot_dir = Path(prot_dir)
    nucl_dir.mkdir(parents=True, exist_ok=True)
    prot_dir.mkdir(parents=True, exist_ok=True)

    written = {}
    for accession, g in genomes.items():
        genome_id = sanitize_genome_id(accession)
        nt_lines = []
        aa_lines = []
        n = 0
        for nt_seq, aa_seq in g["entries"]:
            if has_internal_stop(nt_seq):
                print(f"[gather_viral_annots] {genome_id}: internal stop in "
                      f"a CDS, skipping gene", file=sys.stderr)
                continue
            if ambiguous_base_fraction(nt_seq) > max_ambiguous_frac:
                print(f"[gather_viral_annots] {genome_id}: too many "
                      f"ambiguous bases in a CDS, skipping gene",
                      file=sys.stderr)
                continue
            n += 1
            gene_id = f"{genome_id}_{n}"
            nt_lines.append(f">{gene_id}\n{nt_seq}\n")
            aa_lines.append(f">{gene_id}\n{aa_seq.rstrip('*')}\n")
        if n == 0:
            print(f"[gather_viral_annots] {genome_id}: no usable genes, "
                  f"dropping", file=sys.stderr)
            continue
        (nucl_dir / f"{genome_id}.fna").write_text("".join(nt_lines))
        (prot_dir / f"{genome_id}.faa").write_text("".join(aa_lines))
        written[genome_id] = n
    return written


def _field_or_na(value):
    value = (value or "").strip()
    return value if value else "NA"


def _sanitize_field(value):
    """Collapse internal whitespace to underscores so a field can never
    split a space-delimited row (mirrors parse_asm_metadata.py's
    sanitize_field)."""
    return "_".join(str(value).split())


def write_metadata_tsv(written_genome_ids, assembly_report, out_path):
    """Write ``all_asm_acc_metadata`` in the existing space-delimited format.

    Column order (see ``parse_asm_metadata.py``'s ``project_metadata``, which
    every downstream reader -- `annotate_tree_by_country.py`, the wrapper's
    ``--geo`` metadata copy -- keys off of by position, not header)::

        accession species species.strain biosample taxid taxcheck
        excl_from_refseq geo_loc collected_by sequenced_by biosample_owner
        asm_submitter lat_lon

    Unlike the old NCBI-Virus-pooled path, Assembly-DB records carry a real
    BioSample, so biosample/geo_loc/collected_by/biosample_owner/asm_submitter
    /lat_lon are populated from ``assemblyInfo.biosample``/``.submitter``
    instead of being hardcoded "NA". ``sequenced_by`` has no clean Assembly-DB
    equivalent (``sequencingTech`` names a platform, not a sequencing center)
    and stays "NA". ``taxcheck``/``excl_from_refseq`` have no virus-package
    equivalent either and stay "NA".

    Every field is whitespace-collapsed-then-underscored, matching
    ``parse_asm_metadata.py``'s ``sanitize_field`` -- a species name
    ("Norovirus GII") or geo_loc value ("Japan: Tokyo") containing a raw
    space would otherwise split into extra columns and shift every field
    after it for whitespace-splitting readers like this file's own
    ``annotate_tree_by_country.py``.
    """
    lines = []
    for genome_id in written_genome_ids:
        rec = assembly_report.get(genome_id, {})
        organism = rec.get("organism") or {}
        species = _sanitize_field(organism.get("organismName", ""))
        taxid = str(organism.get("taxId", ""))
        assembly_info = rec.get("assemblyInfo") or {}
        biosample = assembly_info.get("biosample") or {}
        biosample_acc = biosample.get("accession") or genome_id
        geo = _field_or_na(_sanitize_field(biosample.get("geoLocName", "")))
        collected_by = _field_or_na(_sanitize_field(biosample.get("collectedBy", "")))
        owner = _field_or_na(_sanitize_field((biosample.get("owner") or {}).get("name", "")))
        submitter = _field_or_na(_sanitize_field(assembly_info.get("submitter", "")))
        lat_lon = _field_or_na(_sanitize_field(biosample.get("latLon", "")))
        lines.append(" ".join([
            genome_id, species, f"{species}.{genome_id}", biosample_acc,
            taxid, "NA", "NA", geo, collected_by, "NA", owner, submitter,
            lat_lon,
        ]))
    Path(out_path).write_text("".join(f"{l}\n" for l in lines))


# --------------------------------------------------------------------------- #
# Thin subprocess/filesystem wrappers (not unit-tested against real network). #
# --------------------------------------------------------------------------- #

def fetch_assembly_summary(taxon, datasets_bin="datasets", extra_filters=None):
    """Run ``datasets summary genome taxon ... --annotated`` and return
    parsed records.

    Used only to count matching genomes before committing to a full
    download (the `--max-total-genomes` guardrail).
    """
    cmd = [datasets_bin, "summary", "genome", "taxon", taxon,
           "--annotated", "--as-json-lines"]
    cmd.extend(extra_filters or [])
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return parse_jsonlines(proc.stdout)


def download_genome_package(taxon, dest_zip, datasets_bin="datasets",
                             extra_filters=None):
    """Run ``datasets download genome taxon ... --annotated --include
    cds,protein`` into ``dest_zip``."""
    cmd = [datasets_bin, "download", "genome", "taxon", taxon,
           "--annotated", "--include", "cds,protein",
           "--filename", str(dest_zip), "--no-progressbar"]
    cmd.extend(extra_filters or [])
    subprocess.run(cmd, check=True)


def unpack_package(zip_path, dest_dir):
    """Unzip a `datasets` genome package and return its ``data/`` dir."""
    dest_dir = Path(dest_dir)
    with zipfile.ZipFile(zip_path) as zf:
        zf.extractall(dest_dir)
    return dest_dir / "ncbi_dataset" / "data"


# --------------------------------------------------------------------------- #
# CLI entry point                                                             #
# --------------------------------------------------------------------------- #

def run(taxon, out_dir, datasets_bin="datasets", extra_filters=None,
        max_total_genomes=None, min_gene_frac=0.5, max_ambiguous_frac=0.05):
    """End-to-end: summarize -> guardrail -> download -> pair -> QC -> write.

    Returns a dict summary (genome counts at each stage) for logging/tests.
    """
    extra_filters = extra_filters or []
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if max_total_genomes is not None:
        summary = fetch_assembly_summary(taxon, datasets_bin, extra_filters)
        if len(summary) > max_total_genomes:
            raise RuntimeError(
                f"{taxon}: {len(summary)} annotated assemblies exceed "
                f"--max-total-genomes {max_total_genomes}. Narrow the taxon "
                f"with --complete-only/--refseq/--released-after, or raise "
                f"the ceiling.")

    zip_path = out_dir / "genome_package.zip"
    download_genome_package(taxon, zip_path, datasets_bin, extra_filters)
    data_dir = unpack_package(zip_path, out_dir / "unpacked")

    assembly_report = load_assembly_report(data_dir)
    assembly_report = dedupe_paired_assemblies(assembly_report)

    genomes = {}
    assembly_dirs = discover_assembly_dirs(data_dir, assembly_report.keys())
    for accession, assembly_dir in assembly_dirs.items():
        cds_file = assembly_dir / "cds_from_genomic.fna"
        prot_file = assembly_dir / "protein.faa"
        if not cds_file.exists() or not prot_file.exists():
            print(f"[gather_viral_annots] {accession}: missing "
                  f"cds_from_genomic.fna/protein.faa, skipping",
                  file=sys.stderr)
            continue
        genes = build_assembly_genes(load_fasta(cds_file), load_fasta(prot_file))
        if not genes:
            print(f"[gather_viral_annots] {accession}: no CDS/protein pairs "
                  f"resolved, skipping", file=sys.stderr)
            continue
        genomes[accession] = {"entries": genes}

    n_before_qc = len(genomes)
    genomes, dropped = filter_genomes_by_gene_count(genomes, min_gene_frac)
    if dropped:
        print(f"[gather_viral_annots] dropped {len(dropped)} low-gene-count "
              f"genome(s): {', '.join(dropped)}", file=sys.stderr)

    nucl_dir = out_dir / "annots_nucls"
    prot_dir = out_dir / "annots_prots"
    written = write_genome_fastas(genomes, nucl_dir, prot_dir, max_ambiguous_frac)
    write_metadata_tsv(list(written.keys()), assembly_report,
                        out_dir / "all_asm_acc_metadata")

    return {
        "n_assemblies_in_package": len(assembly_report),
        "n_genomes_with_genes": n_before_qc,
        "n_genomes_after_qc": len(genomes),
        "n_genomes_written": len(written),
        "nucl_dir": str(nucl_dir),
        "prot_dir": str(prot_dir),
    }


def main():
    p = argparse.ArgumentParser(
        description="Download NCBI's existing CDS+protein annotations for a "
                     "viral taxon's genome assemblies, split per genome.")
    p.add_argument("taxon", help="Taxon name or NCBI taxid, as accepted by "
                                  "`datasets ... genome taxon`.")
    p.add_argument("--out-dir", required=True, type=Path)
    p.add_argument("--datasets-bin", default="datasets")
    p.add_argument("--complete-only", action="store_true",
                    help="Limit to assembly-level=complete genome.")
    p.add_argument("--refseq", action="store_true",
                    help="Limit to RefSeq (GCF_) assemblies only.")
    p.add_argument("--released-after", default=None)
    p.add_argument("--max-total-genomes", type=int, default=None)
    p.add_argument("--min-gene-frac", type=float, default=0.5)
    p.add_argument("--max-ambiguous-frac", type=float, default=0.05)
    args = p.parse_args()

    extra_filters = []
    if args.complete_only:
        extra_filters.extend(["--assembly-level", "complete"])
    if args.refseq:
        extra_filters.extend(["--assembly-source", "refseq"])
    if args.released_after:
        extra_filters.extend(["--released-after", args.released_after])

    summary = run(args.taxon, args.out_dir, args.datasets_bin, extra_filters,
                  args.max_total_genomes, args.min_gene_frac,
                  args.max_ambiguous_frac)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
