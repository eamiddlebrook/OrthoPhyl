#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checkm1_marker_sets.py

Helpers for CheckM 1.4.0's `--checkm-marker-set auto|reps|lineage|taxon` modes
(see utils/gather_filter_asms.sh). These let genome QC skip placing every
genome in CheckM's reference tree (the memory-hungry gPlace step) while still
getting the same marker set `lineage_wf` would have chosen.

Why this works: CheckM's own marker-set selection is a deterministic lookup,
not a per-genome computation. `checkm/markerSets.py`'s
`BinMarkerSets.setLineageSpecificSelectedMarkerSet` walks a global
UID -> selected-UID map (DefaultValues.SELECTED_MARKER_SETS) starting from the
genome's most-specific placement node. Two genomes placed at the same node
always resolve to the same selected marker set. So instead of placing every
genome, place a few diverse representatives, then copy each rep's full
`lineage.ms` entry (the whole chain of marker sets from its placement node to
the tree root) onto every genome assigned to that rep -- `checkm analyze`/`qa`
will walk the identical chain and land on the identical selected set.

`lineage.ms` line format (one line per bin, written by
`checkm.markerSets.BinMarkerSets.write`):
    binId \t numMarkerSets \t UID \t lineageStr \t numGenomes \t markerSetStr \
        [ \t UID \t lineageStr \t numGenomes \t markerSetStr ]*
ordered most-specific first. The UID field is stored with its "UID" prefix
(e.g. "UID940"), matching what `checkm qa`'s "Marker lineage" column prints
in parentheses, e.g. "s__anthracis (UID940)".

All functions here are pure / file-in-file-out so they can be unit-tested
without running checkm or mash. The CLI wraps them for use from bash.
"""
import argparse
import gzip
import os
import re
import sys

_UID_RE = re.compile(r"\(UID(\d+)\)")
_LINEAGE_HEADER = "# [Lineage Marker File]\n"

# Matches one row of `checkm taxon_list` output, e.g.:
#   "  genus   Bacillus                          122           491              170   "
#   "  species Bacillus anthracis                 11          1465              354   "
# Taxon names may contain spaces (species are binomial), so the name is
# everything between the rank and the three trailing integer columns.
_TAXON_ROW_RE = re.compile(
    r"^\s*(\S+)\s+(.+?)\s+(\d+)\s+(\d+)\s+(\d+)\s*$"
)


def parse_selected_uid(marker_lineage):
    """Extract 'UID902' from a "Marker lineage" string like 'g__Bacillus (UID902)'.

    Returns None if no UID is found (e.g. for a taxonomic/HMM marker set,
    which has no parenthesized UID).
    """
    m = _UID_RE.search(marker_lineage or "")
    if not m:
        return None
    return "UID" + m.group(1)


def _open_maybe_gzip(path, mode="rt"):
    """Open `path` as gzip if it looks gzip-compressed, else as plain text."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, mode)
    return open(path, mode)


def read_lineage_ms(path):
    """Read a lineage.ms file (plain or gzip-compressed).

    Returns (header_line, {bin_id: rest_of_line}) where rest_of_line is
    everything after the bin id's tab, with the trailing newline stripped,
    i.e. "numMarkerSets\tUID\t...".
    """
    bin_to_rest = {}
    with _open_maybe_gzip(path) as fh:
        header = fh.readline()
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            bin_id, _, rest = line.partition("\t")
            bin_to_rest[bin_id] = rest
    return header, bin_to_rest


def write_lineage_ms(path, header, bin_to_rest):
    """Write a lineage.ms file from a header line and {bin_id: rest_of_line}.

    Bin ids are written in sorted order for a reproducible file.
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        fh.write(header if header.endswith("\n") else header + "\n")
        for bin_id in sorted(bin_to_rest):
            fh.write(bin_id + "\t" + bin_to_rest[bin_id] + "\n")


def build_lineage_ms(rep_lines, assignment, out_path, header=_LINEAGE_HEADER):
    """Build a full-size lineage.ms by copying each rep's marker-set chain
    onto every genome assigned to that rep.

    Args:
      rep_lines:  {rep_name: rest_of_line} as returned by read_lineage_ms,
                  keyed by the rep's own bin id (genome name) in the lineage.ms
                  produced by running `lineage_wf` on just the reps.
      assignment: {genome_name: rep_name} for every genome to include
                  (reps included -- a rep's row maps to itself).
      out_path:   path to write the combined lineage.ms to.

    Raises KeyError if assignment references a rep_name missing from rep_lines.
    """
    bin_to_rest = {}
    for genome_name, rep_name in assignment.items():
        bin_to_rest[genome_name] = rep_lines[rep_name]
    write_lineage_ms(out_path, header, bin_to_rest)
    return bin_to_rest


def rep_selected_uids(rep_quality_report_rows):
    """Extract each rep's selected UID from parsed quality_report.tsv rows.

    Args:
      rep_quality_report_rows: {rep_name: marker_lineage_string}, i.e. the
        "Marker lineage" column of quality_report.tsv for the rep-only run.

    Returns {rep_name: uid_or_None}.
    """
    return {name: parse_selected_uid(ml) for name, ml in rep_quality_report_rows.items()}


def reps_agree(rep_uids):
    """True if every rep resolved to the same selected UID (and at least one did).

    Args:
      rep_uids: {rep_name: uid_or_None}, as from rep_selected_uids.
    """
    uids = set(rep_uids.values())
    return len(uids) == 1 and None not in uids


def assign_nearest_rep(dist_rows, rep_names=None):
    """Assign each genome to its MASH-nearest representative.

    Args:
      dist_rows: {genome_name: {rep_name: distance}}. A genome missing a
        distance to a given rep is treated as maximally distant to it.
      rep_names: optional explicit set of valid rep names; if given, any
        rep not in this set is ignored when picking the minimum.

    Returns {genome_name: rep_name}. Ties are broken by the lexicographically
    smallest rep name, for determinism.
    """
    assignment = {}
    for genome_name, row in dist_rows.items():
        candidates = row if rep_names is None else {
            r: d for r, d in row.items() if r in rep_names
        }
        if not candidates:
            continue
        best_rep = min(candidates.items(), key=lambda kv: (kv[1], kv[0]))[0]
        assignment[genome_name] = best_rep
    return assignment


def parse_dist_rows(text):
    """Parse 'genome_name\\trep_name\\tdistance' lines (as produced by bash
    looping `mash dist` over every non-rep genome against the rep sketch)
    into {genome_name: {rep_name: distance}} for assign_nearest_rep.

    A genome may appear on multiple lines (one per rep); blank lines and
    lines that don't parse as three tab-separated fields are skipped.
    """
    dist_rows = {}
    for line in text.splitlines():
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) != 3:
            continue
        genome_name, rep_name, distance = parts
        try:
            distance = float(distance)
        except ValueError:
            continue
        dist_rows.setdefault(genome_name, {})[rep_name] = distance
    return dist_rows


def parse_checkm_taxon_spec(spec):
    """Parse a '--checkm-taxon' CLI value "rank:Name;rank:Name" into
    [(rank, name), ...], most specific first (left to right), skipping blanks.
    """
    candidates = []
    for chunk in (spec or "").split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        rank, _, name = chunk.partition(":")
        rank = rank.strip().lower()
        name = name.strip()
        if rank and name:
            candidates.append((rank, name))
    return candidates


def parse_taxon_list(taxon_list_text):
    """Parse `checkm taxon_list` stdout into {(rank, name): genome_count}.

    Name matching downstream should be done case-insensitively since CheckM's
    2015-era taxon labels don't always match current nomenclature case.
    """
    counts = {}
    for line in taxon_list_text.splitlines():
        m = _TAXON_ROW_RE.match(line)
        if not m:
            continue
        rank, name, genomes, _markers, _sets = m.groups()
        rank = rank.strip().lower()
        if rank in ("rank", "----", ""):
            continue
        try:
            genomes = int(genomes)
        except ValueError:
            continue
        counts[(rank, name.strip())] = genomes
    return counts


def pick_taxon(taxon_list_text, candidates, min_genomes=20):
    """Pick the most-specific candidate taxon with at least `min_genomes` genomes.

    Args:
      taxon_list_text: raw stdout of `checkm taxon_list` (all ranks).
      candidates:       [(rank, name), ...], most specific first.
      min_genomes:      floor on the taxon set's genome count.

    Returns (rank, name, genomes) for the first qualifying candidate (case-
    insensitive name match), or None if none qualify.
    """
    counts = parse_taxon_list(taxon_list_text)
    lookup = {(rank, name.lower()): (rank, name, n) for (rank, name), n in counts.items()}
    for rank, name in candidates:
        hit = lookup.get((rank.lower(), name.lower()))
        if hit and hit[2] >= min_genomes:
            return hit
    return None


def _cmd_pick_taxon(args):
    with open(args.taxon_list_file) as fh:
        text = fh.read()
    candidates = parse_checkm_taxon_spec(args.candidates)
    hit = pick_taxon(text, candidates, min_genomes=args.min_genomes)
    if hit is None:
        sys.stderr.write(
            "No candidate taxon met the --checkm-taxon-min-genomes floor (%d)\n"
            % args.min_genomes
        )
        return 1
    rank, name, genomes = hit
    print("%s\t%s\t%d" % (rank, name, genomes))
    return 0


def _cmd_build_lineage_ms(args):
    _header, rep_lines = read_lineage_ms(args.rep_lineage_ms)
    assignment = {}
    with open(args.assignment) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            genome_name, _, rep_name = line.partition("\t")
            assignment[genome_name] = rep_name
    try:
        build_lineage_ms(rep_lines, assignment, args.out)
    except KeyError as exc:
        sys.stderr.write(
            "Assignment references rep %s not present in %s\n"
            % (exc, args.rep_lineage_ms)
        )
        return 1
    print("Wrote %d bin(s) to %s" % (len(assignment), args.out))
    return 0


def _cmd_assign_reps(args):
    with open(args.dist_tsv) as fh:
        text = fh.read()
    dist_rows = parse_dist_rows(text)
    rep_names = None
    if args.rep_names:
        with open(args.rep_names) as fh:
            rep_names = {line.strip() for line in fh if line.strip()}
    assignment = assign_nearest_rep(dist_rows, rep_names=rep_names)
    missing = sorted(set(dist_rows) - set(assignment))
    if missing:
        sys.stderr.write(
            "WARNING: %d genome(s) had no valid rep distance and were skipped: %s\n"
            % (len(missing), ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else ""))
        )
    with open(args.out, "w") as fh:
        for genome_name in sorted(assignment):
            fh.write(genome_name + "\t" + assignment[genome_name] + "\n")
    print("Assigned %d genome(s) to %d rep(s)" % (len(assignment), len(set(assignment.values()))))
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Helpers for CheckM1 --checkm-marker-set modes "
                    "(reps/auto/taxon marker-set assignment without full placement)."
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    pt = sub.add_parser("pick-taxon", help="Pick the most-specific qualifying "
                         "named taxon marker set from `checkm taxon_list` output.")
    pt.add_argument("--taxon-list-file", required=True,
                     help="File containing `checkm taxon_list` stdout.")
    pt.add_argument("--candidates", required=True,
                     help="'rank:Name;rank:Name' candidates, most specific first.")
    pt.add_argument("--min-genomes", type=int, default=20,
                     help="Minimum genome count for a taxon set to qualify (default 20).")
    pt.set_defaults(func=_cmd_pick_taxon)

    bl = sub.add_parser("build-lineage-ms", help="Build a full-size lineage.ms "
                         "by copying each rep's marker-set chain onto its assigned genomes.")
    bl.add_argument("--rep-lineage-ms", required=True,
                     help="lineage.ms(.gz) produced by running lineage_wf on the reps only.")
    bl.add_argument("--assignment", required=True,
                     help="Tab-separated 'genome_name<TAB>rep_name' lines (one per genome, "
                          "reps included mapping to themselves).")
    bl.add_argument("--out", required=True, help="Output lineage.ms path.")
    bl.set_defaults(func=_cmd_build_lineage_ms)

    ar = sub.add_parser("assign-reps", help="Assign each genome to its MASH-nearest "
                         "representative from a bash-produced distance table.")
    ar.add_argument("--dist-tsv", required=True,
                     help="'genome_name<TAB>rep_name<TAB>distance' lines, one per "
                          "(genome, rep) pair (e.g. from looping `mash dist` over reps).")
    ar.add_argument("--rep-names", default=None,
                     help="Optional file of valid rep names, one per line, to restrict "
                          "the minimum to (ignored if not given).")
    ar.add_argument("--out", required=True,
                     help="Output 'genome_name<TAB>rep_name' assignment path.")
    ar.set_defaults(func=_cmd_assign_reps)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
