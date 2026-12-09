#!/usr/bin/env python3
"""
Plot geographic distance vs. patristic (tree) distance for genome pairs in
an OrthoPhyl species tree -- a companion figure to annotate_tree_by_country.py,
which this script imports for geo-metadata parsing, country->lat/lon
resolution, and the patristic-distance tree machinery rather than
duplicating it.

Country-level geo distance: like the rest of --geo, there is no per-sample
coordinate, only country/region of origin, so the geo distance between two
genomes is the great-circle distance between their two countries' centroids
(0 for a same-country pair). This is the same approximation
annotate_tree_by_country.py makes when placing samples on its map.

Produces one combined figure per tree: an alpha-blended scatter panel (so
heavily overlapping points still read as a denser blob) next to a hexbin
density panel (an explicit per-cell pair count), plus a TSV of the
(possibly subsampled) pairs actually plotted.

Example:
    python geo_patristic_scatter.py \\
        --trees-dir /path/to/FINAL_SPECIES_TREES \\
        --metadata  /path/to/all_asm_acc_metadata \\
        --out-dir   /path/to/03_results/figures
"""

import argparse
import itertools
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import annotate_tree_by_country as atc  # noqa: E402


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot geographic distance vs. patristic distance for genome "
                     "pairs in an OrthoPhyl species tree.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--tree", default=None,
                   help="Path to a single Newick tree (.nwk/.tree/.treefile). "
                        "Mutually exclusive with --trees-dir.")
    p.add_argument("--trees-dir", default=None,
                   help="Directory containing Newick files (*.nwk/*.tree/*.treefile), "
                        "e.g. a FINAL_SPECIES_TREES directory. Mutually exclusive with --tree.")
    p.add_argument("--metadata", default=None,
                   help="Path to all_asm_acc_metadata from gather_filter_asms.sh. "
                        "At least one of --metadata/--geo-tsv is required.")
    p.add_argument("--geo-tsv", default=None,
                   help="Optional TSV of genome_id<TAB>location (header/# comments OK). "
                        "Overrides --metadata for any leaf present in both; the only "
                        "location source in --genome-dir mode (no NCBI metadata).")
    p.add_argument("--out-dir", default=None,
                   help="Directory for output figures "
                        "(default: <trees-dir>/geo_annotated, or alongside --tree).")
    p.add_argument("--format", default="png", choices=["png", "svg", "pdf"],
                   help="Output image format.")
    p.add_argument("--label", default=None,
                   help="Base name for output files when --tree is used "
                        "(default: the tree file's stem). Ignored for --trees-dir, "
                        "where each tree uses its own stem.")
    p.add_argument("--meta-acc-col", type=int, default=1,
                   help="1-based column in metadata holding the accession / leaf name.")
    p.add_argument("--meta-country-col", type=int, default=8,
                   help="1-based column in metadata holding the country of origin.")
    p.add_argument("--dpi", type=int, default=300, help="Raster DPI for png output.")
    p.add_argument("--max-pairs", type=int, default=200000,
                   help="Cap on genome pairs plotted/exported. Above this, the full "
                        "all-pairs set is randomly (reproducibly) subsampled rather "
                        "than enumerated in full, so large trees stay tractable.")
    args = p.parse_args()
    if bool(args.tree) == bool(args.trees_dir):
        p.error("exactly one of --tree or --trees-dir is required")
    if not args.metadata and not args.geo_tsv:
        p.error("at least one of --metadata or --geo-tsv is required")
    return args


def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance in km. Arguments may be numpy arrays (broadcast)."""
    import numpy as np
    R = 6371.0088
    lat1r, lon1r, lat2r, lon2r = (np.radians(v) for v in (lat1, lon1, lat2, lon2))
    dlat = lat2r - lat1r
    dlon = lon2r - lon1r
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat1r) * np.cos(lat2r) * np.sin(dlon / 2.0) ** 2
    return 2 * R * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def build_country_distance_matrix(countries, name_to_latlon):
    """Return (country_index, dist_matrix, unresolved).

    country_index: geocodable country name -> row/col index into dist_matrix.
    dist_matrix[i, j]: great-circle km between country i and j's centroid
    (0 on the diagonal).
    unresolved: countries present but not geocodable (can't be plotted).
    """
    import numpy as np

    resolved = []
    unresolved = set()
    for c in sorted(countries):
        if c == atc.UNKNOWN:
            continue
        coord = atc.resolve_country_latlon(c, name_to_latlon)
        if coord is None:
            unresolved.add(c)
        else:
            resolved.append((c, coord))

    country_index = {c: i for i, (c, _) in enumerate(resolved)}
    if not resolved:
        return country_index, np.zeros((0, 0)), unresolved

    lats = np.array([coord[0] for _, coord in resolved])
    lons = np.array([coord[1] for _, coord in resolved])
    dist_matrix = haversine_km(lats[:, None], lons[:, None], lats[None, :], lons[None, :])
    return country_index, dist_matrix, unresolved


def sample_pair_distances(tree, leaf_country, country_index, dist_matrix,
                          max_pairs, row_chunk=2000, seed=12345):
    """Return (patristic_array, geo_array_km, total_pairs, sampled_pairs) for
    every genome pair with a geocodable country on both sides.

    Decomposes the all-pairs set the same way top_k_cross_country_pairs does
    (annotate_tree_by_country.py): for every internal node, the pairs whose
    MRCA is exactly that node are the outer product of leaves under each
    pair of its children. That gives every one of the C(n,2) pairs exactly
    once, in node-sized vectorized blocks, without an O(n^2) distance matrix.
    A first pass counts the total eligible pairs to pick a uniform keep
    probability p = min(1, max_pairs/total); a second pass Bernoulli-samples
    each block (row-chunked, so memory never holds more than one chunk at a
    time regardless of n) at that probability.
    """
    import numpy as np

    leaves = tree.get_leaves()
    if len(leaves) < 2:
        return np.array([]), np.array([]), 0, 0
    names = [leaf.name for leaf in leaves]
    name_to_idx = {name: i for i, name in enumerate(names)}
    countries = [leaf_country.get(n, atc.UNKNOWN) for n in names]
    country_idx_arr = np.array([country_index.get(c, -1) for c in countries], dtype=int)
    known_mask = country_idx_arr >= 0

    depth = atc._node_depths(tree)
    leaf_depth = np.array([depth[leaf] for leaf in leaves], dtype=float)

    def child_known_indices(node):
        out = []
        for child in node.children:
            idx = np.array([name_to_idx[l.name] for l in child.get_leaves()], dtype=int)
            idx = idx[known_mask[idx]] if idx.size else idx
            out.append(idx)
        return out

    nodes = [n for n in tree.traverse("postorder") if len(n.children) >= 2]
    child_idx_by_node = {n: child_known_indices(n) for n in nodes}

    total_pairs = 0
    for node in nodes:
        child_idx = child_idx_by_node[node]
        for ci, cj in itertools.combinations(range(len(child_idx)), 2):
            total_pairs += child_idx[ci].size * child_idx[cj].size

    if total_pairs == 0:
        return np.array([]), np.array([]), 0, 0

    keep_p = min(1.0, max_pairs / total_pairs)
    rng = np.random.default_rng(seed)

    patristic_chunks = []
    geo_chunks = []
    sampled = 0
    for node in nodes:
        child_idx = child_idx_by_node[node]
        node_depth = depth[node]
        for ci, cj in itertools.combinations(range(len(child_idx)), 2):
            idx_i, idx_j = child_idx[ci], child_idx[cj]
            if idx_i.size == 0 or idx_j.size == 0:
                continue
            for start in range(0, idx_i.size, row_chunk):
                sub_i = idx_i[start:start + row_chunk]
                d_block = (leaf_depth[sub_i][:, None] + leaf_depth[idx_j][None, :]
                           - 2.0 * node_depth)
                keep = rng.random(d_block.shape) < keep_p
                if not keep.any():
                    continue
                rows, cols = np.nonzero(keep)
                a_idx, b_idx = sub_i[rows], idx_j[cols]
                patristic_chunks.append(d_block[rows, cols])
                geo_chunks.append(dist_matrix[country_idx_arr[a_idx], country_idx_arr[b_idx]])
                sampled += a_idx.size

    patristic = np.concatenate(patristic_chunks) if patristic_chunks else np.array([])
    geo = np.concatenate(geo_chunks) if geo_chunks else np.array([])
    return patristic, geo, total_pairs, sampled


def render_scatter(out_path, patristic, geo, total_pairs, sampled, title,
                   img_format, dpi):
    """Combined figure: alpha-blended scatter (left) + hexbin density (right).
    Returns False (and renders nothing) if there's nothing to plot."""
    if patristic.size == 0:
        return False

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    n = patristic.size
    # Fewer points -> more opaque (down to a floor so single points are
    # still visible); more points -> more transparent, so a dense cloud
    # reads as a shaded region rather than a solid smear.
    alpha = float(np.clip(2000.0 / n, 0.03, 0.6))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    ax1.scatter(patristic, geo, s=10, alpha=alpha, color="#2b6cb0", edgecolors="none")
    ax1.set_title("Overlapping points (alpha-blended)")
    if n >= 2 and np.std(patristic) > 0 and np.std(geo) > 0:
        r = float(np.corrcoef(patristic, geo)[0, 1])
        stat_text = f"n = {n:,}\nPearson r = {r:.3f}"
    else:
        stat_text = f"n = {n:,}"
    ax1.annotate(stat_text, xy=(0.02, 0.97), xycoords="axes fraction", fontsize=9,
                 va="top", ha="left",
                 bbox=dict(boxstyle="round", fc="white", ec="#cccccc", alpha=0.85))

    # Gridsize scales with sqrt(n) so sparse trees get coarse, readable
    # hexagons and dense ones get fine-grained density resolution.
    gridsize = int(np.clip(round(math.sqrt(n) / 2), 15, 60))
    hb = ax2.hexbin(patristic, geo, gridsize=gridsize, cmap="viridis", mincnt=1,
                     bins="log")
    ax2.set_title("Point density (hexbin, log10-scaled counts)")
    cbar = fig.colorbar(hb, ax=ax2)
    cbar.set_label("genome pairs (log10 count)", fontsize=9)

    for ax in (ax1, ax2):
        ax.set_xlabel("Patristic distance")
        ax.set_ylabel("Geographic distance (km)")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)

    fig.suptitle(title, fontsize=12, fontweight="bold")
    note = f"{sampled:,} of {total_pairs:,} genome pairs with a known country plotted"
    if sampled < total_pairs:
        note += " (randomly subsampled)"
    fig.text(0.5, 0.01, note, ha="center", fontsize=8, color="#666666")

    save_kwargs = {"bbox_inches": "tight"}
    if img_format == "png":
        save_kwargs["dpi"] = dpi
    fig.savefig(out_path, **save_kwargs)
    plt.close(fig)
    return True


def main():
    args = parse_args()

    if args.tree:
        tree_path = os.path.abspath(args.tree)
        if not os.path.isfile(tree_path):
            eprint(f"ERROR: --tree file not found: {tree_path}")
            sys.exit(1)
        tree_paths = [tree_path]
        out_dir = args.out_dir or os.path.join(os.path.dirname(tree_path), "geo_annotated")
        labels = {tree_path: args.label or os.path.splitext(os.path.basename(tree_path))[0]}
    else:
        trees_dir = os.path.abspath(args.trees_dir)
        if not os.path.isdir(trees_dir):
            eprint(f"ERROR: --trees-dir is not a directory: {trees_dir}")
            sys.exit(1)
        tree_paths = atc._collect_tree_paths(trees_dir)
        if not tree_paths:
            eprint(f"ERROR: no *.nwk/*.tree/*.treefile files found in {trees_dir}")
            sys.exit(1)
        out_dir = args.out_dir or os.path.join(trees_dir, "geo_annotated")
        labels = {tp: os.path.splitext(os.path.basename(tp))[0] for tp in tree_paths}

    if args.metadata and not os.path.isfile(args.metadata):
        eprint(f"ERROR: --metadata file not found: {args.metadata}")
        sys.exit(1)
    if args.geo_tsv and not os.path.isfile(args.geo_tsv):
        eprint(f"ERROR: --geo-tsv file not found: {args.geo_tsv}")
        sys.exit(1)

    os.makedirs(out_dir, exist_ok=True)

    try:
        import ete3  # noqa: F401
    except Exception as exc:
        eprint(f"ERROR: could not import ete3 ({exc}).")
        eprint("       Activate the OrthoPhyl conda env (ships ete3=3.1.3) and retry.")
        sys.exit(1)

    try:
        _, name_to_latlon = atc.load_country_coords()
    except Exception as exc:
        eprint(f"ERROR: could not load bundled country coordinate data ({exc})")
        sys.exit(1)

    acc_country, _ = ({}, {})
    if args.metadata:
        acc_country, _ = atc.parse_metadata(
            args.metadata, args.meta_acc_col, args.meta_country_col, 3, False)
    geo_tsv_country = atc.parse_geo_tsv(args.geo_tsv) if args.geo_tsv else {}

    rendered = 0
    all_unresolved = set()
    for tp in tree_paths:
        label = labels[tp]
        tree = atc.load_tree(tp)
        if tree is None:
            continue
        leaf_names = [leaf.name for leaf in tree.get_leaves()]
        leaf_country, missing = atc.build_leaf_country_map(leaf_names, acc_country, geo_tsv_country)

        country_index, dist_matrix, unresolved = build_country_distance_matrix(
            set(leaf_country.values()), name_to_latlon)
        all_unresolved.update(unresolved)
        if not country_index:
            eprint(f"[{label}] WARNING: no leaf's country could be geocoded; skipping")
            continue

        patristic, geo, total_pairs, sampled = sample_pair_distances(
            tree, leaf_country, country_index, dist_matrix, args.max_pairs)
        if patristic.size == 0:
            eprint(f"[{label}] WARNING: no genome pairs with a known, geocodable "
                   f"country on both sides; skipping")
            continue

        out_path = os.path.join(out_dir, f"{label}_geo_patristic_scatter.{args.format}")
        if not render_scatter(out_path, patristic, geo, total_pairs, sampled, label,
                              args.format, args.dpi):
            continue
        rendered += 1
        print(f"[rendered] {label} -> {out_path}")

        tsv_path = os.path.join(out_dir, f"{label}_geo_patristic_pairs.tsv")
        with open(tsv_path, "w") as fh:
            fh.write("patristic_distance\tgeo_distance_km\n")
            for pd, gd in zip(patristic, geo):
                fh.write(f"{pd:.6g}\t{gd:.6g}\n")
        print(f"[wrote]    {label} -> {tsv_path}")

        if missing:
            eprint(f"[{label}] {len(missing)} tip(s) had no metadata/geo-tsv match "
                   f"(excluded as {atc.UNKNOWN} country)")

    print("\n===== summary =====")
    print(f"trees rendered: {rendered}/{len(tree_paths)}")
    print(f"output dir:     {out_dir}")
    if all_unresolved:
        print(f"\nWARNING: {len(all_unresolved)} country name(s) could not be geocoded "
              "(their genomes were excluded from every pair):")
        for c in sorted(all_unresolved):
            print(f"  {c}")
        print("  -> add a row to python_scripts/data/country_aliases.tsv.")


if __name__ == "__main__":
    main()
