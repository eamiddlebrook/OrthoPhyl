#!/bin/bash
# USAGE:
#   utils/download_qc_databases.sh OUTPUT_DIR [--checkm1-only|--checkm2-only] [--force]
#
# Downloads the reference databases that the "skinny" Singularity/Apptainer
#   build (Singularity.OP.v3.3.skinny.recipe) deliberately does NOT bake in --
#   CheckM2's DIAMOND database (~2.9 GB) and CheckM 1.4.0's reference-data
#   tarball (~1.8 GB uncompressed) -- into a single directory laid out to
#   match the skinny image's expected bind-mount point:
#
#     OUTPUT_DIR/
#       CheckM2_database/uniref100.KO.1.dmnd
#       checkm_data_2015_01_16/...
#
#   On a bare host (not the skinny container), run this once with the
#   gather_genomes conda env active, then export CHECKM2DB/CHECKM_DATA_PATH
#   as printed at the end. Inside the skinny container, run it against a
#   bind-mounted writable OUTPUT_DIR, then on every later run bind that same
#   directory at /opt/qc_databases -- no exports needed, the skinny image's
#   %environment already points CHECKM2DB/CHECKM_DATA_PATH there. See
#   readmes/README_APPTAINER.md's "Skinny Build" section for full examples.
#
# This script only downloads/extracts; it does not install checkm2 or
#   checkm-genome -- those must already be on PATH (host conda env, or any
#   OrthoPhyl container, skinny or full).

set -euo pipefail

checkm1_only=""
checkm2_only=""
force=""
output_dir=""

for arg in "$@"; do
	case "$arg" in
		--checkm1-only) checkm1_only=1 ;;
		--checkm2-only) checkm2_only=1 ;;
		--force)        force=1 ;;
		-h|--help)
			sed -n '2,25p' "${BASH_SOURCE[0]}" | sed 's/^# \?//'
			exit 0
			;;
		-*)
			echo "ERROR: unknown flag '$arg'" >&2
			exit 1
			;;
		*)
			if [ -n "$output_dir" ]; then
				echo "ERROR: unexpected extra argument '$arg'" >&2
				exit 1
			fi
			output_dir="$arg"
			;;
	esac
done

if [ -z "$output_dir" ]; then
	echo "USAGE: $0 OUTPUT_DIR [--checkm1-only|--checkm2-only] [--force]" >&2
	exit 1
fi
if [ -n "$checkm1_only" ] && [ -n "$checkm2_only" ]; then
	echo "ERROR: --checkm1-only and --checkm2-only are mutually exclusive" >&2
	exit 1
fi

mkdir -p "$output_dir"
output_dir="$(cd "$output_dir" && pwd)"

checkm2_db_file="$output_dir/CheckM2_database/uniref100.KO.1.dmnd"
checkm1_data_dir="$output_dir/checkm_data_2015_01_16"
checkm1_marker="$checkm1_data_dir/selected_marker_sets.tsv"

do_checkm2 () {
	if [ -s "$checkm2_db_file" ] && [ -z "$force" ]; then
		echo "CheckM2 DB already present at $checkm2_db_file (skipping; pass --force to re-download)"
		return
	fi
	if ! command -v checkm2 >/dev/null 2>&1; then
		echo "ERROR: 'checkm2' is not on PATH -- activate the gather_genomes conda env" >&2
		echo "  (or run this script inside an OrthoPhyl container, which carries the" >&2
		echo "  checkm2 binary even in the skinny build) before downloading its DB." >&2
		exit 1
	fi
	echo "Downloading CheckM2 DIAMOND database (~2.9 GB) to $output_dir ..."
	# --no_write_json_db: checkm2 would otherwise try to record this path in
	#   its OWN install directory's json pointer file, which is read-only
	#   inside a container image. CHECKM2DB (set by the skinny recipe's
	#   %environment, or exported manually on a bare host) is the actual
	#   source of truth at runtime, so skipping that write is harmless.
	checkm2 database --download --path "$output_dir" --no_write_json_db
	if [ ! -s "$checkm2_db_file" ]; then
		echo "FATAL: checkm2 database --download finished but $checkm2_db_file is missing/empty" >&2
		exit 1
	fi
	echo "CheckM2 DB ready at $checkm2_db_file"
}

do_checkm1 () {
	if [ -s "$checkm1_marker" ] && [ -z "$force" ]; then
		echo "CheckM1 reference data already present at $checkm1_data_dir (skipping; pass --force to re-download)"
		return
	fi
	for tool in wget tar md5sum; do
		if ! command -v "$tool" >/dev/null 2>&1; then
			echo "ERROR: '$tool' is not on PATH -- needed to fetch/verify/extract the CheckM1 tarball." >&2
			exit 1
		fi
	done
	# Zenodo record 7401545 -- https://zenodo.org/records/7401545 -- is
	#   checkm-genome's own published reference-data release. md5 below is
	#   the checksum Zenodo publishes for this file; verified against it so
	#   a truncated/corrupt download fails loudly here, not mid-pipeline.
	local tarball_url="https://zenodo.org/records/7401545/files/checkm_data_2015_01_16.tar.gz?download=1"
	local tarball_md5="631012fa598c43fdeb88c619ad282c4d"
	local tmp_tarball
	tmp_tarball="$(mktemp "${TMPDIR:-/tmp}/checkm_data_2015_01_16.XXXXXX.tar.gz")"
	trap 'rm -f "$tmp_tarball"' RETURN
	echo "Downloading CheckM1 reference data (~290 MB compressed, ~1.8 GB extracted) ..."
	wget -q "$tarball_url" -O "$tmp_tarball"
	local actual_md5
	actual_md5="$(md5sum "$tmp_tarball" | cut -d' ' -f1)"
	if [ "$actual_md5" != "$tarball_md5" ]; then
		echo "FATAL: downloaded CheckM1 tarball md5 $actual_md5 != expected $tarball_md5" >&2
		echo "  -- download was truncated/corrupted, or Zenodo has republished this file." >&2
		exit 1
	fi
	rm -rf "$checkm1_data_dir"
	mkdir -p "$checkm1_data_dir"
	# The tarball's top level IS the data dir (no wrapping folder) -- matches
	#   checkm-genome's own extraction instructions and the full recipe's
	#   build-time extraction of the same file.
	tar -xzf "$tmp_tarball" -C "$checkm1_data_dir"
	if [ ! -s "$checkm1_marker" ]; then
		echo "FATAL: extracted $tmp_tarball but $checkm1_marker is still missing -- check the tarball layout." >&2
		exit 1
	fi
	echo "CheckM1 reference data ready at $checkm1_data_dir"
}

if [ -z "$checkm1_only" ]; then
	do_checkm2
fi
if [ -z "$checkm2_only" ]; then
	do_checkm1
fi

cat <<EOF

Done. $output_dir now contains:
$( [ -z "$checkm1_only" ] && echo "  CheckM2_database/uniref100.KO.1.dmnd" )
$( [ -z "$checkm2_only" ] && echo "  checkm_data_2015_01_16/" )

-- Skinny Apptainer/Singularity container --
Bind-mount this directory at the skinny image's expected location on every
run (no exports needed -- the skinny recipe's %environment already points
CHECKM2DB/CHECKM_DATA_PATH there):

    apptainer exec --bind $output_dir:/opt/qc_databases OrthoPhyl.v3.3.skinny.sif \\
        bash /opt/gits/OrthoPhyl/OrthoPhyl.sh ...

-- Bare host (no container) --
Export these once per shell (or add to control_file.user):

    export CHECKM2DB="$checkm2_db_file"
    export CHECKM_DATA_PATH="$checkm1_data_dir"
EOF
