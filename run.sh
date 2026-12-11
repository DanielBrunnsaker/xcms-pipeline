#!/usr/bin/env bash
# Runs a pipeline script in Docker on one data folder:
#   ./run.sh <data-folder> <script> [args...]
# e.g.
#   ./run.sh /path/to/RP_POS generate_sample_sheet.R
#   ./run.sh /path/to/RP_POS run_peak_picking.R alignment=obiwarp
#
# The folder is mounted as /data and passed as the script's first argument.
# metadata/ and output/ end up owned by you, not root. Uses `sudo docker` if you're not
# allowed to use docker directly. XCMS_PIPELINE_CORES is passed through:
#   XCMS_PIPELINE_CORES=16 ./run.sh ...
set -e

if [ $# -lt 2 ]; then
  echo "Usage: $0 <data-folder> <script> [args...]" >&2
  exit 1
fi
data=$(cd "$1" && pwd) # absolute; docker treats a relative -v path as a volume name
script=${2#scripts/}
shift 2

docker=(docker)
docker info >/dev/null 2>&1 || docker=(sudo docker)

cores=()
if [ -n "$XCMS_PIPELINE_CORES" ]; then
  cores=(-e "XCMS_PIPELINE_CORES=$XCMS_PIPELINE_CORES") # set here: sudo drops the environment
fi

# Runs as root: the image's R packages are links into root's renv cache,
# which other users can't read. Afterwards the files it wrote are handed back
# to you. --init so Ctrl-C still stops the run.
exec "${docker[@]}" run --rm --init ${cores[@]+"${cores[@]}"} -e "OWNER=$(id -u):$(id -g)" \
  -v "$data:/data" xcms-pipeline sh -c '
    Rscript "$@"
    status=$?
    for d in /data/metadata /data/output; do [ -d "$d" ] && chown -R "$OWNER" "$d"; done
    exit $status' sh "scripts/$script" /data "$@"
