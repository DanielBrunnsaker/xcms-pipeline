#!/usr/bin/env bash
# Runs a pipeline script in Docker on one data folder:
#   ./run.sh <data-folder> <script> [args...]
# e.g.
#   ./run.sh /path/to/RP_POS generate_sample_sheet.R
#   ./run.sh /path/to/RP_POS run_peak_picking.R batch 8
#
# The folder is mounted as /data and passed as the script's first argument.
# Files are written as you, not root. Uses `sudo docker` if you're not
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

exec "${docker[@]}" run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp ${cores[@]+"${cores[@]}"} \
  -v "$data:/data" xcms-pipeline Rscript "scripts/$script" /data "$@"
