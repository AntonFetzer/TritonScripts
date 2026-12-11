#!/bin/bash
# The GNSS SEE analysis of June 2023, all five steps for soft (0) and hard (1) resets:
#   bash run.sh
# Single-threaded, a few minutes on the login node. See README.md.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module load scicomp-python-env >/dev/null 2>&1
cd "$(dirname "$0")"
A=$(python3 -c "from Paths import AnalysisDir; print(AnalysisDir)")

python3 LETperEnery.py
python3 StoppingPowerAndRanges.py
python3 WeibulFitting.py 0
python3 WeibulFitting.py 1

# SEE-RateEstimate.py appends to SEERates.csv, so a second run would double every line.
if [ -e "${A}SEERates.csv" ]; then
  echo "${A}SEERates.csv exists. Move or remove it, then run again."
  exit 1
fi
python3 SEE-RateEstimate.py 0
python3 SEE-RateEstimate.py 1
python3 SEERatePlots.py 0
python3 SEERatePlots.py 1
