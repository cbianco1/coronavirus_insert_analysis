#!/bin/bash
# Run the microhomology and U-at-the-cut analyses for one dataset: run_dataset.sh OC43|SC2   (python3 only; no extra packages)
set -euo pipefail
DS=$1; H=$(cd "$(dirname "$0")" && pwd); cd "$H"
python3 -I prepare_sets.py $DS
python3 -I build_candidates.py $DS
python3 -I microhomology.py $DS
python3 -I anyU.py $DS
