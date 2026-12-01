#!/bin/bash
# Runs the whole analysis for both datasets and builds the supplementary table. Needs python3 and (for the Excel file) openpyxl.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
bash "$H/run_dataset.sh" OC43
bash "$H/run_dataset.sh" SC2
python3 -I "$H/make_supp_table.py"
