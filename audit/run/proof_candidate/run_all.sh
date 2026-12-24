#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python verify_exact_data.py
for key in -3_0 -2_0 -1_0 0_0 1_0 2_0 3_0 12_0 -2_4 -1_2 1_2 2_4; do
  python reduce_field.py "$key"
done
python verify_summary.py
