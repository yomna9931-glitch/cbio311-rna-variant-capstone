#!/usr/bin/env bash
set -euo pipefail

python3 -m src.analyze_rna
python3 -m pytest -q
