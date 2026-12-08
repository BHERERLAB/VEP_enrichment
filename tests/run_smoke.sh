#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
[[ $# == 1 ]] || { echo 'Usage: tests/run_smoke.sh /absolute/path/new-directory' >&2; exit 1; }
TEST_DIR=$1
[[ "$TEST_DIR" == /* ]] || { echo 'Use an absolute directory' >&2; exit 1; }
python3 -m unittest discover -s "$ROOT/tests" -p 'test_*.py' -v
python3 "$ROOT/tests/make_smoke.py" "$TEST_DIR"
nextflow run "$ROOT/main.nf" -params-file "$TEST_DIR/params.json" \
  -work-dir "$TEST_DIR/work" -c "$ROOT/tests/local.config"
python3 "$ROOT/tests/check_smoke.py" "$TEST_DIR"
