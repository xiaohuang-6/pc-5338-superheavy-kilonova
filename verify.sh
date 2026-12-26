#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "=== PC-005338 VERIFICATION START ==="
python3 submission/audit_she_nuclear_tables.py
python3 submission/derive_analytic_identifiability.py
python3 submission/relativistic_she_opacity_analysis.py
python3 submission/kilonova_rt_fisher_bayesian.py
python3 submission/tamper_suite.py

python3 - <<'PY'
import hashlib, json
from pathlib import Path
root = Path(".")
m = json.loads((root / "manifest.json").read_text())
missing, mismatch = [], []
for rel, meta in sorted(m["files"].items()):
    p = root / rel
    if not p.is_file():
        missing.append(rel)
    else:
        b = p.read_bytes()
        h = hashlib.sha256(b).hexdigest()
        if h != meta["sha256"] or len(b) != meta["bytes"]:
            mismatch.append(rel)
print(f"MANIFEST_FILES={m['file_count']} MISSING={len(missing)} MISMATCH={len(mismatch)}")
if missing or mismatch:
    raise SystemExit(f"Manifest check failed: missing={missing} mismatch={mismatch}")
PY

PYC_COUNT=$(find . -name "*.pyc" -o -name "__pycache__" | wc -l)
echo "PYC_COUNT=${PYC_COUNT}"
echo "=== PC-005338 VERIFICATION PASS ==="
