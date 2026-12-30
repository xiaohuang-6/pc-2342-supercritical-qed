#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "=== [1/8] Refusal checks (-O and PYTHONOPTIMIZE=1 must exit 2) ==="
set +e
python3 -O -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_ENV=$?
set -e
echo "RC_O=$RC_O RC_ENV=$RC_ENV"
test "$RC_O" -eq 2
test "$RC_ENV" -eq 2

echo "=== [2/8] Theorem 1 (Dirac threshold law & Gaussian prefactors) ==="
python3 -B scripts/prove_theorem_1.py

echo "=== [3/8] Theorem 2 (One-photon RSPC, Sommerfeld factor, YFS sum) ==="
python3 -B scripts/prove_theorem_2.py

echo "=== [4/8] Theorem 3 (Fock exchange, Fano-Anderson/Cauchy/Lang-Firsov, CS Uehling & pole) ==="
python3 -B scripts/prove_theorem_3.py

echo "=== [5/8] Theorem 4 (Consistent non-uniformity atlas & WKB bounds) ==="
python3 -B scripts/prove_theorem_4.py

echo "=== [6/8] Dynamic primary-source audit ==="
python3 -B scripts/audit_literature.py

echo "=== [7/8] Zero-warning ISO C++17 crosscheck ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
python3 -B scripts/compare_cpp.py

echo "=== [8/8] Manifest, tamper suite (35 tests), and hygiene ==="
python3 -B scripts/make_manifest.py --verify
python3 -B scripts/test_tamper.py
python3 -B scripts/check_hygiene.py
echo "VERIFY_SH=PASS"
