"""Common runtime guard and physical constants for PC-2342."""
import os
import sys

def enforce_runtime_guard() -> None:
    if not __debug__:
        sys.stderr.write("REFUSED: python -O / __debug__=False is forbidden (exit 2)\n")
        raise SystemExit(2)
    if os.environ.get("PYTHONOPTIMIZE", ""):
        sys.stderr.write("REFUSED: PYTHONOPTIMIZE is set (exit 2)\n")
        raise SystemExit(2)
    # Fail loudly if someone tries to bypass assertions silently
    assert True

enforce_runtime_guard()

# Exact CODATA 2018 constants (matching arXiv:2409.08121v2 / standard bound-state QED)
# Plus CODATA 2022 alpha for sensitivity cross-check
ALPHA_2018_INV = 137.035999084
ALPHA_2022_INV = 137.035999177
ALPHA = 1.0 / ALPHA_2018_INV
ALPHA_2022 = 1.0 / ALPHA_2022_INV
HBAR_C_MEV_FM = 197.3269804
M_E_MEV = 0.51099895000
M_E_KEV = M_E_MEV * 1000.0
LAMBDABAR_C_FM = HBAR_C_MEV_FM / M_E_MEV  # 386.15926796 fm
