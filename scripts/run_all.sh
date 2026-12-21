#!/usr/bin/env bash
# Run fast verification scripts reproducing the main paper tables & theorems (~2 min total).
# Heavy/long-running scripts (e.g. B1 --big, F6 full audit) are noted below for manual runs.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"

echo "=== [1/7] §2.1 Architectural floors & shell span (A4) ==="
(cd "$HERE/A4_rigidity" && python3 costs.py | head -n 35 && python3 rigidity_test.py)

echo "=== [2/7] §2.2 Lemma A.1 support (B1 — small/medium B; pass --big for B=52901) ==="
(cd "$HERE/B1_lemma_a1" && python3 probe.py | tail -n 30)

echo "=== [3/7] §2.3 Higher complete sums on E^{2k} (F5) ==="
(cd "$HERE/F5_higher_sums" && python3 f5_experiments.py | tail -n 30)

echo "=== [4/7] §3 Concrete 256-bit D_* and lower bounds (B2, F7) ==="
(cd "$HERE/B2_F7_dstar" && python3 bound_table.py | tail -n 25 && python3 verify.py | tail -n 30)

echo "=== [5/7] §4 BoxGauss obstructions & #ETH compression checks (F2, F3) ==="
(cd "$HERE/F2_F3_boxgauss" && python3 probe.py && python3 probe2.py && python3 check.py)

echo "=== [6/7] §5.2 Kiltz §16-§21 numerical verification (--quick mode, ~80s) ==="
(cd "$HERE/F6_kiltz_audit" && python3 audit.py --quick)

echo "=== [7/7] §6 Supplement threshold formulas & standard curves (H3, H5) ==="
(cd "$HERE/H2_H3_H4_H5_supplement" && python3 check_formulas.py && python3 check_standard_curves.py)

echo "ALL FAST CHECKS COMPLETED."
