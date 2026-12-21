#!/usr/bin/env bash
# Run fast verification scripts reproducing the main paper tables & theorems (~3 min total).
# Heavy/long-running scripts (e.g. B1 --big, F6 full audit, CP2 lift kernels, QR1 closure scan)
# are noted below for manual runs.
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

echo "=== [8] §8 Post-publication audit: wave 8-9 + JW-1 (fast subset, ~45s) ==="
echo "--- KSS-spine: triple-sum |B| and the 1-D replacement (kss_numbers.py, structure.py)"
(cd "$HERE/W9_KSS_spine" && python3 kss_numbers.py | tail -n 14 && python3 structure.py | tail -n 6)
echo "--- BG-S1: Kiltz phase model and |det B| baselines (verify_model.py, baselines.py)"
(cd "$HERE/W8_BGS1_q_structure" && python3 verify_model.py && python3 baselines.py | tail -n 8)
echo "--- JW-1: joint-windows.md theorem checks (checks.py, check_absorb.py)"
(cd "$HERE/JW1_joint_windows" && python3 checks.py | tail -n 4 && python3 check_absorb.py | tail -n 3)
echo "--- BG-E: CCZ gadget (ccz_gadget.py)"
(cd "$HERE/W8_BGE_lower_bound" && python3 ccz_gadget.py | tail -n 8)
echo "--- BG-L: trace identity (trace_check.py)"
(cd "$HERE/W9_BGL_trace_lower" && python3 trace_check.py | tail -n 3)
echo "--- BG-FUSE: cubic fused phase (obstruction.py)"
(cd "$HERE/W9_BGF_fusion" && python3 obstruction.py | tail -n 4)
echo "--- BG-TN: tensor-network exponents (eff.py, cutcount.py)"
(cd "$HERE/W9_BGTN_tensor" && python3 eff.py | tail -n 2 && python3 cutcount.py | tail -n 2)
echo "--- NT-2: binary curves (costs.py)"
(cd "$HERE/W9_NT2_binary" && python3 costs.py | tail -n 4)
echo "--- NT-3: class groups (checks.py)"
(cd "$HERE/W9_NT3_classgroups" && python3 checks.py | tail -n 2)
echo "--- IX-1: Semaev m=3 algebra (exp1_algebra.py)"
(cd "$HERE/W8_IX1_s3_boxsum" && python3 exp1_algebra.py | tail -n 2)
echo "--- KS-2: skeleton numbers (ks2_numbers.py)"
(cd "$HERE/W8_KS2_skeleton" && python3 ks2_numbers.py | tail -n 4)

echo "Longer wave 8-9 checks (run individually): W8_BGS2_zero_testing/*.py (grid scans),"
echo "W9_CP2_lift/cp2_bounded_fix.py (lift kernels), W8_KS1a_kiltz_frames/check_frames.py,"
echo "W8_KS1b_kiltz_ag/algebra.py, W9_QR1_quasirh/check_lean_closure.py (needs the openai/math tree)."

echo "ALL FAST CHECKS COMPLETED."
