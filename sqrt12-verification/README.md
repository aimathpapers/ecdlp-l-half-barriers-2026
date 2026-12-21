# Independent Kernel Verification of Zhang's `Sqrt12` Lean 4 Tree

Zhang's December 16, 2026 repository ships an unannounced 85-module, 134,645-line Lean 4
formalization (`math/lean/ec-dlog-sqrt12/Sqrt12/`) claiming the explicit $\sqrt{12}$
theorem (`ECSolve.Specification.SearchAt (Real.sqrt 12)`, `OrderAndSearchAt (Real.sqrt 12)`,
and `AllFieldsAt (Real.sqrt 12)`), but its shipped `build_sqrt12.sh` fails because **12
`ECIdentity.*` modules** are absent from the v1 `ec-dlog-lean` tree:

- 10 modules located only in `math/lean/ec-dlog/formal/ECIdentity/`:
  `Balanced`, `Cone`, `Doubling`, `Gram`, `LatticeBudget`, `Poisson`, `Residue`, `Sector`, `Shell`, `Window`
- 2 modules located only in `math/lean/ec-dlog/research/` (imported under the `ECIdentity.*` namespace):
  `HalfGrid.lean`, `ShortWindow.lean`

## Contents of this directory

- `reproduce_sqrt12.sh` — automated script that copies the 12 modules into a clean build
  directory, verifies their SHA-256 digests against `09-copied-sha256.txt`, installs
  `lakefile.toml`, pulls the official Mathlib cache (`5450b53e5ddc75d46418fabb605edbf36bd0beb6`),
  builds all 85 `Sqrt12.*` modules with `-DwarningAsError=true`, and replays
  `leanchecker --verbose --fresh Sqrt12.Theorem12`.
- `09-copied-sha256.txt` — exact SHA-256 hashes of the 12 copied files.
- `lakefile.toml` — clean Lake configuration closing the 547-module import graph.
- `logs/12-clean-build.log` — uninterrupted clean build (`85/85`, `0` warnings, exit `0`, 32m45s).
- `logs/13-leanchecker-clean.log` — fresh kernel replay (`leanchecker --verbose --fresh Sqrt12.Theorem12`, exit `0`, 10m42s).
- `logs/10-audit-standalone.log` — `#check` types and `#print axioms` (`[propext, Classical.choice, Quot.sound]`).

## Scope Caveats

1. `C_pair` ($D_* = 2^{C_{\mathrm{pair}}\sqrt{n}}$) and 176 internal machine components are
   noncomputable `Classical.choose` terms.
2. The `rate` limit clause uses a padded clock from below (`max (time q) ⌈exp(√12 lScale q)⌉`).
3. Specification fidelity (`CurveInput` / `SearchAt` matching ECDLP) remains human-reviewed only.
4. This covers Zhang's `Sqrt12` theorem only — **not** Kiltz's `2612.03048` ($c=2$) preprint
   and **not** Zhang's smooth-order research supplement.
