#!/usr/bin/env bash
# Reproduce the clean Lean 4 build and fresh kernel replay of Zhang's unannounced
# 85-module Sqrt12 tree (Theorem 1.2: SearchAt (Real.sqrt 12)).
#
# Usage:
#   ./reproduce_sqrt12.sh /path/to/zhang-math-repo /path/to/work-dir
#
# Requirements: elan (https://github.com/leanprover/elan), curl/git, ~12 GB disk.
set -euo pipefail

if [ "$#" -lt 2 ]; then
  echo "Usage: $0 <path-to-zhang-math-repo> <work-dir>"
  exit 1
fi

MATH_REPO="$(cd "$1" && pwd)"
WORK_DIR="$2"
HERE="$(cd "$(dirname "$0")" && pwd)"

mkdir -p "$WORK_DIR"
WORK_DIR="$(cd "$WORK_DIR" && pwd)"

echo "[1/6] Copying Lean trees into $WORK_DIR/lean ..."
mkdir -p "$WORK_DIR/lean"
cp -R "$MATH_REPO/lean/ec-dlog-lean" "$WORK_DIR/lean/ec-dlog-lean"
cp -R "$MATH_REPO/lean/ec-dlog-sqrt12" "$WORK_DIR/lean/ec-dlog-sqrt12"

echo "[2/6] Copying the 12 missing ECIdentity modules and verifying SHA-256 ..."
DEST="$WORK_DIR/lean/ec-dlog-lean/formal/ECIdentity"
for f in Balanced Cone Doubling Gram LatticeBudget Poisson Residue Sector Shell Window; do
  cp "$MATH_REPO/lean/ec-dlog/formal/ECIdentity/${f}.lean" "$DEST/${f}.lean"
done
for f in HalfGrid ShortWindow; do
  cp "$MATH_REPO/lean/ec-dlog/research/${f}.lean" "$DEST/${f}.lean"
done

(cd "$DEST" && shasum -a 256 -c "$HERE/09-copied-sha256.txt")

echo "[3/6] Removing duplicate local ECIdentity/Rate.lean and installing lakefile.toml ..."
rm -f "$WORK_DIR/lean/ec-dlog-sqrt12/ECIdentity/Rate.lean"
cp "$HERE/lakefile.toml" "$WORK_DIR/lean/ec-dlog-sqrt12/lakefile.toml"

echo "[4/6] Installing toolchain leanprover/lean4:v4.30.0-rc2 and fetching Mathlib cache ..."
elan toolchain install leanprover/lean4:v4.30.0-rc2
(cd "$WORK_DIR/lean/ec-dlog-lean/certified" && lake update && lake exe cache get)

echo "[5/6] Building Sqrt12 (85 modules, -DwarningAsError=true) ..."
(cd "$WORK_DIR/lean/ec-dlog-sqrt12" && lake build Sqrt12)

echo "[6/6] Running fresh kernel replay and axiom audit ..."
(cd "$WORK_DIR/lean/ec-dlog-sqrt12" && \
  lake env leanchecker --verbose --fresh Sqrt12.Theorem12 && \
  lake env lean Sqrt12/Audit.lean)

echo "SUCCESS: Sqrt12.Theorem12 built and accepted by leanchecker --fresh."
