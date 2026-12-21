#!/usr/bin/env bash
# Optional helper for checking against an existing local Mathlib cache.
# For standalone verification, run `lake exe cache get && lake build ECDLPBarriers`.
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
C1="${C1_DIR:-$HERE/../../../explorations/C1-lean-build}"
export ELAN_HOME="$C1/elan"
export PATH="$ELAN_HOME/bin:$PATH"
PK="$C1/work/lean/ec-dlog-lean/certified/.lake/packages"
LEAN_PATH="$HERE/build"
for d in "$PK"/*/.lake/build/lib/lean; do
  LEAN_PATH="$LEAN_PATH:$d"
done
export LEAN_PATH
mkdir -p "$HERE/build"
cd "$HERE"
{
  echo "=== Toolchain ==="
  lean +leanprover/lean4:v4.30.0-rc2 --version
  echo "=== Compile (-DwarningAsError=true) ==="
} > verification.log
lean +leanprover/lean4:v4.30.0-rc2 -DwarningAsError=true -o "$HERE/build/ECDLPBarriers.olean" "$HERE/ECDLPBarriers.lean" >> verification.log 2>&1
BUILD_EC=$?
echo "BUILD_EXIT=$BUILD_EC" >> verification.log
if [ "$BUILD_EC" -eq 0 ]; then
  echo "=== Kernel Replay (leanchecker --verbose --fresh ECDLPBarriers) ===" >> verification.log
  "$C1/elan/toolchains/leanprover--lean4---v4.30.0-rc2/bin/leanchecker" --verbose --fresh ECDLPBarriers >> verification.log 2>&1
  CHK_EC=$?
  echo "LEANCHECKER_EXIT=$CHK_EC" >> verification.log
fi
cat verification.log
