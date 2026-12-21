"""QR-1: static audit of the Lean formalization shipped with the 30 Sep preprint.

Input: a sparse clone of github.com/openai/math at lean/ (see src/mathrepo).
  git clone --filter=blob:none --sparse --depth 1 https://github.com/openai/math.git mathrepo
  cd mathrepo && git sparse-checkout set lean

The script
  (1) computes the transitive OAI-import closure of the solution module
      OAI.NumberTheory.DirichletL.Nonvanishing,
  (2) scans every file in the closure for sorry / admit / axiom / unsafe /
      native_decide / implemented_by / extern tokens,
  (3) prints the comparator statement and the two top-level theorems.

Run: python3 check_lean_closure.py <path-to-lean-dir>
"""
import os
import re
import sys

root = sys.argv[1] if len(sys.argv) > 1 else 'src/mathrepo/lean'
start = sys.argv[2] if len(sys.argv) > 2 else 'OAI.NumberTheory.DirichletL.Nonvanishing'


def modfile(mod):
    p = os.path.join(root, mod.replace('.', '/') + '.lean')
    return p if os.path.exists(p) else None


seen, ext, missing, stack = set(), set(), [], [start]
while stack:
    m = stack.pop()
    if m in seen:
        continue
    seen.add(m)
    f = modfile(m)
    if not f:
        missing.append(m)
        continue
    for line in open(f, encoding='utf-8', errors='ignore'):
        s = line.strip()
        if s.startswith('import '):
            dep = s.split()[1]
            (stack.append(dep) if dep.startswith('OAI') else ext.add(dep))

print("OAI modules in the import closure of", start, ":", len(seen))
print("missing modules:", missing[:10])

pat = re.compile(r'\b(sorry|admit|axiom|native_decide|implemented_by|unsafe|extern)\b')
hits = []
lines = 0
for m in sorted(seen):
    f = modfile(m)
    txt = open(f, encoding='utf-8', errors='ignore').read()
    lines += txt.count('\n') + 1
    for i, line in enumerate(txt.splitlines(), 1):
        s = line.strip()
        if s.startswith('--') or s.startswith('/-'):
            continue
        if pat.search(line):
            hits.append((m, i, s[:140]))
print("source lines in closure:", lines)
print("token hits (sorry/admit/axiom/unsafe/native_decide/implemented_by/extern):", len(hits))
for h in hits[:20]:
    print("   ", h)
ext_other = sorted(e for e in ext if not e.startswith(('Mathlib', 'Lean')))
print("non-Mathlib external imports:", ext_other)

for rel in ['OAI/NumberTheory/DirichletL/Nonvanishing.lean',
            'ComparatorChallenges/QuasiRiemannHypothesis.lean',
            'OAI/NumberTheory/DirichletL/Detector/FinalAssemblyUnconditional.lean']:
    p = os.path.join(root, rel)
    if os.path.exists(p):
        print("\n---", rel, "---")
        txt = open(p, encoding='utf-8', errors='ignore').read()
        for line in txt.splitlines():
            if ('theorem' in line or 'riemannZeta' in line or 'LFunction' in line
                    or 'comparator' in line.lower()):
                print("   ", line.rstrip())
