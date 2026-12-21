import os, re, sys

root = sys.argv[1] if len(sys.argv) > 1 else '.'
start = sys.argv[2] if len(sys.argv) > 2 else 'OAI.NumberTheory.DirichletL.Nonvanishing'


def modfile(mod):
    p = os.path.join(root, mod.replace('.', '/') + '.lean')
    return p if os.path.exists(p) else None


seen = set()
ext = set()
missing = []
stack = [start]
while stack:
    m = stack.pop()
    if m in seen:
        continue
    seen.add(m)
    f = modfile(m)
    if not f:
        missing.append(m)
        continue
    txt = open(f, encoding='utf-8', errors='ignore').read()
    for line in txt.splitlines():
        line = line.strip()
        if line.startswith('import '):
            dep = line.split()[1]
            if dep.startswith('OAI'):
                stack.append(dep)
            else:
                ext.add(dep)

print("OAI modules in closure:", len(seen))
print("missing:", missing[:20])

pat = re.compile(r'\b(sorry|admit|axiom|native_decide|implemented_by|unsafe|extern)\b')
hits = []
for m in sorted(seen):
    f = modfile(m)
    txt = open(f, encoding='utf-8', errors='ignore').read()
    for i, line in enumerate(txt.splitlines(), 1):
        s = line.strip()
        if s.startswith('--') or s.startswith('/-'):
            continue
        if pat.search(line):
            hits.append((f, i, line.strip()[:160]))
print("token hits in closure:", len(hits))
for h in hits[:40]:
    print(h)

extmods = sorted(e for e in ext if not e.startswith('Mathlib') and not e.startswith('Lean'))
print("non-Mathlib external imports:", len(extmods))
for e in extmods[:60]:
    print("  ", e)
