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
                ext.add(dep.split('.')[0])

print("OAI modules in closure:", len(seen))
print("missing:", missing[:20])
print("external roots:", sorted(ext))
