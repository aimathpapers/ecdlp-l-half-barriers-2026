import itertools, cmath, math
# re-run the search logic but just collect hits and check injectivity of ell
N=8; L=4
# We'll reuse the pattern set from gadget_search by importing (careful: main runs only if __main__)
import importlib.util, sys
spec = importlib.util.spec_from_file_location("gs", "gadget_search.py")
gs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gs)
hits = gs.search(N, L)
print("hits", len(hits))
inj = []
for (Nn, Ll, alpha, b) in hits:
    ls = [ (b[0]+b[1]*x[0]+b[2]*x[1]+b[3]*x[2]) % N for x in gs.CUBE ]
    if len(set(ls)) == 8:
        inj.append((alpha,b,ls))
print("injective-ell hits:", len(inj))
for h in inj[:20]:
    print(h)
# Also list distinct ell image sizes among hits
from collections import Counter
cnt = Counter()
for (Nn,Ll,alpha,b) in hits:
    ls = [ (b[0]+b[1]*x[0]+b[2]*x[1]+b[3]*x[2]) % N for x in gs.CUBE ]
    cnt[len(set(ls))] += 1
print("image-size counts:", cnt)
