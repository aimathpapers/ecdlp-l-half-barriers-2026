#!/usr/bin/env python3
"""F5 part 3 -- sweep over random plane families: how often is L_V isometric to Z^(2k)?
Quoted in report.md section 2.3 (20 samples, l = 13, k = 6 and 8)."""
import random
import f5_shortvec as S

if __name__ == '__main__':
    random.seed(2027)
    for g0 in [12, 16]:
        l = 13
        succ = 0
        dist = {}
        for _ in range(20):
            r = S.analyse(g0, l, 'graph', 3)
            key = (r['num_norm1'], r['n_orth'])
            dist[key] = dist.get(key, 0) + 1
            if r['n_orth'] == g0:
                succ += 1
        print(f"2k={g0} l={l}: L_V ~ Z^2k in {succ}/20 random instances; "
              f"(#norm1, max_orth) -> count: {dist}")
