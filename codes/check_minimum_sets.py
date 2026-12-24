"""Rank-test the driver sets of minimum size that satisfy the necessary conditions (at most 200
per instance) for the 180 small-scale instances of Section IV-A, which shows that the BFS optimum is exact."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import random, itertools
from hsc import necessary, lower_bound, rank_certificate
from gen import random_uniform
tested = fails = 0
for k in (4, 6, 8):
    for a in (0.5, 1.0):
        for n in (10, 15, 20):
            rng = random.Random(f'2026-{k}-{a}-{n}')
            for t in range(10):
                H = random_uniform(n, k, a, rng)
                forced = {v for v in range(n) if not H.into[v]}
                rest = [v for v in range(n) if v not in forced]
                for kk in range(max(len(forced), lower_bound(H), 1), n + 1):
                    cnt = 0
                    for ex in itertools.combinations(rest, kk - len(forced)):
                        D = forced | set(ex)
                        if necessary(H, D):
                            cnt += 1; tested += 1
                            fails += all(rank_certificate(H, D, s) != n for s in (0, 1))
                            if cnt >= 200:
                                break
                    if cnt:
                        break
print('tested', tested, 'failing the rank certificate', fails)
