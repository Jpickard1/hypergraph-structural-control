"""Regenerates the 180 small-scale instances from their seeds and checks that the matching bound,
MaG-C, greedy selection, and the exhaustive optimum reproduce Table I exactly (about 30 s)."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import sys, random; sys.path.insert(0, '.')
import pandas as pd
from hsc import magc, necessary_driver_set, greedy_rank, exhaustive, lower_bound
from gen import random_uniform
d = pd.read_csv('data/small.csv'); bad = 0; i = 0
for k in (4, 6, 8):
    for a in (0.5, 1.0):
        for n in (10, 15, 20):
            rng = random.Random(f'2026-{k}-{a}-{n}')
            for t in range(10):
                H = random_uniform(n, k, a, rng)
                r = d[(d.k == k) & (d.alpha == a) & (d.n == n) & (d.trial == t)].iloc[0]
                DN = necessary_driver_set(H); D, _, _ = magc(H)
                G = greedy_rank(H)
                G = G[0] if isinstance(G, tuple) else G
                up = min(len(DN), len(D)); _, opt, _ = exhaustive(H, up, time_limit=600)
                got = (lower_bound(H), len(D), len(G), opt); want = (r.LB, r.MaGC, r.Greedy, r.Opt)
                if tuple(map(int, got)) != tuple(map(int, want)):
                    bad += 1; print('mismatch', k, a, n, t, got, want)
                i += 1
print(i, 'instances,', bad, 'mismatches')
