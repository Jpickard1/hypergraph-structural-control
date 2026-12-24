"""Reruns Algorithm 1 (magc with default arguments) on every instance of Section IV, regenerated
from the same seeds, and checks that the driver-set sizes equal those reported, and that every
certificate passes the independent check."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import random, json, gzip
from collections import Counter
import pandas as pd
from hsc import magc, necessary_driver_set, verify_certificate, lower_bound
from gen import random_uniform, scale_free, clustered, small_world, from_undirected

def check(H, row, tag):
    D, cert, info = magc(H)
    ok = verify_certificate(H, D, cert)
    same = (len(D) == row['MaGC'] and lower_bound(H) == row['LB'] and info['Q'] == row['Q'])
    return ok, same

tot = bad = 0
s = pd.read_csv('data/small.csv')
for k in (4, 6, 8):
    for a in (0.5, 1.0):
        for n in (10, 15, 20):
            rng = random.Random(f'2026-{k}-{a}-{n}')
            for t in range(10):
                H = random_uniform(n, k, a, rng)
                row = s[(s.k == k) & (s.alpha == a) & (s.n == n) & (s.trial == t)].iloc[0]
                ok, same = check(H, row, 'small'); tot += 1; bad += not (ok and same)
print('small', tot, 'mismatches', bad)
for a in (0.5, 1.0):
    L = pd.read_csv(f'data/large_{a}.csv'); c0 = tot
    for n in (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000):
        rng = random.Random(f'11-{a}-{n}')
        for t in range(3):
            H = random_uniform(n, 4, a, rng)
            row = L[(L.n == n) & (L.trial == t)].iloc[0]
            ok, same = check(H, row, 'large'); tot += 1; bad += not (ok and same)
    print('large', a, tot - c0, 'mismatches so far', bad)
S = pd.read_csv('data/structured.csv'); c0 = tot
for name, g in dict(scale_free=scale_free, clustered=clustered, small_world=small_world).items():
    for a in (0.5, 1, 1.5, 2, 3, 4, 6, 8, 10):
        rng = random.Random(f'7-{name}-{a}')
        for t in range(10):
            H = g(100, 4, a, rng)
            row = S[(S.topology == name) & (S.alpha == a) & (S.trial == t)].iloc[0]
            ok, same = check(H, row, 'structured'); tot += 1; bad += not (ok and same)
print('structured', tot - c0, 'mismatches so far', bad)
R = pd.read_csv('data/real.csv'); c0 = tot
for name in ('contact-primary-school', 'contact-high-school'):
    for mo in (1, 2, 3):
        nv = [int(x) for x in gzip.open(f'data/{name}/{name}-nverts.txt.gz', 'rt')]
        sx = [int(x) for x in gzip.open(f'data/{name}/{name}-simplices.txt.gz', 'rt')]
        it = iter(sx); Sx = [frozenset(next(it) for _ in range(c)) for c in nv]
        cnt = Counter(s for s in Sx if len(s) == 4); G = [s for s, c in cnt.items() if c >= mo]
        nodes = sorted(set().union(*G)); idx = {v: i for i, v in enumerate(nodes)}
        H = from_undirected(len(nodes), [tuple(idx[v] for v in s) for s in G])
        row = R[(R.dataset == name) & (R.min_obs == mo)].iloc[0]
        ok, same = check(H, row, 'real'); tot += 1; bad += not (ok and same)
E = pd.read_csv('data/real_extra.csv'); Dx = json.load(open('data/contact_groups_extra.json'))
for name, d in Dx.items():
    for mo in (1, 2, 3):
        cnt = Counter(frozenset(g) for g in d['groups'] if len(g) == 4); G = [s for s, c in cnt.items() if c >= mo]
        nodes = sorted(set().union(*G)); idx = {v: i for i, v in enumerate(nodes)}
        H = from_undirected(len(nodes), [tuple(idx[v] for v in s) for s in G])
        row = E[(E.dataset == name) & (E.min_obs == mo)].iloc[0]
        ok, same = check(H, row, 'real'); tot += 1; bad += not (ok and same)
print('real', tot - c0, 'total', tot, 'mismatches', bad)
