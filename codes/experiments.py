"""Numerical experiments for Section IV.  Usage: python3 codes/experiments.py {small|large|structured|real} [args]"""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import sys, time, json, random, gzip, csv
import numpy as np
import networkx as nx
from hsc import (HG, lower_bound, necessary_driver_set, magc, greedy_rank, necessary, verify_certificate,
                 rank_certificate, controllable, exhaustive, walk_reach)
from gen import random_uniform, scale_free, clustered, small_world, from_undirected


def timed(f, *a, **kw):
    t = time.perf_counter(); r = f(*a, **kw); return r, time.perf_counter() - t


def run_methods(H, rank_max=None, greedy_max=None, do_greedy=True, greedy_time=None):
    row = dict(n=H.n, NE=H.n_edges, tails=len(H.tails))
    row['LB'], row['LB_sec'] = timed(lower_bound, H)
    DN, row['MaG_sec'] = timed(necessary_driver_set, H); row['MaG'] = len(DN)   # lines 1-8 (D_N)
    (D, cert, info), t = timed(magc, H, DN); row['MaGC_sec'] = row['MaG_sec'] + t
    row['MaGC'] = len(D); row['Q'] = info['Q']; row['added'] = info['added']
    ok, row['verify_sec'] = timed(verify_certificate, H, D, cert); row['cert_ok'] = ok
    if do_greedy and (greedy_max is None or H.n <= greedy_max):
        G, t = timed(greedy_rank, H, 0, greedy_time)
        if G is not None:
            row['Greedy_sec'] = t; row['Greedy'] = len(G)
    if rank_max is None or H.n <= rank_max:
        r, row['rank_MaG_sec'] = timed(rank_certificate, H, DN); row['MaG_rank_ok'] = (r == H.n)
        r, row['rank_MaGC_sec'] = timed(rank_certificate, H, D); row['MaGC_rank_ok'] = (r == H.n)
    return row, DN, D


def small(out, sizes=(10, 15, 20), ks=(4, 6, 8), alphas=(0.5, 1.0), trials=10, seed=2026):
    rows = []
    for k in ks:
        for a in alphas:
            for n in sizes:
                rng = random.Random(f'{seed}-{k}-{a}-{n}')
                for t in range(trials):
                    H = random_uniform(n, k, a, rng)
                    row, DN, D = run_methods(H)
                    up = min(row['MaG'], row['MaGC'])
                    (k_nec, k_rank, exact), row['opt_sec'] = timed(exhaustive, H, up, time_limit=600)
                    row.update(k=k, alpha=a, trial=t, Opt_nec=k_nec, Opt=k_rank, opt_exact=exact)
                    rows.append(row)
                    print(k, a, n, t, {c: row[c] for c in ('LB', 'Opt_nec', 'Opt', 'MaG', 'MaGC', 'Greedy')}, flush=True)
    write(rows, out)


def large(out, alpha, sizes=(10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000), trials=3,
          seed=11, k=4, rank_max=1000, greedy_max=100):
    rows = []
    for n in sizes:
        rng = random.Random(f'{seed}-{alpha}-{n}')
        for t in range(trials):
            H = random_uniform(n, k, alpha, rng)
            row, _, _ = run_methods(H, rank_max=rank_max, greedy_max=greedy_max, greedy_time=3600)
            row.update(k=k, alpha=alpha, trial=t); rows.append(row)
            print({c: (round(v, 3) if isinstance(v, float) else v) for c, v in row.items()}, flush=True)
    write(rows, out)


def centralities(H, D):
    """in-degree, out-degree (numbers of single-headed hyperedges with the node in the head or
    tail) and betweenness in the dependency digraph; ratios of the driver mean to the mean."""
    indeg = np.zeros(H.n); outdeg = np.zeros(H.n); G = nx.DiGraph(); G.add_nodes_from(range(H.n))
    for T, Hs in zip(H.tails, H.heads):
        for h in Hs:
            indeg[h] += 1
            for t in T:
                outdeg[t] += 1; G.add_edge(t, h)
    bc = np.array([v for _, v in sorted(nx.betweenness_centrality(G).items())])
    Dl = sorted(D)
    def ratio(x):
        return float(x[Dl].mean() / x.mean()) if x.mean() > 0 else float('nan')
    return dict(r_in=ratio(indeg), r_out=ratio(outdeg), r_btw=ratio(bc),
                frac_no_in=float((indeg == 0).mean()))


def structured(out, alphas=(0.5, 1, 1.5, 2, 3, 4, 6, 8, 10), trials=10, n=100, k=4, seed=7):
    gens = dict(scale_free=scale_free, clustered=clustered, small_world=small_world)
    rows = []
    for name, g in gens.items():
        for a in alphas:
            rng = random.Random(f'{seed}-{name}-{a}')
            for t in range(trials):
                H = g(n, k, a, rng)
                row, DN, D = run_methods(H, do_greedy=False)
                row.update(topology=name, alpha=a, trial=t, k=k, **centralities(H, D))
                rows.append(row)
                print(name, a, t, row['LB'], row['MaG'], row['MaGC'], row['cert_ok'], row.get('MaG_rank_ok'), flush=True)
    write(rows, out)


def load_contact(name, min_obs=1):
    nv = [int(x) for x in gzip.open(f'data/{name}/{name}-nverts.txt.gz', 'rt')]
    sx = [int(x) for x in gzip.open(f'data/{name}/{name}-simplices.txt.gz', 'rt')]
    it = iter(sx); S = [frozenset(next(it) for _ in range(c)) for c in nv]
    from collections import Counter
    cnt = Counter(s for s in S if len(s) == 4)
    groups = [s for s, c in cnt.items() if c >= min_obs]
    nodes = sorted(set().union(*groups)); idx = {v: i for i, v in enumerate(nodes)}
    hyper = [tuple(idx[v] for v in s) for s in groups]
    # weighted (pairwise) contact degree of each node, from all simplices
    contacts = Counter()
    for s in S:
        for v in s:
            if v in idx:
                contacts[idx[v]] += len(s) - 1
    return len(nodes), hyper, nodes, contacts


def real(out):
    rows = []; drivers = {}
    for name in ('contact-primary-school', 'contact-high-school'):
        for min_obs in (1, 2, 3):
            n, hyper, nodes, contacts = load_contact(name, min_obs)
            H = from_undirected(n, hyper)
            row, DN, D = run_methods(H, do_greedy=False)
            hdeg = np.zeros(n)
            for e in hyper:
                for v in e:
                    hdeg[v] += 1
            Dl = sorted(D)
            row.update(dataset=name, min_obs=min_obs, groups=len(hyper),
                       mean_hdeg=float(hdeg.mean()), drv_hdeg=float(hdeg[Dl].mean()),
                       frac_hdeg1=float((hdeg == 1).mean()), drv_frac_hdeg1=float((hdeg[Dl] == 1).mean()),
                       **centralities(H, D))
            # how many drivers are forced: nodes all of whose groups' other members... (none, every node is a head)
            rows.append(row); drivers[f'{name}-{min_obs}'] = dict(D=[nodes[i] for i in Dl], hdeg=hdeg.tolist())
            print(name, min_obs, {c: (round(v, 3) if isinstance(v, float) else v) for c, v in row.items()}, flush=True)
    write(rows, out)
    json.dump(drivers, open(out.replace('.csv', '_drivers.json'), 'w'))


def write(rows, out):
    keys = []
    for r in rows:
        for c in r:
            if c not in keys:
                keys.append(c)
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)


if __name__ == '__main__':
    kind = sys.argv[1]
    if kind == 'small':
        small('data/small.csv')
    elif kind == 'large':
        large(f'data/large_{sys.argv[2]}.csv', float(sys.argv[2]))
    elif kind == 'structured':
        structured('data/structured.csv')
    elif kind == 'real':
        real('data/real.csv')
