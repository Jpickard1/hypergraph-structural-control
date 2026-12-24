"""Section IV-D on the additional contact hypergraphs (same procedure as real() in experiments.py)."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import json, csv
from collections import Counter
import numpy as np
import networkx as nx
from gen import from_undirected
from experiments import run_methods, centralities, write

D = json.load(open('data/contact_groups_extra.json'))
rows = []; drv = {}
for name, d in D.items():
    for r in (1, 2, 3):
        cnt = Counter(frozenset(g) for g in d['groups'] if len(g) == 4)
        G4 = [s for s, c in cnt.items() if c >= r]
        if not G4:
            continue
        nodes = sorted(set().union(*G4)); idx = {v: i for i, v in enumerate(nodes)}
        hyper = [tuple(idx[v] for v in s) for s in G4]; n = len(nodes)
        H = from_undirected(n, hyper)
        row, DN, Dc = run_methods(H, do_greedy=False)
        hd = np.zeros(n)
        for e in hyper:
            for v in e:
                hd[v] += 1
        U = nx.Graph()
        U.add_nodes_from(range(n))
        for e in hyper:
            U.add_edges_from((a, b) for a in e for b in e if a < b)
        comps = list(nx.connected_components(U))
        dn = sorted(DN)
        row.update(dataset=name, min_obs=r, groups=len(hyper), components=len(comps),
                   largest=max(map(len, comps)), mean_hdeg=float(hd.mean()),
                   MaG_hdeg_ratio=float(hd[dn].mean() / hd.mean()),
                   frac_hdeg1=float((hd == 1).mean()), MaG_frac_hdeg1=float((hd[dn] == 1).mean()))
        if d['roles']:
            role = [d['roles'][str(v)] for v in nodes]
            row['roles_all'] = dict(Counter(role)); row['roles_MaG'] = dict(Counter(role[i] for i in dn))
            row['roles_MaGC'] = dict(Counter(role[i] for i in sorted(Dc)))
        rows.append(row); drv[f'{name}-{r}'] = [nodes[i] for i in dn]
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items() if k in
               ('dataset', 'min_obs', 'n', 'groups', 'NE', 'components', 'largest', 'LB', 'MaG', 'MaGC', 'Q', 'cert_ok',
                'MaG_rank_ok', 'MaGC_rank_ok', 'rank_MaG_sec', 'MaGC_sec', 'mean_hdeg', 'MaG_hdeg_ratio',
                'frac_hdeg1', 'MaG_frac_hdeg1', 'roles_all', 'roles_MaG', 'roles_MaGC')}, flush=True)
write(rows, 'data/real_extra.csv'); json.dump(drv, open('data/real_extra_drivers.json', 'w'))
