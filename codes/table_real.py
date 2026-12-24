"""Table II: driver node selection for the contact hypergraphs (groups of four, observed at least once).

Reads real.csv (primary and high school, written by `python3 codes/experiments.py real`) and real_extra.csv
(hospital ward, conference, exhibition, written by `python3 codes/real_extra.py`) and writes table_real.tex.
The number of connected components C is recomputed from the groups."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import json
import networkx as nx
import pandas as pd
from collections import Counter
from experiments import load_contact

ROWS = [('Primary school', 'contact-primary-school'), ('High school', 'contact-high-school'),
        ('Hospital ward', 'contact-hospital-lyon'), ('Conference', 'contact-conference-ht09'),
        ('Exhibition', 'contact-exhibition-infectious')]


def components(hyper, n):
    U = nx.Graph()
    U.add_nodes_from(range(n))
    for e in hyper:
        U.add_edges_from((a, b) for a in e for b in e if a < b)
    return nx.number_connected_components(U)


def main(out='figures/table_real.tex'):
    res = pd.concat([pd.read_csv('data/real.csv'), pd.read_csv('data/real_extra.csv')], ignore_index=True)
    res = res[res.min_obs == 1]
    extra = json.load(open('data/contact_groups_extra.json'))
    lines = []
    for label, name in ROWS:
        r = res[res.dataset == name]
        if r.empty:
            raise SystemExit(f'no results for {name}; run experiments.py real and real_extra.py first')
        r = r.iloc[0]
        if name in extra:
            G4 = {frozenset(g) for g in extra[name]['groups'] if len(g) == 4}
            nodes = sorted(set().union(*G4)); idx = {v: i for i, v in enumerate(nodes)}
            C = components([tuple(idx[v] for v in g) for g in G4], len(nodes))
        else:
            n, hyper, _, _ = load_contact(name, 1)
            C = components(hyper, n)
        access = int(r.MaG) - int(r.LB)          # lines 4-7 of Algorithm 1
        lines.append(f'{label} & {int(r.n)} & {int(r.groups)} & {C} & {int(r.Q)} & {int(r.LB)} & '
                     f'{access} & {int(r.added)} & {int(r.MaGC)} \\\\')
    open(out, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
