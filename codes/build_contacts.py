"""Build group-contact hypergraphs from raw SocioPatterns contact lists (procedure of Benson et
al. 2018): for every timestamp, every maximal clique of simultaneous contacts is a group.
Sources: Lyon hospital ward (R package sand, data `hc`), HT09 conference and the Infectious
exhibition (R package networkdata, `f2f_hypertext`, `f2f_infectious`)."""
import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the repository root
import json, warnings
from collections import defaultdict
import networkx as nx
import numpy as np
warnings.filterwarnings('ignore')


def contacts_hospital():
    import pyreadr
    df = pyreadr.read_r('data/raw/sand_hc.rda')['hc']
    roles = {}
    for _, r in df.iterrows():
        roles[int(r.ID1)] = r.S1; roles[int(r.ID2)] = r.S2
    return [(int(t), int(a), int(b)) for t, a, b in zip(df.Time, df.ID1, df.ID2)], roles


def contacts_igraph(path, name):
    import rdata
    g = rdata.conversion.convert(rdata.parser.parse_file(path))[name]
    frm, to = np.asarray(g[2], int), np.asarray(g[3], int)
    ts = np.asarray(g[8][3]['timestamp'])
    return [(int(t), int(a), int(b)) for t, a, b in zip(ts, frm, to)], None


def groups(contacts):
    by_t = defaultdict(list)
    for t, a, b in contacts:
        if a != b:
            by_t[t].append((a, b))
    out = []
    for t, E in by_t.items():
        G = nx.Graph(E)
        out += [frozenset(c) for c in nx.find_cliques(G)]
    return out


if __name__ == '__main__':
    data = {'contact-hospital-lyon': contacts_hospital(),
            'contact-conference-ht09': contacts_igraph('data/raw/f2f_hypertext.rda', 'f2f_hypertext'),
            'contact-exhibition-infectious': contacts_igraph('data/raw/f2f_infectious.rda', 'f2f_infectious')}
    out = {}
    for name, (C, roles) in data.items():
        S = groups(C)
        from collections import Counter
        cnt = Counter(len(s) for s in S); uniq = Counter(len(s) for s in set(S))
        nodes = set().union(*S)
        print(name, 'people', len(nodes), 'contacts', len(C), 'groups by size', dict(sorted(cnt.items())), 'unique', dict(sorted(uniq.items())))
        out[name] = dict(groups=[sorted(s) for s in S], roles={str(k): v for k, v in (roles or {}).items()})
    json.dump(out, open('data/contact_groups_extra.json', 'w'))
