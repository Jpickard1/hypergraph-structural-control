"""Hypergraph generators. Every state hyperedge has a tail of k-1 distinct nodes and a head of
1..k-2 nodes disjoint from the tail (drift of odd degree k-1 for even k); hyperedges with a
common tail are grouped. N_E = round(alpha*n) distinct tails."""
import random
from hsc import HG


def _head(rng, n, T, k, pick=None):
    size = rng.randint(1, min(k - 2, n - len(T)))
    out = set()
    while len(out) < size:
        h = pick() if pick else rng.randrange(n)
        if h not in T:
            out.add(h)
    return out


def random_uniform(n, k, alpha, rng):
    NE = max(1, round(alpha * n)); seen = set(); edges = []
    while len(edges) < NE:
        T = tuple(sorted(rng.sample(range(n), k - 1)))
        if T in seen:
            continue
        seen.add(T); edges.append((T, _head(rng, n, T, k)))
    return HG(n, edges)


def scale_free(n, k, alpha, rng):
    """preferential attachment: tail and head nodes are drawn with probability proportional
    to 1 + (number of hyperedges already containing them), so hubs emerge."""
    NE = max(1, round(alpha * n)); deg = [1] * n; seen = set(); edges = []

    def pick():
        return rng.choices(range(n), weights=deg)[0]
    while len(edges) < NE:
        T = set()
        while len(T) < k - 1:
            T.add(pick())
        T = tuple(sorted(T))
        if T in seen:
            continue
        H = _head(rng, n, T, k, pick)
        seen.add(T); edges.append((T, H))
        for v in set(T) | H:
            deg[v] += 1
    return HG(n, edges)


def clustered(n, k, alpha, rng, modules=5, p_in=0.9):
    """modules of equal size; with probability p_in all nodes of a hyperedge lie in one module."""
    NE = max(1, round(alpha * n)); size = n // modules; seen = set(); edges = []
    while len(edges) < NE:
        if rng.random() < p_in:
            m = rng.randrange(modules); pool = list(range(m * size, (m + 1) * size))
        else:
            pool = list(range(n))
        nodes = rng.sample(pool, k - 1 + rng.randint(1, k - 2))
        T = tuple(sorted(nodes[:k - 1])); H = set(nodes[k - 1:])
        if T in seen:
            continue
        seen.add(T); edges.append((T, H))
    return HG(n, edges)


def small_world(n, k, alpha, rng, width=None, p_rewire=0.1):
    """ring lattice: the nodes of a hyperedge lie in a window of consecutive nodes; each node is
    rewired to a uniformly random node with probability p_rewire."""
    width = width or 2 * (k - 1)
    NE = max(1, round(alpha * n)); seen = set(); edges = []
    while len(edges) < NE:
        i = rng.randrange(n)
        nodes = [(i + o) % n for o in rng.sample(range(width + 1), k - 1 + rng.randint(1, k - 2))]
        nodes = [rng.randrange(n) if rng.random() < p_rewire else v for v in nodes]
        if len(set(nodes)) < len(nodes):
            continue
        T = tuple(sorted(nodes[:k - 1])); H = set(nodes[k - 1:])
        if T in seen:
            continue
        seen.add(T); edges.append((T, H))
    return HG(n, edges)


def from_undirected(n, hyperedges):
    """k-uniform undirected hypergraph -> directed hypergraph of its adjacency tensor: every
    hyperedge e contributes, for each v in e, the state hyperedge with head v and tail e \\ {v}."""
    edges = []
    for e in hyperedges:
        for v in e:
            edges.append((tuple(sorted(set(e) - {v})), {v}))
    return HG(n, edges)
