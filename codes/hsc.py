"""Structural controllability of hypergraphs: lower bound (Prop. 9), MaG-C (Algorithm 1),
greedy heuristic of Chen et al. (2021), exhaustive optimum, rank certificate.  State nodes are 0..n-1.  A hypergraph is a list of
grouped hyperedges (tail, heads) with tail a sorted tuple of k-1 distinct state nodes and heads
a frozenset of state nodes disjoint from the tail; single-headed hyperedges are (tail, h) pairs.
Driver nodes receive dedicated inputs; the control hyperedge of d is written ('c', d)."""
import random
from collections import defaultdict, deque
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import maximum_bipartite_matching, min_weight_full_bipartite_matching

P = 2 ** 24 - 3          # prime modulus of the rank certificate: full rank of W modulo P implies full rank over the rationals


class HG:
    def __init__(self, n, edges):
        g = defaultdict(set)
        for T, H in edges:
            T = tuple(sorted(T)); g[T] |= set(H)
        self.n = n
        self.tails = sorted(g)                          # distinct tails
        self.heads = [frozenset(g[T]) for T in self.tails]
        self.tid = {T: i for i, T in enumerate(self.tails)}
        self.by_node = [[] for _ in range(n)]           # tails containing a node
        for i, T in enumerate(self.tails):
            for t in set(T):
                self.by_node[t].append(i)
        self.into = [[] for _ in range(n)]              # tails entering a node
        for i, H in enumerate(self.heads):
            for h in H:
                self.into[h].append(i)

    @property
    def n_edges(self):                                  # single-headed state hyperedges
        return sum(len(H) for H in self.heads)


# ---------------------------------------------------------------------------------------
# accessibility (WalkReach) and dilations
# ---------------------------------------------------------------------------------------
def walk_reach(H, D, record=False):
    """Procedure WalkReach of Algorithm 1 (lines 16-23): accessible state nodes from the drivers D; optionally the first-visit cover F
    (F[v] = ('c', v) for drivers, else the index of the tail through which v is first visited),
    with the control hyperedges of the drivers traversed first."""
    missing = [len(set(T)) for T in H.tails]
    reached = set(); F = {}; order = []
    queue = deque()
    for d in sorted(D):
        reached.add(d); F[d] = ('c', d); order.append(d); queue.append(d)
    while queue:
        v = queue.popleft()
        for i in H.by_node[v]:
            missing[i] -= 1
            if missing[i] == 0:
                for h in sorted(H.heads[i]):
                    if h not in reached:
                        reached.add(h); F[h] = i; order.append(h); queue.append(h)
    return (reached, F, order) if record else reached


def tail_matching(H, D=()):
    """maximum matching of sources (distinct tails, then control nodes of D) to state nodes.
    Returns dict state -> source, where a source is a tail index or ('c', d)."""
    rows, cols = [], []
    for i, Hs in enumerate(H.heads):
        for h in Hs:
            rows.append(i); cols.append(h)
    Dl = sorted(D)
    for j, d in enumerate(Dl):
        rows.append(len(H.tails) + j); cols.append(d)
    nsrc = len(H.tails) + len(Dl)
    if not rows:
        return {}
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(nsrc, H.n))
    m = maximum_bipartite_matching(A, perm_type='row')     # for each state: matched source or -1
    out = {}
    for v, s in enumerate(m):
        if s >= 0:
            out[v] = s if s < len(H.tails) else ('c', Dl[s - len(H.tails)])
    return out


def no_dilation(H, D):
    return len(tail_matching(H, D)) == H.n


def necessary(H, D):
    return len(walk_reach(H, D)) == H.n and no_dilation(H, D)


def lower_bound(H):
    return H.n - len(tail_matching(H))


# ---------------------------------------------------------------------------------------
# Algorithm 1, lines 1-8
# ---------------------------------------------------------------------------------------
def greedy_accessibility(H, D):
    """Algorithm 1, lines 4-7: while some node is inaccessible, actuate the inaccessible node u
    maximizing (|WalkReach(D u {u})|, s(u)) lexicographically, where s(u) is the sum over the
    tails T containing u with r_T > 0 unvisited nodes of 1/r_T (remaining ties: smallest index)."""
    D = set(D)
    reached = walk_reach(H, D); allv = set(range(H.n))
    missing = [len(set(T) - reached) for T in H.tails]

    def cascade(c):
        new = {c}; stack = [c]; dec = {}
        while stack:
            v = stack.pop()
            for i in H.by_node[v]:
                m = dec.get(i, missing[i]) - 1; dec[i] = m
                if m == 0:
                    for h in H.heads[i]:
                        if h not in reached and h not in new:
                            new.add(h); stack.append(h)
        return new

    while reached != allv:
        best = None
        for c in sorted(allv - reached):
            new = cascade(c)
            score = sum(1.0 / missing[i] for i in H.by_node[c] if missing[i] > 0)
            key = (len(new), score)
            if best is None or key > best[0]:
                best = (key, c, new)
        _, c, new = best
        D.add(c)
        for v in new:
            for i in H.by_node[v]:
                missing[i] -= 1
        reached |= new
    return D


def necessary_driver_set(H):
    """Algorithm 1, lines 1-8: the driver set D_N (uncovered nodes of a maximum matching of the
    grouped star expansion, completed greedily until every node is accessible)."""
    M = tail_matching(H)                                          # lines 1-2
    D0 = {v for v in range(H.n) if v not in M}                   # line 3
    return greedy_accessibility(H, D0)                           # lines 4-8


# ---------------------------------------------------------------------------------------
# MaG-C (Algorithm 1): certified driver set and certificate
# ---------------------------------------------------------------------------------------
def max_weight_cover_matching(H, D, F):
    """Algorithm 1, line 10: a matching of sources to state nodes in H(A, B_D) that covers every
    state node and contains the most hyperedges of F (maximum weight with weight 2 for F and 1
    otherwise), computed as a minimum-cost matching with costs 1 for F and 2 otherwise."""
    Dl = sorted(D); nt = len(H.tails)
    rows, cols, w = [], [], []
    for i, Hs in enumerate(H.heads):
        for h in Hs:
            rows.append(h); cols.append(i); w.append(1.0 if F[h] == i else 2.0)
    for j, d in enumerate(Dl):
        rows.append(d); cols.append(nt + j); w.append(1.0 if F[d] == ('c', d) else 2.0)
    A = sp.csr_matrix((w, (rows, cols)), shape=(H.n, nt + len(Dl)))
    r, c = min_weight_full_bipartite_matching(A)
    M = {}
    for v, s in zip(r, c):
        M[int(v)] = int(s) if s < nt else ('c', Dl[s - nt])
    assert len(M) == H.n
    return M


def is_acyclic_cover(H, S):
    """S: state -> source. True if its dependency digraph is acyclic (then every node is
    accessible through S by processing a topological order)."""
    done = set(); changed = True
    while changed:
        changed = False
        for v in range(H.n):
            if v in done:
                continue
            s = S[v]
            if (isinstance(s, tuple) and s[0] == 'c') or set(H.tails[s]) <= done:
                done.add(v); changed = True
    return len(done) == H.n


def magc(H, D_N=None, choose='min'):
    """Algorithm 1 (MaG-C). Returns (D, certificate, info), certificate = (F', M') as dicts.
    D_N (lines 1-8) is computed unless it is passed in."""
    if D_N is None:
        D_N = necessary_driver_set(H)                            # lines 1-8
    D = set(D_N)
    _, F, _ = walk_reach(H, D, record=True)                     # line 9
    M = max_weight_cover_matching(H, D, F)                       # line 10
    if is_acyclic_cover(H, M):                                   # line 11
        F = dict(M)
    Q = {v for v in range(H.n) if M[v] != F[v]}                  # line 12
    hstar = None
    if not Q <= D:                                               # line 13
        cand = sorted(Q - D)
        hstar = cand[0] if choose == 'min' else cand[-1]
        D |= (Q - {hstar})
    Qp = Q & D
    Fp = {v: (('c', v) if v in Qp else F[v]) for v in range(H.n)}   # line 14 (Prop. 10)
    Mp = {v: (('c', v) if v in Qp else M[v]) for v in range(H.n)}
    return D, (Fp, Mp), dict(Q=len(Q), added=len(D) - len(D_N), hstar=hstar)


def verify_certificate(H, D, cert):
    """independent check of Proposition 8's hypothesis for the certificate H' = F' u M'."""
    Fp, Mp = cert
    edges = set()
    for S in (Fp, Mp):
        for v, s in S.items():
            if isinstance(s, tuple) and s[0] == 'c':
                if not (s[1] == v and v in D):
                    return False
            elif v not in H.heads[s]:
                return False
            edges.add((v, s))
    if len(edges) > H.n + 1:                                     # single-headed count
        return False
    if len(Mp) != H.n or len(set(Mp.values())) != H.n:          # distinct heads and tails
        return False
    # accessibility of every node in H' (WalkReach restricted to H')
    sub = defaultdict(set); ctrl = set()
    for v, s in edges:
        if isinstance(s, tuple):
            ctrl.add(v)
        else:
            sub[s].add(v)
    Hs = HG(H.n, [(H.tails[s], hs) for s, hs in sub.items()])
    return len(walk_reach(Hs, ctrl)) == H.n


# ---------------------------------------------------------------------------------------
# rank certificate: rank of W at one random integer realization modulo P
# ---------------------------------------------------------------------------------------
def rank_certificate(H, D, seed=0, max_quiet=2):
    """Generates vectors of im(W) from integer data using only additions and multiplications
    (no inverses), so each is the reduction of an integer vector in im(W); rank n mod P
    therefore proves rank n over Q, i.e. structural controllability."""
    rng = np.random.default_rng(seed)
    n = H.n
    coef = {}                                                    # c_{T,h}, nonzero mod P
    for i, Hs in enumerate(H.heads):
        for h in Hs:
            coef[(i, h)] = int(rng.integers(1, P))
    G = []                                                       # generated vectors
    basis = {}                                                   # pivot -> reduced row (rank only)

    def add(vec):
        r = vec.copy() % P
        for piv, row in basis.items():
            if r[piv]:
                r = (r - r[piv] * row) % P
        nz = np.nonzero(r)[0]
        if len(nz) == 0:
            return False
        piv = int(nz[0]); inv = pow(int(r[piv]), P - 2, P)
        basis[piv] = (r * inv) % P
        for p2 in list(basis):
            if p2 != piv and basis[p2][piv]:
                basis[p2] = (basis[p2] - basis[p2][piv] * basis[piv]) % P
        G.append(vec % P)
        return True

    for d in sorted(D):
        e = np.zeros(n, np.int64); e[d] = int(rng.integers(1, P)); add(e)
    tails = [np.array(T) for T in H.tails]
    quiet = 0
    while quiet < max_quiet and len(basis) < n:
        Gm = np.array(G, dtype=np.int64); r = len(G); K = r + 3
        C = rng.integers(0, P, size=(K, r), dtype=np.int64)
        V = np.zeros((K, n), np.int64)
        for j in range(r):
            V = (V + (C[:, j:j + 1] * Gm[j]) % P) % P
        out = np.zeros((K, n), np.int64)
        for i, T in enumerate(tails):
            m = V[:, T[0]] % P
            for t in T[1:]:
                m = (m * V[:, t]) % P
            for h in H.heads[i]:
                out[:, h] = (out[:, h] + m * coef[(i, h)]) % P
        grew = False
        for row in out:
            if add(row):
                grew = True
        quiet = 0 if grew else quiet + 1
    return len(basis)


def controllable(H, D, seeds=(0, 1)):
    return any(rank_certificate(H, D, s) == H.n for s in seeds)


# ---------------------------------------------------------------------------------------
# exhaustive optimum
# ---------------------------------------------------------------------------------------
def exhaustive(H, upper, time_limit=None):
    """smallest driver set satisfying the necessary conditions, and smallest passing the
    rank certificate (an upper bound on the true optimum). Nodes entered by no hyperedge are
    forced drivers. Returns (k_nec, k_rank, exact)."""
    import itertools, time
    t0 = time.time()
    forced = {v for v in range(H.n) if not H.into[v]}
    rest = [v for v in range(H.n) if v not in forced]
    k_nec = None
    for k in range(max(len(forced), lower_bound(H), 1), upper + 1):
        for extra in itertools.combinations(rest, k - len(forced)):
            if time_limit and time.time() - t0 > time_limit:
                return k_nec, None, False
            D = forced | set(extra)
            if not necessary(H, D):
                continue
            if k_nec is None:
                k_nec = k
            if controllable(H, D):
                return k_nec, k, True
    return k_nec, upper, True


def greedy_rank(H, seed=0, time_limit=None):
    """greedy heuristic of Chen et al. (2021): actuate, one at a time, the node that maximizes the rank of the
    nonlinear controllability matrix at a fixed random realization, until the rank is n
    (ties broken by the number of accessible nodes, then by index)."""
    import time
    t0 = time.time(); D = set(); r = 0
    while r < H.n:
        best = None
        for u in range(H.n):
            if u in D:
                continue
            if time_limit and time.time() - t0 > time_limit:
                return None
            ru = rank_certificate(H, D | {u}, seed)
            key = (ru, len(walk_reach(H, D | {u})), -u)
            if best is None or key > best[0]:
                best = (key, u)
        D.add(best[1]); r = best[0][0]
    return D
