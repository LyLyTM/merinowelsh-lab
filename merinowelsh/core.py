"""Exact small-scale laboratory for the multiplicative Merino-Welsh
conjecture, self-formalised from the abstract of da Fonseca and Goyal
(arXiv:2612.39953).

For a finite multigraph G without loops or bridges, A(G) counts acyclic
orientations, D(G) totally cyclic orientations and B(G) maximal spanning
forests.  The conjecture (Conde-Merino) asserts A(G) D(G) >= B(G)^2; the
abstract proves it for bridgeless simple graphs and proves
B(G)^2 <= (15/14)^ex(G) A(G) D(G) for loopless bridgeless multigraphs,
where ex(G) is the parallel excess.

Everything here is exact integer / Fraction arithmetic, standard library
only.  A and D are computed by deletion-contraction with memoisation on
canonical forms (degree classes refined by 1-WL colour refinement), B by
Kirchhoff's matrix-tree theorem (Bareiss determinant), and all three are
cross-checked against the Tutte subset formula
    T_G(x, y) = sum_{S subseteq E} (x-1)^(c(S)-c(E)) (y-1)^(|S|-n+c(S))
at (2, 0), (0, 2), (1, 1) and against brute-force enumeration on tiny
graphs.  Subdivisions are handled by a weighted deletion-contraction in
which an edge replaced by a path of length L branches as
    A: (2^L - 1) A_del + A_con,   D: D_del + D_con,   B: L B_del + B_con
for ordinary edges (derived in the README), so D is subdivision
invariant while A grows exponentially in L.
"""

import itertools
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache


# ---------------------------------------------------------------- graphs

def pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


_PAIRS = {n: pairs(n) for n in range(20)}
_PIDX = {n: {p: k for k, p in enumerate(_PAIRS[n])} for n in range(20)}


def edges_of(n, mask):
    return tuple(_PAIRS[n][k] for k in range(len(_PAIRS[n])) if mask >> k & 1)


def components(n, edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, v in edges:
        if u != v:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    comp = defaultdict(list)
    for i in range(n):
        comp[find(i)].append(i)
    return list(comp.values())


def is_connected(n, edges):
    return len(components(n, edges)) == 1


def is_bridge(n, edges, e):
    u, v = edges[e]
    if u == v:
        return False
    rest = edges[:e] + edges[e + 1:]
    return len(components(n, rest)) > len(components(n, edges))


def has_bridge(n, edges):
    return any(is_bridge(n, edges, i) for i in range(len(edges)))


def delete_edge(edges, e):
    return edges[:e] + edges[e + 1:]


def _contract_map(n, u, v):
    mp = {}
    nxt = 0
    for i in range(n):
        if i == v:
            continue
        mp[i] = nxt
        nxt += 1
    mp[v] = mp[u]
    return mp


def contract_edge(n, edges, e):
    u, v = edges[e]
    mp = _contract_map(n, u, v)
    out = []
    for k, (a, b) in enumerate(edges):
        if k == e:
            continue
        x, y = mp[a], mp[b]
        if x > y:
            x, y = y, x
        out.append((x, y))
    return n - 1, tuple(sorted(out))


def split_components(n, edges):
    comps = components(n, edges)
    if len(comps) == 1:
        return [(n, edges)]
    out = []
    for verts in comps:
        idx = {v: i for i, v in enumerate(verts)}
        out.append((len(verts),
                    tuple(sorted((idx[u], idx[v]) for u, v in edges
                                 if u in idx))))
    return out


# ------------------------------------------------------- canonical forms

def _degrees(n, mask):
    d = [0] * n
    for k, (i, j) in enumerate(_PAIRS[n]):
        if mask >> k & 1:
            d[i] += 1
            d[j] += 1
    return d


def canonical_simple(n, mask):
    """Max adjacency mask over permutations respecting degree classes.

    A complete isomorphism invariant: isomorphic graphs have the same
    degree multiset, and the maximum over class-respecting relabellings
    depends only on the isomorphism class.
    """
    edges = edges_of(n, mask)
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    colors = [len(adj[i]) for i in range(n)]
    for _ in range(n):
        sig = [(colors[i], tuple(sorted(colors[j] for j in adj[i])))
               for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        new_colors = [uniq[s] for s in sig]
        if len(set(new_colors)) == len(set(colors)):
            colors = new_colors
            break
        colors = new_colors
    order = sorted(range(n), key=lambda v: -colors[v])
    pos_by = defaultdict(list)
    vert_by = defaultdict(list)
    for p, v in enumerate(order):
        pos_by[colors[v]].append(p)
    for v in range(n):
        vert_by[colors[v]].append(v)
    groups = [(pos_by[c], vert_by[c]) for c in sorted(pos_by, reverse=True)]
    best = -1
    for combo in itertools.product(
            *[itertools.permutations(vs) for _, vs in groups]):
        pos = [0] * n
        for (positions, _), perm in zip(groups, combo):
            for p, v in zip(positions, perm):
                pos[v] = p
        m2 = 0
        for i, j in edges:
            a, b = pos[i], pos[j]
            if a > b:
                a, b = b, a
            m2 |= 1 << _PIDX[n][(a, b)]
        if m2 > best:
            best = m2
    return best


_GEN_CACHE = {}


def gen_unlabeled(nmax):
    """All unlabelled simple graphs on 1..nmax vertices, as canonical
    masks.  Orderly generation: children of canonical parents by adding
    one vertex with every neighbour subset, canonicalised and deduped.
    Counts reproduce 1, 2, 4, 11, 34, 156, 1044 for n = 1..7."""
    if nmax in _GEN_CACHE:
        return _GEN_CACHE[nmax]
    graphs = {1: {0}}
    for n in range(1, nmax):
        children = set()
        for mask in graphs[n]:
            base = 0
            for k, (i, j) in enumerate(_PAIRS[n]):
                if mask >> k & 1:
                    base |= 1 << _PIDX[n + 1][(i, j)]
            for sub in range(1 << n):
                m2 = base
                for v in range(n):
                    if sub >> v & 1:
                        m2 |= 1 << _PIDX[n + 1][(v, n)]
                children.add(canonical_simple(n + 1, m2))
        graphs[n + 1] = children
    _GEN_CACHE[nmax] = graphs
    return graphs


def canonical_multi(n, edges):
    """Canonical form of a multigraph (loops allowed): 1-WL colour
    refinement of degree classes, then max upper-triangular multiplicity
    matrix over permutations within colour classes."""
    mat = [[0] * n for _ in range(n)]
    for u, v in edges:
        mat[u][v] += 1
        if u != v:
            mat[v][u] += 1
    colors = [sum(mat[i]) + mat[i][i] for i in range(n)]
    for _ in range(n):
        sig = []
        for i in range(n):
            nb = tuple(sorted((colors[j], mat[i][j])
                               for j in range(n) if mat[i][j]))
            sig.append((colors[i], mat[i][i], nb))
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        new = [uniq[s] for s in sig]
        if len(set(new)) == len(set(colors)):
            colors = new
            break
        colors = new
    order = sorted(range(n), key=lambda v: -colors[v])
    pos_by = defaultdict(list)
    vert_by = defaultdict(list)
    for p, v in enumerate(order):
        pos_by[colors[v]].append(p)
    for v in range(n):
        vert_by[colors[v]].append(v)
    groups = [(pos_by[c], vert_by[c]) for c in sorted(pos_by, reverse=True)]
    best = None
    for combo in itertools.product(
            *[itertools.permutations(vs) for _, vs in groups]):
        pos = [0] * n
        for (positions, _), perm in zip(groups, combo):
            for p, v in zip(positions, perm):
                pos[v] = p
        inv = [0] * n
        for v, p in enumerate(pos):
            inv[p] = v
        key = tuple(mat[inv[i]][inv[j]] for i in range(n) for j in range(i, n))
        if best is None or key > best:
            best = key
    return n, best


# ------------------------------------------------------------- A, D, B

_cache_A = {}
_cache_D = {}


def _pick_edge(edges):
    cnt = Counter(edges)
    return max(range(len(edges)),
               key=lambda e: (cnt[edges[e]], edges[e][0] != edges[e][1]))


def A_value(n, edges):
    """Acyclic orientations: T_G(2, 0) by deletion-contraction.
    Loop -> 0, bridge -> 2 * A(contract), ordinary -> A_del + A_con."""
    edges = tuple(sorted(edges))
    if any(u == v for u, v in edges):
        return 0
    if not edges:
        return 1
    parts = split_components(n, edges)
    if len(parts) > 1:
        r = 1
        for pn, pe in parts:
            r *= A_value(pn, pe)
        return r
    key = canonical_multi(n, edges)
    if key in _cache_A:
        return _cache_A[key]
    e = _pick_edge(edges)
    cn, ce = contract_edge(n, edges, e)
    if is_bridge(n, edges, e):
        r = 2 * A_value(cn, ce)
    else:
        r = A_value(n, delete_edge(edges, e)) + A_value(cn, ce)
    _cache_A[key] = r
    return r


def D_value(n, edges):
    """Totally cyclic orientations: T_G(0, 2) by deletion-contraction.
    Bridge -> 0, loop -> 2 * D(delete), ordinary -> D_del + D_con."""
    edges = tuple(sorted(edges))
    if not edges:
        return 1
    parts = split_components(n, edges)
    if len(parts) > 1:
        r = 1
        for pn, pe in parts:
            r *= D_value(pn, pe)
        return r
    key = canonical_multi(n, edges)
    if key in _cache_D:
        return _cache_D[key]
    for e in range(len(edges)):
        if is_bridge(n, edges, e):
            _cache_D[key] = 0
            return 0
    loops = [e for e, (u, v) in enumerate(edges) if u == v]
    if loops:
        r = 2 * D_value(n, delete_edge(edges, loops[0]))
        _cache_D[key] = r
        return r
    e = _pick_edge(edges)
    cn, ce = contract_edge(n, edges, e)
    r = D_value(n, delete_edge(edges, e)) + D_value(cn, ce)
    _cache_D[key] = r
    return r


def _bareiss(mat):
    n = len(mat)
    if n == 0:
        return 1
    M = [row[:] for row in mat]
    prev = 1
    sign = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
        for i in range(k + 1, n):
            M[i][k] = 0
    return sign * M[n - 1][n - 1]


def B_value(n, edges):
    """Maximal spanning forests: T_G(1, 1), product over components of
    Kirchhoff spanning-tree counts (loops ignored)."""
    r = 1
    for verts in components(n, edges):
        if len(verts) == 1:
            continue
        idx = {v: i for i, v in enumerate(verts)}
        k = len(verts)
        L = [[0] * k for _ in range(k)]
        for u, v in edges:
            if u != v and u in idx:
                L[idx[u]][idx[u]] += 1
                L[idx[v]][idx[v]] += 1
                L[idx[u]][idx[v]] -= 1
                L[idx[v]][idx[u]] -= 1
        r *= _bareiss([row[:-1] for row in L[:-1]])
    return r


def ADB(n, edges):
    return A_value(n, edges), D_value(n, edges), B_value(n, edges)


def ratio_AD_B2(n, edges):
    A, D, B = ADB(n, edges)
    return Fraction(A * D, B * B), A, D, B


def tutte_subset(n, edges):
    """A, D, B from the Tutte subset formula (independent cross-check)."""
    edges = list(edges)
    m = len(edges)
    cE = len(components(n, edges))
    A = D = B = 0
    for mask in range(1 << m):
        sub = [edges[i] for i in range(m) if mask >> i & 1]
        c = len(components(n, sub))
        A += (-1) ** (len(sub) - n + c)
        D += (-1) ** (c - cE)
        if c == cE and len(sub) == n - cE:
            B += 1
    return A, D, B


def brute_ADB(n, edges):
    """A, D by orientation enumeration, B by forest enumeration (tiny)."""
    edges = list(edges)
    m = len(edges)
    A = D = 0
    for mask in range(1 << m):
        arcs = [(u, v) if mask >> i & 1 else (v, u)
                for i, (u, v) in enumerate(edges)]
        adj = [[] for _ in range(n)]
        for a, b in arcs:
            adj[a].append(b)
        reach = [[False] * n for _ in range(n)]
        for s in range(n):
            stack = [s]
            reach[s][s] = True
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if not reach[s][y]:
                        reach[s][y] = True
                        stack.append(y)
        if all(u != v for u, v in edges) and all(
                not (reach[u][v] and reach[v][u])
                for u in range(n) for v in range(u + 1, n)):
            A += 1
        if all(reach[b][a] for a, b in arcs):
            D += 1
    cE = len(components(n, edges))
    B = 0
    for mask in range(1 << m):
        sub = [edges[i] for i in range(m) if mask >> i & 1]
        if len(sub) == n - cE and len(components(n, sub)) == cE:
            B += 1
    return A, D, B


# ------------------------------------------- weighted (subdivision) ADB

@lru_cache(maxsize=None)
def weighted_ADB(n, wedges):
    """A, D, B of the graph obtained by replacing each weighted edge
    (u, v, L) by a path of length L.  Ordinary edge branches as
    A: (2^L-1) A_del + A_con, D: D_del + D_con, B: L B_del + B_con;
    a bridge of length L contributes 2^L / 0 / 1, a loop of length L
    (a cycle C_L pinned at one vertex) contributes (2^L-2) / 2 / L."""
    if not wedges:
        return 1, 1, 1
    plain = [(u, v) for u, v, _ in wedges]
    comps = components(n, plain)
    if len(comps) > 1:
        A = D = B = 1
        for verts in comps:
            idx = {v: i for i, v in enumerate(verts)}
            sub = tuple(sorted((idx[u], idx[v], L)
                               for u, v, L in wedges if u in idx))
            a, d, b = weighted_ADB(len(verts), sub)
            A *= a
            D *= d
            B *= b
        return A, D, B
    for i, (u, v, L) in enumerate(wedges):
        if u == v:
            a, d, b = weighted_ADB(n, wedges[:i] + wedges[i + 1:])
            return (2 ** L - 2) * a, 2 * d, L * b
    for i, (u, v, L) in enumerate(wedges):
        if is_bridge(n, plain, i):
            mp = _contract_map(n, u, v)
            sub = []
            for k, (a, b, L2) in enumerate(wedges):
                if k == i:
                    continue
                x, y = mp[a], mp[b]
                if x > y:
                    x, y = y, x
                sub.append((x, y, L2))
            a, d, b = weighted_ADB(n - 1, tuple(sorted(sub)))
            return (2 ** L) * a, 0, b
    u, v, L = wedges[0]
    a1, d1, b1 = weighted_ADB(n, wedges[1:])
    mp = _contract_map(n, u, v)
    sub = []
    for a, b, L2 in wedges[1:]:
        x, y = mp[a], mp[b]
        if x > y:
            x, y = y, x
        sub.append((x, y, L2))
    a2, d2, b2 = weighted_ADB(n - 1, tuple(sorted(sub)))
    return (2 ** L - 1) * a1 + a2, d1 + d2, L * b1 + b2


def subdivided_ADB(n, edges, times):
    """A, D, B after subdividing every edge `times` times (path length
    2^times per original edge)."""
    L = 2 ** times
    wedges = tuple(sorted((min(u, v), max(u, v), L) for u, v in edges))
    return weighted_ADB(n, wedges)


def subdivided_length_ADB(n, edges, length):
    """A, D, B after replacing every edge by a path of given length
    (length 3 is the full 2-subdivision: two new vertices per edge)."""
    wedges = tuple(sorted((min(u, v), max(u, v), length) for u, v in edges))
    return weighted_ADB(n, wedges)


def parallel_excess(mults):
    return sum(mm - 1 for mm in mults if mm > 0)


# ------------------------------------------------- expected tree degrees

def expected_degrees(n, edges):
    """Expected degree of each vertex in a uniform spanning tree, exact
    Fractions via effective resistances P(e in T) = R_eff(e)."""
    k = n - 1
    L = [[Fraction(0)] * k for _ in range(k)]
    for u, v in edges:
        if u < k:
            L[u][u] += 1
        if v < k:
            L[v][v] += 1
        if u < k and v < k:
            L[u][v] -= 1
            L[v][u] -= 1
    M = [row[:] + [Fraction(1) if i == j else Fraction(0) for j in range(k)]
         for i, row in enumerate(L)]
    for col in range(k):
        piv = next(r for r in range(col, k) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(k):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    inv = [row[k:] for row in M]

    def g(a, b):
        return inv[a][b] if a < k and b < k else Fraction(0)

    deg = [Fraction(0)] * n
    for u, v in edges:
        p = g(u, u) + g(v, v) - 2 * g(u, v)
        deg[u] += p
        deg[v] += p
    return deg


# -------------------------------------------------------------- families

def complete(n):
    return n, pairs(n)


def cycle(n):
    return n, sorted((min(i, (i + 1) % n), max(i, (i + 1) % n))
                     for i in range(n))


def wheel(n):
    e = [(i, i + 1) for i in range(n - 2)] + [(0, n - 2)] + \
        [(i, n - 1) for i in range(n - 1)]
    return n, sorted(set(e))


def complete_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def petersen():
    e = [(i, (i + 1) % 5) for i in range(5)] + \
        [(5 + i, 5 + (i + 2) % 5) for i in range(5)] + \
        [(i, 5 + i) for i in range(5)]
    return 10, sorted((min(u, v), max(u, v)) for u, v in e)


def grid(a, b):
    e = []
    for i in range(a):
        for j in range(b):
            if i + 1 < a:
                e.append((i * b + j, (i + 1) * b + j))
            if j + 1 < b:
                e.append((i * b + j, i * b + j + 1))
    return a * b, e


def bowtie(k):
    """k triangles sharing one vertex."""
    e = []
    for i in range(k):
        a, b = 1 + 2 * i, 2 + 2 * i
        e += [(0, a), (0, b), (a, b)]
    return 1 + 2 * k, sorted(e)


def theta(a, b, c):
    """Two hubs joined by three internally disjoint paths."""
    e = []
    nxt = 2
    for length in (a, b, c):
        prev = 0
        for _ in range(length - 1):
            e.append((prev, nxt))
            prev = nxt
            nxt += 1
        e.append((prev, 1))
    return nxt, sorted((min(u, v), max(u, v)) for u, v in e)


def bundle_paths(k, length):
    """k internally disjoint hub-to-hub paths of given length: the
    (length-1)-fold subdivision of k parallel edges."""
    e = []
    nxt = 2
    for _ in range(k):
        prev = 0
        for _ in range(length - 1):
            e.append((prev, nxt))
            prev = nxt
            nxt += 1
        e.append((prev, 1))
    return nxt, sorted((min(u, v), max(u, v)) for u, v in e)


# --------------------------------------------------------------- census

def census_bridgeless_connected(nmax=7):
    """Rows (n, m, edges, A, D, B, ratio) for every unlabelled connected
    bridgeless simple graph on 3..nmax vertices."""
    graphs = gen_unlabeled(nmax)
    rows = []
    for n in range(3, nmax + 1):
        for mask in graphs[n]:
            e = edges_of(n, mask)
            if not is_connected(n, e) or has_bridge(n, e):
                continue
            A, D, B = ADB(n, e)
            rows.append((n, len(e), e, A, D, B, Fraction(A * D, B * B)))
    return rows


def multigraph_census(n, max_mult):
    """Rows (mults, edges, A, D, B, ratio, ex) for connected bridgeless
    loopless multigraphs on n labelled vertices, multiplicity <= max_mult
    per pair."""
    prs = pairs(n)
    rows = []
    for mults in itertools.product(range(max_mult + 1), repeat=len(prs)):
        e = []
        for (u, v), mm in zip(prs, mults):
            e += [(u, v)] * mm
        if not e or not is_connected(n, e) or has_bridge(n, tuple(e)):
            continue
        A, D, B = ADB(n, tuple(e))
        rows.append((mults, tuple(e), A, D, B,
                     Fraction(A * D, B * B), parallel_excess(mults)))
    return rows
