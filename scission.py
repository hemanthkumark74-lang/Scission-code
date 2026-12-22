"""
scission.py  --  independent reference implementation of the quantities in
"An Exact Integer Edge-Deletion Invariant for Strongly Regular Graphs".

Only numpy and networkx are needed.  Three separate implementations of the
bottleneck-traffic probe are included so that they can be checked against each other:

  phi_bt_paths  : literal definition, enumerates ALL simple paths (tiny graphs only)
  phi_bt_fw     : Floyd-Warshall style minimax (vertex weights = degrees)   [fast, numpy]
  phi_bt_sweep  : threshold sweep (the algorithm described in the paper)

Definition.  For a connected graph C and distinct u,v:
  beta(u,v) = min over u-v paths P of ( max degree among the INTERIOR vertices of P ),
  and beta(u,v) = 0 if u,v are adjacent.   phi_bt(C) = sum of beta over unordered pairs.
"""
import itertools
import networkx as nx
import numpy as np


def phi_bt_paths(G):
    deg = dict(G.degree())
    total = 0
    for u, v in itertools.combinations(G.nodes(), 2):
        if G.has_edge(u, v):
            continue
        best = None
        for P in nx.all_simple_paths(G, u, v):
            c = max(deg[w] for w in P[1:-1])
            best = c if best is None else min(best, c)
        total += best
    return total


def phi_bt_fw(G):
    """Floyd-Warshall for the (min, max) semiring with vertex weights."""
    nodes = list(G.nodes())
    n = len(nodes)
    if n < 2:
        return 0
    idx = {v: i for i, v in enumerate(nodes)}
    deg = np.array([G.degree(v) for v in nodes], dtype=np.int64)
    INF = 10 ** 9
    B = np.full((n, n), INF, dtype=np.int64)
    for u, v in G.edges():
        B[idx[u], idx[v]] = 0
        B[idx[v], idx[u]] = 0
    for w in range(n):
        cand = np.maximum(np.maximum(B[:, w][:, None], B[w, :][None, :]), deg[w])
        B = np.minimum(B, cand)
    iu = np.triu_indices(n, 1)
    vals = B[iu]
    assert (vals < INF).all(), "graph must be connected"
    return int(vals.sum())


def phi_bt_sweep(G):
    nodes = list(G.nodes())
    n = len(nodes)
    if n < 2:
        return 0
    idx = {v: i for i, v in enumerate(nodes)}
    deg = dict(G.degree())
    B = {}
    for u, v in G.edges():
        B[(u, v) if idx[u] < idx[v] else (v, u)] = 0
    todo = n * (n - 1) // 2 - len(B)
    for th in sorted(set(deg.values())):
        if todo == 0:
            break
        S = {w for w in nodes if deg[w] <= th}
        seen = set()
        for s in S:
            if s in seen:
                continue
            comp, stack = {s}, [s]
            seen.add(s)
            while stack:
                x = stack.pop()
                for w in G[x]:
                    if w in S and w not in seen:
                        seen.add(w); comp.add(w); stack.append(w)
            T = set(comp)
            for c in comp:
                T.update(G[c])
            T = sorted(T, key=lambda v: idx[v])
            for i in range(len(T)):
                for j in range(i + 1, len(T)):
                    key = (T[i], T[j])
                    if key not in B:
                        B[key] = th
                        todo -= 1
    return sum(B.values())


phi_bt = phi_bt_fw  # default (fast and independent of the sweep)


def cut_weight(H, f, phi=phi_bt):
    """delta(f) = product over components C of H-f of (1 + phi(C))."""
    H2 = H.copy()
    H2.remove_edge(*f)
    val = 1
    for comp in nx.connected_components(H2):
        val *= 1 + phi(H2.subgraph(comp))
    return val


def scission_profile(H, phi=phi_bt):
    """Sc[phi](H): sorted tuple of vertex values S(v) = sum of delta(f) over edges f at v."""
    S = {v: 0 for v in H.nodes()}
    for f in H.edges():
        d = cut_weight(H, f, phi)
        S[f[0]] += d
        S[f[1]] += d
    return tuple(sorted(S.values()))


def del_sc(G, phi=phi_bt):
    """Edge-deletion fingerprint: sorted tuple of Sc profiles of all G-e."""
    out = []
    for e in G.edges():
        H = G.copy()
        H.remove_edge(*e)
        out.append(scission_profile(H, phi))
    return tuple(sorted(out))


# ---------------------------------------------------------------------------
# Faster version of the fingerprint (adjacency-matrix based).  It is checked
# against the plain version above on small graphs in checks.py.
# ---------------------------------------------------------------------------
def _phi_adj(A):
    """phi_bt of the graph with 0/1 adjacency matrix A (assumed connected)."""
    n = A.shape[0]
    if n < 2:
        return 0
    deg = A.sum(axis=1).astype(np.int64)
    INF = 10 ** 9
    B = np.where(A > 0, 0, INF).astype(np.int64)
    for w in range(n):
        cand = np.maximum(np.maximum(B[:, w][:, None], B[w, :][None, :]), deg[w])
        np.minimum(B, cand, out=B)
    return int(B[np.triu_indices(n, 1)].sum())


def _components(A):
    n = A.shape[0]
    seen = np.zeros(n, bool)
    comps = []
    for s in range(n):
        if seen[s]:
            continue
        stack, comp = [s], [s]
        seen[s] = True
        while stack:
            x = stack.pop()
            for y in np.nonzero(A[x])[0]:
                if not seen[y]:
                    seen[y] = True
                    stack.append(y)
                    comp.append(y)
        comps.append(comp)
    return comps


def _profile_adj(A):
    n = A.shape[0]
    S = np.zeros(n, dtype=object)
    S[:] = 0
    for i, j in zip(*np.nonzero(np.triu(A))):
        A[i, j] = A[j, i] = 0
        comps = _components(A)
        d = 1
        for comp in comps:
            sub = A[np.ix_(comp, comp)]
            d *= 1 + _phi_adj(sub)
        A[i, j] = A[j, i] = 1
        S[i] += d
        S[j] += d
    return tuple(sorted(int(x) for x in S))


def del_sc_fast(G):
    nodes = list(G.nodes())
    A = nx.to_numpy_array(G, nodelist=nodes, dtype=np.int8)
    out = []
    for i, j in zip(*np.nonzero(np.triu(A))):
        A[i, j] = A[j, i] = 0
        out.append(_profile_adj(A))
        A[i, j] = A[j, i] = 1
    return tuple(sorted(out))


# ---------------------------------------------------------------------------
# Orbit version: one edge per automorphism orbit (uses pynauty).  Because an
# automorphism maps G-e to G-e' isomorphically, all edges of one orbit give the
# same Scission profile, so the full multiset is the representative profile
# repeated |orbit| times.  Checked against del_sc_fast in checks.py.
# ---------------------------------------------------------------------------
def edge_orbits(G):
    import pynauty
    nodes = list(G.nodes())
    idx = {v: i for i, v in enumerate(nodes)}
    g = pynauty.Graph(len(nodes), adjacency_dict={idx[v]: [idx[w] for w in G[v]] for v in nodes})
    gens, grpsize1, grpsize2, orbits, norbits = pynauty.autgrp(g)
    edges = [tuple(sorted((idx[a], idx[b]))) for a, b in G.edges()]
    parent = {e: e for e in edges}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for p in gens:
        for (a, b) in edges:
            e2 = tuple(sorted((p[a], p[b])))
            ra, rb = find((a, b)), find(e2)
            if ra != rb:
                parent[ra] = rb
    groups = {}
    for e in edges:
        groups.setdefault(find(e), []).append(e)
    return [(nodes[v[0][0]], nodes[v[0][1]], len(v)) for v in groups.values()], grpsize1 * 10 ** grpsize2


def del_sc_orbit(G):
    reps, _ = edge_orbits(G)
    A0 = nx.to_numpy_array(G, nodelist=list(G.nodes()), dtype=np.int8)
    idx = {v: i for i, v in enumerate(G.nodes())}
    out = []
    for a, b, size in reps:
        i, j = idx[a], idx[b]
        A0[i, j] = A0[j, i] = 0
        prof = _profile_adj(A0.copy())
        A0[i, j] = A0[j, i] = 1
        out.extend([prof] * size)
    return tuple(sorted(out))
