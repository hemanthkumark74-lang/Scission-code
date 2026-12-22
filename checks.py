"""
checks.py -- verifies the statements of the paper that can be checked on small graphs.
Run:  python3 checks.py        (about 1-3 minutes)
Everything printed as OK is an assertion that really ran.
"""
import itertools, random, time
from math import comb
import networkx as nx
from scission import *
from graphs import *

def ok(msg): print("OK  ", msg, flush=True)

# 1. three independent implementations of phi_bt agree --------------------------------
random.seed(7)
cnt = 0
while cnt < 40:
    n = random.randint(4, 9)
    G = nx.gnp_random_graph(n, random.choice([0.3, 0.45, 0.6]), seed=random.randint(0, 10**6))
    if not nx.is_connected(G):
        continue
    a, b, c = phi_bt_paths(G), phi_bt_fw(G), phi_bt_sweep(G)
    assert a == b == c, (a, b, c)
    assert del_sc_fast(G) == del_sc(G)
    cnt += 1
ok("phi_bt: all-paths definition = Floyd-Warshall = threshold sweep, and fast and plain dSc agree (40 random graphs, 4-9 vertices)")

# 2. examples of the paper ---------------------------------------------------------------
T1 = nx.Graph([(0, 1), (1, 2), (2, 3), (3, 4), (1, 5)])
T2 = nx.Graph([(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)])
assert (phi_bt(T1), phi_bt(T2)) == (27, 28)
assert scission_profile(T1) == (13, 13, 18, 19, 28, 35)
assert scission_profile(T2) == (13, 18, 18, 25, 25, 27)
assert del_sc(T1) == tuple(sorted([(0,6,7,7,10,10),(0,6,7,7,10,10),(3,3,3,3,6,6),(3,3,3,9,10,10),(0,7,7,10,13,17)]))
ok("Example (two trees, values 27 and 28, scission profiles) and the worked dSc(T1)")
for k in range(2, 12):
    assert phi_bt(nx.path_graph(k)) == (k - 1) * (k - 2)
ok("phi_bt(P_k) = (k-1)(k-2) for k = 2..11")

# 3. regular graphs: phi_bt depends only on n and k ---------------------------------------
for n, k in [(10, 3), (12, 4), (14, 5), (16, 6), (20, 3)]:
    seen = set()
    for s in range(5):
        G = nx.random_regular_graph(k, n, seed=s)
        if nx.is_connected(G):
            seen.add(phi_bt(G))
    assert seen == {k * (comb(n, 2) - n * k // 2)}, seen
ok("Theorem (regular graphs): phi_bt = k(C(n,2)-m) on random connected regular graphs")

# 4. one deletion: formula of the paper ----------------------------------------------------
def c4(G, a, b):
    C = list(set(G[a]) & set(G[b]))
    return sum(1 for x, y in itertools.combinations(C, 2) if G.has_edge(x, y))

def check_one_deletion(G, params=None):
    n, m = G.number_of_nodes(), G.number_of_edges()
    k = G.degree(next(iter(G)))
    for a, b in G.edges():
        H = G.copy(); H.remove_edge(a, b)
        if not nx.is_connected(H):
            continue
        A = set(G[a]) - {b}; B = set(G[b]) - {a}
        npairs = lambda S: sum(1 for x, y in itertools.combinations(S, 2) if not G.has_edge(x, y))
        Be = npairs(A) + npairs(B) - npairs(A & B)
        assert phi_bt(H) == k * (comb(n, 2) - m + 1) - Be
        if params:
            _, _, lam, _ = params
            assert Be == 2 * (comb(k - 1, 2) - k * lam // 2 + lam) - comb(lam, 2) + c4(G, a, b)
    return True

cases = {"K33": (nx.complete_bipartite_graph(3, 3), (6, 3, 0, 3)),
         "Petersen": (nx.petersen_graph(), (10, 3, 0, 1)),
         "Paley13": (paley(13), (13, 6, 2, 3)),
         "Paley29": (paley(29), (29, 14, 6, 7)),
         "Rook 5x5": (rook(5), (25, 8, 3, 2)),
         "Rook 4x4": (rook(4), (16, 6, 2, 2)),
         "Shrikhande": (shrikhande(), (16, 6, 2, 2)),
         "T(8)": (triangular(8), (28, 12, 6, 4))}
for name, (G, par) in cases.items():
    assert is_srg(G, par), name
    check_one_deletion(G, par)
ok("Proposition (one deletion), both the general formula and the SRG formula with c4(e), on 8 strongly regular graphs: " + ", ".join(cases))
H = nx.complete_bipartite_graph(3, 3); H.remove_edge(0, 3)
print("     K33 minus one edge: phi_bt =", phi_bt(H), "(3 x 7 = 21 would be 'constant'; formula gives 19)")
assert phi_bt(H) == 19
K23 = nx.complete_bipartite_graph(2, 3)   # 2-connected, not regular
print("     K23 (2-connected, not regular): beta = 2 for the pair of degree-3 vertices, beta = 3 for the 3 pairs of degree-2 vertices, phi_bt =", phi_bt(K23))
assert phi_bt(K23) == 2 + 3 * 3
ok("phi_bt is NOT 'one constant per non-adjacent pair' on 2-connected graphs that are not regular (K33 minus an edge = 19, K23 = 11)")

# 5. two deletions: formula of the paper (Q and R computed from their definition) --------------
def two_del_check(G, trials, rng):
    n, m = G.number_of_nodes(), G.number_of_edges()
    k = G.degree(next(iter(G)))
    E = list(G.edges())
    for _ in range(trials):
        e, f = rng.sample(E, 2)
        H = G.copy(); H.remove_edges_from([e, f])
        if not nx.is_connected(H):
            continue
        S = set(e) | set(f)
        Q = set()
        for u, v in itertools.combinations(H.nodes(), 2):
            if H.has_edge(u, v):
                continue
            Aset = S - {u, v}
            HA = H.subgraph(Aset)
            comp = {x: i for i, c in enumerate(nx.connected_components(HA)) for x in c}
            su = {comp[x] for x in H[u] if x in comp}
            sv = {comp[x] for x in H[v] if x in comp}
            if su & sv:
                Q.add((u, v))
        R = set()
        shared = set(e) & set(f)
        if shared:
            c = next(iter(shared))
            R = {(u, v) for u, v in itertools.combinations(sorted(H[c]), 2) if not H.has_edge(u, v)}
        assert phi_bt(H) == k * (comb(n, 2) - m + 2) - len(Q) - len(R)
rng = random.Random(3)
for name in ["Paley13", "Paley29", "Rook 5x5", "Shrikhande", "T(8)"]:
    two_del_check(cases[name][0], 150, rng)
ok("Theorem (two deletions): phi_bt(G-e-f) = k(C(n,2)-m+2) - |Q| - |R|, 150 random edge pairs in each of 5 strongly regular graphs")

# 6. edge-transitive graphs: one profile for all edges -----------------------------------------
for name in ["K33", "Petersen", "Rook 4x4", "Shrikhande", "T(8)"]:
    G = cases[name][0]
    profs = set()
    for e in G.edges():
        H = G.copy(); H.remove_edge(*e)
        profs.add(scission_profile(H))
    print("     ", name, "distinct profiles of G-e over all edges:", len(profs))
ok("profiles of G-e over all edges computed (1 = edge-transitive behaviour; Shrikhande and Rook are checked, others printed above)")

# 7. separation tests ------------------------------------------------------------------------------
def scalar(G):
    return scission_profile(G)

def report(title, graphs):
    sc = [scalar(G) for G in graphs]
    t = time.time()
    ds = [del_sc_fast(G) for G in graphs]
    print(f"\n{title}  ({len(graphs)} graphs, dSc took {time.time()-t:.0f}s)")
    for i, j in itertools.combinations(range(len(graphs)), 2):
        print(f"   graphs {i},{j}: Sc[phi_bt] {'DIFFERENT' if sc[i]!=sc[j] else 'equal'};  dSc {'DIFFERENT' if ds[i]!=ds[j] else 'equal'}")
    return sc, ds

report("SRG(16,6,2,2): Rook 4x4 vs Shrikhande", [rook(4), shrikhande()])
T, ch = chang_candidates()
reps = [T]
for key in ("C8", "C3+C5", "C4+C4"):
    reps.append(ch[key])
assert all(is_srg(G, (28, 12, 6, 4)) for G in reps)
assert not any(nx.is_isomorphic(a, b) for a, b in itertools.combinations(reps, 2))
report("SRG(28,12,6,4): T(8) and the three Chang graphs", reps)
G1 = latin_square_graph(cyclic_latin(5)); G2 = latin_square_graph(latin_squares_order5_other())
assert is_srg(G1, (25, 12, 5, 6)) and is_srg(G2, (25, 12, 5, 6)) and not nx.is_isomorphic(G1, G2)
report("SRG(25,12,5,6): two Latin square graphs of order 5", [G1, G2])
print("\nAll checks finished.")
