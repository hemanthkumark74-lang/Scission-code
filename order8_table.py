"""
order8_table.py -- rebuilds Table 3 of the paper (all connected graphs of order 8) from scratch.
The 11,117 connected graphs on 8 vertices are generated here (every graph on 8 vertices is a graph
on 7 vertices plus one vertex; duplicates are removed with nauty canonical certificates), so no external
data is needed.  For each invariant we report the number of distinct values and the number of blind pairs.

usage:  python3 order8_table.py [N_PROCESSES]
"""
import sys, itertools, time, math
from collections import Counter
import numpy as np
import networkx as nx
import pynauty
from multiprocessing import Pool
from scission import scission_profile, del_sc_fast, _profile_adj


def cert(G):
    n = G.number_of_nodes()
    return pynauty.certificate(pynauty.Graph(n, adjacency_dict={v: list(G[v]) for v in G}))


def all_connected_graphs(n):
    from networkx.generators.atlas import graph_atlas_g
    base = [g for g in graph_atlas_g() if g.number_of_nodes() == n - 1]
    seen = {}
    for g in base:
        g = nx.convert_node_labels_to_integers(g)
        for r in range(0, n):
            for S in itertools.combinations(range(n - 1), r):
                h = g.copy()
                h.add_node(n - 1)
                h.add_edges_from((n - 1, s) for s in S)
                c = cert(h)
                if c not in seen:
                    seen[c] = h
    return [h for h in seen.values() if nx.is_connected(h)]


def invariants(G):
    A = nx.to_numpy_array(G)
    w, V = np.linalg.eigh(A)
    spec = tuple(np.round(w, 6) + 0.0)
    # subgraph centrality: diagonal of exp(A) = sum_j V_ij^2 exp(w_j)
    sc_diag = (V ** 2) @ np.exp(w)
    subgraph = tuple(sorted(np.round(sc_diag, 6)))
    return spec, subgraph


def work(edges_n):
    edges, n = edges_n
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(edges)
    return scission_profile(G), del_sc_fast(G)


def blind_pairs(keys):
    c = Counter(keys)
    return len(c), sum(v * (v - 1) // 2 for v in c.values())


if __name__ == "__main__":
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    t = time.time()
    graphs = all_connected_graphs(8)
    print(len(graphs), "connected graphs on 8 vertices", f"({time.time()-t:.0f}s)", flush=True)
    inv = [invariants(G) for G in graphs]
    print("adjacency spectrum        :", *blind_pairs([i[0] for i in inv]), "(distinct values, blind pairs)")
    print("subgraph centrality       :", *blind_pairs([i[1] for i in inv]))
    t = time.time()
    with Pool(procs) as P:
        res = P.map(work, [(list(G.edges()), 8) for G in graphs], chunksize=50)
    print(f"Sc and dSc computed in {time.time()-t:.0f}s")
    print("Sc[phi_bt]                :", *blind_pairs([r[0] for r in res]))
    print("(Sc[phi_bt], spectrum)    :", *blind_pairs([(r[0], i[0]) for r, i in zip(res, inv)]))
    print("dSc                       :", *blind_pairs([r[1] for r in res]))
