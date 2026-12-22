import networkx as nx, numpy as np
from collections import Counter
from order8_table import all_connected_graphs, blind_pairs
gs = all_connected_graphs(8)
def key(vals, d=6): return tuple(sorted(np.round(list(vals), d) + 0.0))
for name, f in [("PageRank a=0.85", lambda G: nx.pagerank(G, alpha=0.85, max_iter=1000, tol=1e-10).values()),
                ("betweenness", lambda G: nx.betweenness_centrality(G).values()),
                ("Katz a=0.1", lambda G: nx.katz_centrality_numpy(G, alpha=0.1).values()),
                ("Katz a=0.05", lambda G: nx.katz_centrality_numpy(G, alpha=0.05).values()),
                ("Katz a=0.15", lambda G: nx.katz_centrality_numpy(G, alpha=0.15).values())]:
    ks = [key(f(G)) for G in gs]
    print(name, blind_pairs(ks), flush=True)
