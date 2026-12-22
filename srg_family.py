"""
srg_family.py FILE.g6

Reads a file of graphs in graph6 format (one graph per line; all should be strongly regular with the
same parameters, e.g. the 28 graphs of SRG(40,12,2,4) from Ted Spence's page, https://www.maths.gla.ac.uk/~es/srgraphs.php,
or any list of graphs) and reports, for every pair of graphs, whether the scalar layer Sc[phi_bt](G)
and the fingerprint dSc(G) separate them.  Edge orbits (pynauty) are used, so 40-vertex graphs take seconds.
Also checks, with pynauty canonical forms, that graphs reported as equal are not isomorphic duplicates.
"""
import sys, itertools, time
import networkx as nx
import pynauty
from scission import *

graphs = [nx.convert_node_labels_to_integers(g) for g in nx.read_graph6(sys.argv[1])]
print(len(graphs), "graphs read")

def cert(G):
    n = G.number_of_nodes()
    g = pynauty.Graph(n, adjacency_dict={v: list(G[v]) for v in G})
    return pynauty.certificate(g)

certs = [cert(G) for G in graphs]
print("distinct isomorphism classes:", len(set(certs)))
t = time.time()
sc = [scission_profile(G) for G in graphs]
ds = [del_sc_orbit(G) for G in graphs]
print(f"fingerprints computed in {time.time()-t:.0f}s")
pairs = list(itertools.combinations(range(len(graphs)), 2))
non_iso = [(i, j) for i, j in pairs if certs[i] != certs[j]]
print("non-isomorphic pairs:", len(non_iso))
print("pairs NOT separated by the scalar layer Sc[phi_bt]:", sum(sc[i] == sc[j] for i, j in non_iso))
print("pairs NOT separated by dSc               :", sum(ds[i] == ds[j] for i, j in non_iso))
for i, j in non_iso:
    if sc[i] == sc[j] and ds[i] != ds[j]:
        print(f"   scalar equal, dSc different: graphs {i} and {j}")
