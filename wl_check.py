"""Folklore k-WL (k=2,3) on the Rook 4x4 graph and the Shrikhande graph (SRG(16,6,2,2))."""
import itertools
import networkx as nx
from graphs import rook, shrikhande

def init_color(G, tup):
    k = len(tup)
    return (tuple(G.has_edge(tup[i], tup[j]) for i in range(k) for j in range(i + 1, k)),
            tuple(tup[i] == tup[j] for i in range(k) for j in range(i + 1, k)))

def fwl(G1, G2, k):
    graphs = [G1, G2]
    n = 16
    tuples = list(itertools.product(range(n), repeat=k))
    col = [{t: init_color(G, t) for t in tuples} for G in graphs]
    ids = {}
    def canon(c):
        return ids.setdefault(c, len(ids))
    col = [{t: canon(c) for t, c in cg.items()} for cg in col]
    while True:
        new = []
        for cg in col:
            nc = {}
            for t in tuples:
                sig = []
                for w in range(n):
                    sig.append(tuple(cg[t[:i] + (w,) + t[i + 1:]] for i in range(k)))
                nc[t] = (cg[t], tuple(sorted(sig)))
            new.append(nc)
        ids2 = {}
        new = [{t: ids2.setdefault(c, len(ids2)) for t, c in nc.items()} for nc in new]
        # stable when the number of colour classes does not grow
        if len(set(new[0].values()) | set(new[1].values())) == len(set(col[0].values()) | set(col[1].values())):
            col = new
            break
        col = new
    from collections import Counter
    return Counter(col[0].values()) != Counter(col[1].values())

R, S = rook(4), shrikhande()
for k in (2, 3):
    print(f"folklore {k}-WL distinguishes Rook 4x4 from Shrikhande:", fwl(R, S, k))
