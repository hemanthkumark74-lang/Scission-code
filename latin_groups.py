"""Latin square graphs of all groups of orders 8, 9, 10 and 12: scalar layer vs dSc, using edge orbits."""
import sys, time, itertools
import networkx as nx
from scission import *
import ls_lib

order = int(sys.argv[1])
G_by = {}
for name, make in ls_lib.GROUPS_SMALL[order].items():
    T = make()
    assert ls_lib.check_group(T)[0]
    nb = ls_lib.latin_square_graph(T)
    G = nx.Graph([(a, b) for a, l in nb.items() for b in l])
    G_by[name] = G
names = list(G_by)
t = time.time()
sc, ds, orb = {}, {}, {}
for nm in names:
    G = G_by[nm]
    reps, aut = edge_orbits(G)
    orb[nm] = len(reps)
    sc[nm] = scission_profile(G)
    ds[nm] = del_sc_orbit(G)
print(f"Latin square graphs of the groups of order {order} (n={order**2} vertices, degree {3*(order-1)}); time {time.time()-t:.0f}s")
for nm in names:
    print(f"   {nm:8s} edge orbits: {orb[nm]}")
for a, b in itertools.combinations(names, 2):
    print(f"   {a:7s} vs {b:7s}: Sc[phi_bt] {'DIFFERENT' if sc[a]!=sc[b] else 'equal    '}  dSc {'DIFFERENT' if ds[a]!=ds[b] else 'equal'}")
print("   (dSc is an isomorphism invariant, so every DIFFERENT in the dSc column proves the two graphs are non-isomorphic.)")
