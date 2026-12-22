"""Small constructions of the strongly regular graphs used in the checks."""
import itertools
import networkx as nx


def rook(n):
    return nx.convert_node_labels_to_integers(
        nx.cartesian_product(nx.complete_graph(n), nx.complete_graph(n)))


def shrikhande():
    G = nx.Graph()
    S = [(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)]
    for x in range(4):
        for y in range(4):
            for dx, dy in S:
                G.add_edge((x, y), ((x + dx) % 4, (y + dy) % 4))
    return nx.convert_node_labels_to_integers(G)


def triangular(n):
    V = list(itertools.combinations(range(n), 2))
    G = nx.Graph()
    G.add_nodes_from(V)
    for a, b in itertools.combinations(V, 2):
        if set(a) & set(b):
            G.add_edge(a, b)
    return G


def seidel_switch(G, X):
    X = set(X)
    H = nx.Graph()
    H.add_nodes_from(G.nodes())
    for a, b in itertools.combinations(G.nodes(), 2):
        adj = G.has_edge(a, b)
        if (a in X) != (b in X):
            adj = not adj
        if adj:
            H.add_edge(a, b)
    return H


def cycle_edges(vs):
    return [tuple(sorted((vs[i], vs[(i + 1) % len(vs)]))) for i in range(len(vs))]


def chang_candidates():
    """T(8) switched with respect to unions of disjoint cycles of K_8 (edges of K_8 = vertices of T(8))."""
    T = triangular(8)
    cands = {
        "C8": cycle_edges(list(range(8))),
        "C3+C5": cycle_edges([0, 1, 2]) + cycle_edges([3, 4, 5, 6, 7]),
        "C4+C4": cycle_edges([0, 1, 2, 3]) + cycle_edges([4, 5, 6, 7]),
        "C3+C3": cycle_edges([0, 1, 2]) + cycle_edges([3, 4, 5]),
        "C4": cycle_edges([0, 1, 2, 3]),
    }
    return T, {k: seidel_switch(T, v) for k, v in cands.items()}


def is_srg(G, params):
    n, k, lam, mu = params
    if G.number_of_nodes() != n or any(d != k for _, d in G.degree()):
        return False
    for a, b in itertools.combinations(G.nodes(), 2):
        c = len(set(G[a]) & set(G[b]))
        if c != (lam if G.has_edge(a, b) else mu):
            return False
    return True


# ---- Paley graph on GF(25) = GF(5)[x]/(x^2-2) -------------------------------
def paley25():
    els = [(a, b) for a in range(5) for b in range(5)]

    def mul(p, q):
        return ((p[0] * q[0] + 2 * p[1] * q[1]) % 5, (p[0] * q[1] + p[1] * q[0]) % 5)

    squares = {mul(x, x) for x in els if x != (0, 0)}
    G = nx.Graph()
    G.add_nodes_from(els)
    for x in els:
        for y in els:
            d = ((x[0] - y[0]) % 5, (x[1] - y[1]) % 5)
            if d in squares:
                G.add_edge(x, y)
    return nx.convert_node_labels_to_integers(G)


def paley(p):
    sq = {(x * x) % p for x in range(1, p)}
    G = nx.Graph()
    G.add_nodes_from(range(p))
    for x in range(p):
        for y in range(x + 1, p):
            if (x - y) % p in sq:
                G.add_edge(x, y)
    return G


# ---- Latin square graphs -----------------------------------------------------
def latin_square_graph(L):
    n = len(L)
    G = nx.Graph()
    cells = [(i, j) for i in range(n) for j in range(n)]
    G.add_nodes_from(cells)
    for a, b in itertools.combinations(cells, 2):
        if a[0] == b[0] or a[1] == b[1] or L[a[0]][a[1]] == L[b[0]][b[1]]:
            G.add_edge(a, b)
    return nx.convert_node_labels_to_integers(G)


def cyclic_latin(n):
    return [[(i + j) % n for j in range(n)] for i in range(n)]


def latin_squares_order5_other():
    """A Latin square of order 5 that is not isotopic to the cyclic one (found by search; verified in checks)."""
    # Standard second main class representative of order 5.
    return [[0, 1, 2, 3, 4],
            [1, 0, 3, 4, 2],
            [2, 4, 0, 1, 3],
            [3, 2, 4, 0, 1],
            [4, 3, 1, 2, 0]]
