"""Latin square graphs of finite groups."""
import itertools
from collections import Counter
import numpy as np


def table_from(elems, mul):
    idx = {e: i for i, e in enumerate(elems)}
    n = len(elems)
    return [[idx[mul(elems[i], elems[j])] for j in range(n)] for i in range(n)]


def cyclic_product(mods):
    elems = list(itertools.product(*[range(m) for m in mods]))
    mul = lambda a, b: tuple((x + y) % m for x, y, m in zip(a, b, mods))
    return table_from(elems, mul)


def dihedral(m):  # order 2m
    elems = [(i, j) for i in range(m) for j in range(2)]
    mul = lambda a, b: ((a[0] + (-1) ** a[1] * b[0]) % m, (a[1] + b[1]) % 2)
    return table_from(elems, mul)


def dicyclic(m):  # order 4m; m=2 gives Q8, m=3 gives Dic3
    elems = [(i, j) for i in range(2 * m) for j in range(2)]
    mul = lambda a, b: ((a[0] + (-1) ** a[1] * b[0] + m * (a[1] * b[1])) % (2 * m), (a[1] + b[1]) % 2)
    return table_from(elems, mul)


def a4():
    def parity(p):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        return inv % 2
    elems = [p for p in itertools.permutations(range(4)) if parity(p) == 0]
    mul = lambda a, b: tuple(a[b[i]] for i in range(4))
    return table_from(elems, mul)


def direct_product(T1, T2):
    n1, n2 = len(T1), len(T2)
    elems = [(a, b) for a in range(n1) for b in range(n2)]
    mul = lambda x, y: (T1[x[0]][y[0]], T2[x[1]][y[1]])
    return table_from(elems, mul)


def semidihedral16():   # <a,b | a^8=b^2=1, b a b = a^3>
    elems = [(i, j) for i in range(8) for j in range(2)]
    mul = lambda a, b: ((a[0] + (3 if a[1] else 1) * b[0]) % 8, (a[1] + b[1]) % 2)
    return table_from(elems, mul)


def modular16():        # <a,b | a^8=b^2=1, b a b = a^5>
    elems = [(i, j) for i in range(8) for j in range(2)]
    mul = lambda a, b: ((a[0] + (5 if a[1] else 1) * b[0]) % 8, (a[1] + b[1]) % 2)
    return table_from(elems, mul)


def z4_semi_z4():       # <a,b | a^4=b^4=1, b a b^-1 = a^-1>
    elems = [(i, j) for i in range(4) for j in range(4)]
    mul = lambda a, b: ((a[0] + (-1) ** a[1] * b[0]) % 4, (a[1] + b[1]) % 4)
    return table_from(elems, mul)


def g16_3():            # (Z4 x Z2) : Z2, c a c = a b
    elems = [(i, j, l) for i in range(4) for j in range(2) for l in range(2)]
    mul = lambda a, b: ((a[0] + b[0]) % 4, (a[1] + b[1] + a[2] * b[0]) % 2, (a[2] + b[2]) % 2)
    return table_from(elems, mul)


def pauli16():          # Pauli group, Z4 central-product D4
    elems = [(k, x, z) for k in range(4) for x in range(2) for z in range(2)]
    mul = lambda a, b: ((a[0] + b[0] + 2 * a[2] * b[1]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)
    return table_from(elems, mul)


GROUPS = {
    16: {"Z16": lambda: cyclic_product([16]), "Z8xZ2": lambda: cyclic_product([8, 2]),
         "Z4xZ4": lambda: cyclic_product([4, 4]), "Z4xZ2xZ2": lambda: cyclic_product([4, 2, 2]),
         "Z2^4": lambda: cyclic_product([2, 2, 2, 2]), "D8": lambda: dihedral(8), "Q16": lambda: dicyclic(4),
         "SD16": semidihedral16, "M16": modular16, "Z4:Z4": z4_semi_z4, "(Z4xZ2):Z2": g16_3,
         "Z2xD4": lambda: direct_product(cyclic_product([2]), dihedral(4)),
         "Z2xQ8": lambda: direct_product(cyclic_product([2]), dicyclic(2)), "Pauli": pauli16},
}
GROUPS_SMALL = {
    8: {"Z8": lambda: cyclic_product([8]), "Z4xZ2": lambda: cyclic_product([4, 2]),
        "Z2^3": lambda: cyclic_product([2, 2, 2]), "D4": lambda: dihedral(4), "Q8": lambda: dicyclic(2)},
    9: {"Z9": lambda: cyclic_product([9]), "Z3xZ3": lambda: cyclic_product([3, 3])},
    10: {"Z10": lambda: cyclic_product([10]), "D5": lambda: dihedral(5)},
    12: {"Z12": lambda: cyclic_product([12]), "Z6xZ2": lambda: cyclic_product([6, 2]),
         "A4": a4, "D6": lambda: dihedral(6), "Dic3": lambda: dicyclic(3)},
}


def check_group(T):
    n = len(T)
    ident = [e for e in range(n) if all(T[e][x] == x and T[x][e] == x for x in range(n))]
    assoc = all(T[T[a][b]][c] == T[a][T[b][c]] for a in range(n) for b in range(n) for c in range(n))
    latin = all(len(set(row)) == n for row in T) and all(len({T[i][j] for i in range(n)}) == n for j in range(n))
    return len(ident) == 1 and assoc and latin, ident[0] if ident else None


def element_orders(T, e):
    n = len(T)
    orders = []
    for x in range(n):
        y, k = x, 1
        while y != e:
            y = T[y][x]
            k += 1
        orders.append(k)
    return tuple(sorted(Counter(orders).items()))


def is_abelian(T):
    n = len(T)
    return all(T[i][j] == T[j][i] for i in range(n) for j in range(n))


def latin_square_graph(T):
    """Cells (x,y); adjacent when they share row, column, or symbol."""
    n = len(T)
    nbrs = {}
    for x in range(n):
        for y in range(n):
            v = x * n + y
            s = set()
            for z in range(n):
                if z != y:
                    s.add(x * n + z)
                if z != x:
                    s.add(z * n + y)
            for a in range(n):
                for b in range(n):
                    if (a, b) != (x, y) and T[a][b] == T[x][y]:
                        s.add(a * n + b)
            nbrs[v] = sorted(s)
    return nbrs
