"""Check the rotation and orthogonal-swap graph in Proposition prop:weakmark.

Vertices are linear orders of the eight labelled spheres. The order and degree checks assume
the Hom table in Lemma lem:mckay. The last test is independent of that
table and uses Keating, arXiv:1405.0744v2, equations (4.11), (4.14), (4.15).
No identification of a vanishing cycle is inferred from these tests.
"""
from itertools import permutations
from math import factorial

import sympy as sp


A, B = 0, 1
arms = ((2, 3), (4, 5), (6, 7))
canonical = tuple(range(8))
edges = {(A, B)}
for c, d in arms:
    edges.update(((A, c), (B, c), (c, d)))


def neighbours(order):
    yield order[1:] + order[:1]
    yield order[-1:] + order[:-1]
    for i, (x, y) in enumerate(zip(order, order[1:])):
        if (min(x, y), max(x, y)) not in edges:
            yield order[:i] + (y, x) + order[i + 2:]


def cyclic_signs(order):
    # Start just after A. Each bit says whether C comes before B.
    i = order.index(A)
    tail = order[i + 1:] + order[:i]
    return tuple(tail.index(c) < tail.index(B) for c, _ in arms)


def check():
    unseen = set(permutations(canonical))
    sizes = {}
    while unseen:
        start = unseen.pop()
        signs = cyclic_signs(start)
        assert signs not in sizes, "two components with the same cyclic orders"
        todo = [start]
        size = 0
        while todo:
            order = todo.pop()
            assert cyclic_signs(order) == signs
            size += 1
            for other in neighbours(order):
                if other in unseen:
                    unseen.remove(other)
                    todo.append(other)
        k = sum(signs)
        assert size == factorial(8) * factorial(k) * factorial(3-k) // factorial(4)
        sizes[signs] = size
    assert len(sizes) == 8 and sizes[cyclic_signs(canonical)] == 10080
    print("40320 orders: 8 components, 10080 orders in the marked component")


def check_twists():
    # Reorder the vertices just for this check, as in the Euler table.
    # Write rows of the Ext matrix as sources, columns as targets.
    order = (A, B, 2, 4, 6, 3, 5, 7)
    q = 2 * sp.eye(8)
    for u, v in edges:
        i, j = order.index(u), order.index(v)
        q[i, j] = q[j, i] = 2 if (u, v) == (A, B) else 1
    ident = sp.eye(8)
    h = q[:, B]
    expected = [h, sp.Matrix([0, 0, -1, 0, 0, 0, -1, -1]),
                sp.Matrix([0, 0, 1, 1, -1, 1, 1, 0]), h]
    for k in range(4):
        f = ident
        for j in (A, *range(2, 2+k), B, *range(2+k, 5), 5, 6, 7):
            f = f * (ident - q[:, j] * ident[j, :])
        assert f**3 * h == expected[k]
        assert (f**3 == ident) == (k in (0, 3))
    print("Euler action: cubes are identity exactly for k = 0, 3")

    # Propagate upper bounds for top degrees. Only count dimensions
    # forced by the long exact sequence in the corresponding top degree.
    m = [0, 0, 1, 1, 1, 1, 1, 1]
    ranks = [0, 1, 0, 0, 0, 0, 0, 0]
    for group in ((5, 6, 7), (B,), (2, 3, 4), (A,)):
        new_m, new_ranks = m.copy(), ranks.copy()
        for i in range(8):
            if i in group:
                new_m[i] += 1
                continue
            if all(q[i, j] == 0 for j in group):
                continue
            for j in group:
                if not q[i, j]:
                    continue
                d = m[j] + (0 if i < j else 2)
                new_m[i] = max(new_m[i], d-1)
            top = new_m[i]+1
            new_ranks[i] = sum(q[i, j]*ranks[j] for j in group
                               if m[j]+(0 if i < j else 2) == top)
        m, ranks = new_m, new_ranks
    assert m == [1, 1, 2, 2, 2, 2, 2, 2] and ranks[B] == 6
    print("Reversed order: degree bound translates by 1, dimension factor >= 6")


def check_critical_values():
    x, y, z, t = sp.symbols("x y z t")
    u, v = x+sp.Rational(1, 4), y+sp.Rational(1, 4)
    m = 2*(u**2-v/2-2)*(u/2+2-v**2)-2*x*y
    g = m + 2*(3*z+x*y)**2 + 8*sp.I*z**2 + 16*sp.I*z**3/3
    X, Y = x+y, x-y
    a = 3*z + sp.Rational(25, 16)
    b = sp.Rational(49, 16) - 3*z
    c = 16*sp.I*z**3/3 + (18+8*sp.I)*z**2 - sp.Rational(1089, 128)
    assert sp.expand(g-a*X**2-(X+b)*Y**2-c) == 0

    # Reduce at i = 4 in F_17. Check degrees as well as squarefreeness.
    def poly(f, var=z):
        return sp.Poly(f, var, modulus=17)

    def reduce(f):
        numer, denom = sp.together(f.subs(sp.I, 4)).as_numer_denom()
        return poly(numer*pow(int(denom), -1, 17))

    def values(domain, value):
        return poly(sp.resultant(domain.as_expr(), t-value.as_expr(), z), t)

    a, b, c = map(reduce, (a, b, c))
    d = c+a*b**2
    e = (a*b*c.diff()*d.diff()).monic()
    w = (values(a, c)*values(c.diff(), c)*values(d.diff(), d)).monic()
    assert e == poly(z*(z-8)*(z+3)*(z+5)*(z**2+6*z-5))
    assert w == poly((t-8)*(t-5)*(t+2)*(t**2+t-1), t)
    assert (e.degree(), w.degree()) == (6, 5)
    assert e.is_sqf and w.is_sqf
    print("Cubic M_1: squarefree parameter and value polynomials mod 17 (i = 4)")


if __name__ == "__main__":
    check()
    check_twists()
    check_critical_values()
