"""Finite and symbolic checks for nodal-cycles.tex, sections 3, 7, 8."""
from itertools import combinations, product
import sympy as sp


def path_degree(d, positions, i, j):
    """Degree of a shortest oriented path (the identity for i=j)."""
    gaps = [b - a for a, b in zip(positions, positions[1:] + (positions[0] + d,))]
    assert sum(gaps) == d and min(gaps) > 0
    return -sum(gaps[i:j] if i <= j else gaps[i:] + gaps[:j])


def check_reindexing():
    count = 0
    for d in range(1, 9):
        for m in range(1, d + 1):
            for x, y in product(combinations(range(d), m), repeat=2):
                shift = tuple(a - b for a, b in zip(x, y))
                for i, j in product(range(m), repeat=2):
                    adjusted = path_degree(d, y, i, j) + shift[i] - shift[j]
                    assert adjusted == path_degree(d, x, i, j)
                    assert adjusted == x[i] - x[j] - d * (i > j)
                count += 1
    print("Ordered choices with matching sizes (d=1,...,8):", count)


def check_factorization():
    x, h, q, y, s = sp.symbols("x h q y s")
    X = sp.Matrix([[x, h], [q, y]])
    J = sp.Matrix([[0, 1], [-1, 0]])
    Y, Z = X * J, X.T * J
    assert Z == -Y.adjugate()
    ident = sp.eye(2)
    def block(p, r, t):
        return p.row_join(t * ident).col_join((t * ident).row_join(r))
    D = block(Y, Z, sp.I*s)
    L = block(Z, Y, -sp.I*s)
    exchange = block(sp.zeros(2), sp.zeros(2), 1)
    for left, right in ((D, L), (L, D)):
        assert (left * right).expand() == (s**2 - X.det()) * sp.eye(4)
        assert left.xreplace({h:q, q:h}) == exchange * left * exchange
    assert D.diff(s).rank() == 4
    # The sets of roots of u^2 and 4u^2 over C[u]/(u^3)
    # are disjoint after reduction of the roots modulo u^2.
    a = sp.Symbol("a")
    assert sp.gcd(a*a - 1, a*a - 4) == 1
    print("Transposition, both matrix products, parameter derivative and root test OK")


if __name__ == "__main__":
    check_reindexing()
    check_factorization()
