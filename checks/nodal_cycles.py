"""Finite and symbolic checks for nodal-cycles.tex, sections 3, 7--10."""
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


def check_mixed_orbit():
    """S3 at a single node. Compute the dimension of constant odd cycles."""
    x, h, q, y, w = sp.symbols("x h q y w")
    X = sp.Matrix([[x, h], [q, y]])
    J = sp.Matrix([[0, 1], [-1, 0]])
    Y, Z = X * J, X.T * J
    D, L = sp.diag(Y, Z), sp.diag(Z, Y)
    tau = sp.eye(4)[[2, 3, 0, 1], :]
    # Coefficient equalities in Q[w]/(w^2+w+1).
    def zero(A):
        assert all(sp.rem(t.expand(), w*w+w+1, w) == 0 for t in A)
    zero(D*L + X.det()*sp.eye(4))
    zero(tau*D*tau - D.xreplace({q:h, h:q}))
    zero(tau*L*tau - L.xreplace({q:h, h:q}))
    delta = sp.zeros(8)
    delta[:4, 4:], delta[4:, :4] = D, L
    dims = []
    for j in range(3):
        weights = [j-1, j+1, 1-j, -1-j, j+1, j-1, -1-j, 1-j]
        a = sp.diag(*(w**(i%3) for i in weights))
        flip = sp.diag(tau, tau)
        zero(a**3 - sp.eye(8))
        zero(flip*a*flip - a**2)
        zero(a*delta.xreplace({h:w**2*h, q:w*q}) - delta*a)
        # Unknown odd matrix with matching weights, then impose transpose
        # equivariance and anticommutation with each of four coefficients.
        W = sp.zeros(8)
        for u, v in product(range(8), repeat=2):
            if u//4 != v//4 and (weights[u]-weights[v])%3 == 0:
                W[u, v] = sp.Symbol(f"c{u}{v}")
        eq = list(flip*W - W*flip)
        for z in (x, h, q, y):
            linear = delta.diff(z)
            eq.extend(list(linear*W + W*linear))
        variables = sorted(W.free_symbols, key=str)
        mat, _ = sp.linear_eq_to_matrix(eq, variables)
        dims.append(len(variables) - mat.rank())
        if dims[-1]:
            u = W.subs(dict(zip(variables, mat.nullspace()[0])))
            assert u*u == (u*u)[0, 0]*sp.eye(8) and (u*u)[0, 0] != 0
    assert dims == [1, 0, 0]
    print("S3 equivariance, constant odd dimensions and invertible square OK:", dims)


def check_root_action():
    """Verify the sign change and equivariance in Example 10.6."""
    x, h, q, y, s, z = sp.symbols("x h q y s z", nonzero=True)
    X = sp.Matrix([[x, h], [q, y]])
    J = sp.Matrix([[0, 1], [-1, 0]])
    tau = sp.eye(4)[[2, 3, 0, 1], :]
    D = sp.diag(X*J, X.T*J) + sp.I*s*tau
    L = sp.diag(X.T*J, X*J) - sp.I*s*tau
    assert L == tau*D.subs(s, -s)*tau
    A, C = D.diff(s), L.diff(s)
    assert D.subs(s, -s)*C == -A*L
    assert A*C == C*A == sp.eye(4)
    act = sp.diag(1/z, 1, 1/z, 1)
    assert act*tau == tau*act
    for mat in D, L:
        assert (act*mat.xreplace({x:z*x, y:y/z}) - mat*act).applyfunc(
            sp.cancel) == sp.zeros(4)
    for r in range(1, 11):
        signs = list(product((-1, 1), repeat=r))
        branches = {tuple(t[0]*a for a in t[1:]) for t in signs}
        assert len(branches) == 2**(r-1)
        # Components are the orbit of (1,...,1) under independent signs.
        for t in signs:
            assert tuple((t[0]*a)**2 for a in t) == (1,)*r
    u, c, d = sp.symbols("u c d")
    assert sp.rem((u+c*u**2)**2-u**2, u**3, u) == 0
    assert sp.rem((u+c*u**2)-(u+d*u**2), u**3, u).expand() == c*u**2-d*u**2
    assert ((u+c*u**2)+(u+d*u**2)).coeff(u, 1) == 2
    # Maps to dual numbers forget the relative sign of the two factors.
    pairs = list(product((-1, 1), repeat=2))
    assert len({(a*a, b*b) for a, b in pairs}) == 1
    assert len({a*b for a, b in pairs}) == 2
    print("Syzygy sign, cyclic characters, branch signs (r=1,...,10), "
          "cubic truncation and dual-number fibre product OK")


if __name__ == "__main__":
    check_reindexing()
    check_factorization()
    check_mixed_orbit()
    check_root_action()
