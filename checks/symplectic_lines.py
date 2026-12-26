"""Exact arithmetic for the index-two threefolds V_d (2026-12-27).

Run with python checks/symplectic_lines.py and SymPy. The geometric inputs
(Milnor basis, line directions, index theorems) are justified in the paper.
"""

from itertools import combinations, product
from math import gcd, prod

import sympy as s
from sympy.matrices.normalforms import smith_normal_form


def arf_certificate(F):
    """Symplectic elimination mod 2, retaining the order of unpaired vectors."""
    L = F - F.T

    def pair(x, y):
        return int(x.dot(L * y)) % 2

    def q(x):
        return int(x.dot(F * x)) % 2

    vectors = s.eye(F.rows).columnspace()
    positions, values = [], []
    while vectors:
        pivot = next(((i, j) for i, j in combinations(range(len(vectors)), 2)
                      if pair(vectors[i], vectors[j])), None)
        if pivot is None:
            # q descends to the nonsingular quotient.
            assert all(q(x) == 0 for x in vectors)
            break
        i, j = pivot
        x, y = vectors[i], vectors[j]
        positions.append((i + 1, j + 1))
        values.append((q(x), q(y)))
        vectors = [(u + pair(u, y)*x + pair(u, x)*y) % 2
                   for k, u in enumerate(vectors) if k not in (i, j)]
    return sum(a*b for a, b in values) % 2, positions, values


def milnor(d, n, power, rank):
    """Seifert matrix for the tensor product of 'power' copies of A_n."""
    A = s.eye(n)
    for i in range(n - 1):
        A[i, i + 1] = -1
    F = s.kronecker_product(*([A] * power))
    L = F - F.T
    invariants = list(map(abs, smith_normal_form(L, domain=s.ZZ).diagonal()))
    assert invariants == [1]*rank + [0]*(F.rows - rank)
    arf, pairs, _ = arf_certificate(F)
    assert 2*len(pairs) == rank and arf == {2: 0, 3: 1}[d]
    print(f"V{d} Milnor: rank={rank}, radical={F.rows - rank}, Arf={arf}")

    if d == 2:
        # The lexicographic initial segment splits off the radical integrally.
        B = L[:rank, :rank]
        assert B.det() == 1
        vertices = list(product(range(1, n + 1), repeat=power))[:rank]
        assert all(any(B[i, j] for j in range(i)) for i in range(1, rank))
        e6 = [vertices.index(tuple(map(int, v)))
              for v in ("111", "112", "121", "131", "211", "311")]
        edges = {(i, j) for i, j in combinations(range(6), 2) if B[e6[i], e6[j]]}
        assert edges == {(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)}
        a, pairs, values = arf_certificate(F[:rank, :rank])
        assert a == arf
        assert pairs == [(1, j) for j in (2, 2, 2, 5, 4, 2, 5, 4, 2, 2)]
        digits = " ".join(f"{x}{y}" for x, y in values)
        assert digits == "11 00 01 11 10 11 00 01 00 11"
        print(f"  first 20: unimodular, connected, induced E6, q-pairs={digits}")
    return arf


def index_classes(r, beta):
    """Push forward the degree-four and degree-six parts of ch(E) Td(T_pi)."""
    u, z, D, K, C = s.symbols("u z D K C")
    v = 2*u - D
    ch2 = (2 - r)*u**2 - z
    ch3 = (s.Rational(4, 3) - r + beta/2)*u**3

    def push(expr):
        # u^2 = Du+K, uz = 0, pi_* z = C.
        image = {(0, 0): 0, (1, 0): 1, (2, 0): D, (3, 0): D**2 + K,
                 (0, 1): C, (1, 1): 0}
        return s.expand(sum(c*image[m] for m, c in s.Poly(expr, u, z).terms()))

    c1 = push(ch2 + u*v + v**2/4)
    p1 = 2*push(ch3 + ch2*v/2 + u*v**2/6) - 2*(D**2 + 4*K)
    assert c1 == (3 - r)*D - C and p1.coeff(C) == D
    sweep = push(beta*u**3 - v*(r*u**2 + z) + 2*u*v**2 - v**3)
    assert s.expand(sweep - (beta-r)*D**2 - (beta-2*r)*K) == D*C
    return D, K, C, c1, p1


def arithmetic(d, arf):
    weights, equations, directions = {
        2: ([1]*4 + [2], [4], (3, 4)),
        3: ([1]*5, [3], (2, 3)),
        4: ([1]*6, [2, 2], (2, 2)),
    }[d]
    h = s.Symbol("h")
    total = prod(1 + w*h for w in weights) / prod(1 + e*h for e in equations)
    chern = total.series(h, 0, 4).removeO()
    r, beta = chern.coeff(h, 2), chern.coeff(h, 3)
    assert prod(equations) == d*prod(weights)
    assert chern.coeff(h) == 2 and d*r == 12
    chi, nu = d*beta, prod(directions)
    rank = int(4 - chi)
    assert (nu, chi, rank) == {2: (12, -16, 20), 3: (6, -6, 10), 4: (4, 0, 4)}[d]
    D, K, C, c1, p1 = index_classes(r, beta)

    assert p1 == D*C - {2: 23, 3: 11, 4: 6}[d]*D**2 - {2: 32, 3: 18, 4: 12}[d]*K
    if d == 4:
        assert [t for t in range(0, 48, 2) if (4*t) % 48 == 0] == [0, 12, 24, 36]
    # Against b_x only DC contributes, with coefficient -nu times the pairing.
    square = s.expand(c1**2)
    p_b, c_b = [-nu*f.coeff(D).coeff(C) for f in (p1, square)]
    assert (p_b, c_b) == {2: (-12, -72), 3: (-6, -12), 4: (-4, 0)}[d]
    # Spin for d=2,4; use the spin-c index for d=3.
    modulus, coefficient = (48, p_b) if d % 2 == 0 else (24, p_b - 3*c_b)
    divisor = modulus // gcd(modulus, int(coefficient))
    assert divisor == {2: 4, 3: 4, 4: 12}[d]
    g = rank // 2
    index = 2**rank if d == 4 else 2**(g - 1)*(2**g + (-1)**arf)
    bound = index*(divisor//2)**rank
    assert bound == {2: 2**9*1025*2**20, 3: 496*2**10, 4: 20736}[d]
    print(f"V{d}: nu={nu}, chi={chi}, r={r}, b3={rank}, p1/2={(2-r)*h**2}, "
          f"c1(I)={c1}, p1(TF)={p1}, divisor={divisor}, bound={bound}")


def subgroup_checks():
    # In two hyperbolic planes, the equivariance equation for a central
    # F_2-valued section has a solution exactly at even level.
    def q(x):
        return ((x & (x >> 1) & 5).bit_count()) % 2

    def pairing(x, y):
        return q(x ^ y) ^ q(x) ^ q(y)

    def linear(u, x):
        return (u & x).bit_count() % 2

    for n in (0, 1):
        solutions = []
        for u in range(16):
            def fixed(x, v):
                y = x ^ v if pairing(x, v) else x
                return (linear(u, x) ^ linear(u, y)) == n*(q(y) ^ q(x))
            if all(fixed(x, v) for x in range(16) for v in range(1, 16)):
                solutions.append(u)
        assert solutions == ([0] if n == 0 else [])

    # Third roots of unity characters on squares of transvections.
    assert [(a, b) for a, b in product(range(3), repeat=2)
            if (2*a - 4*a) % 3 == (2*a - 4*b) % 3 == 0] == [(0, 0)]
    # Projection 2*(1+sigma) to the order-three central kernel.
    for d in (3, 6, 9, 12):
        for t, x, c in product(range(d), range(3), range(3)):
            proj = lambda v, a: 2*(2*a + c*v) % 3
            assert proj(-t % d, (x + c*t) % 3) == proj(t, x)
            assert proj(0, x) == x
    print("central sections: parity obstruction, mod-3 characters and retraction")


if __name__ == "__main__":
    subgroup_checks()
    arithmetic(2, milnor(2, 3, 3, 20))
    arithmetic(3, milnor(3, 2, 4, 10))
    arithmetic(4, None)
