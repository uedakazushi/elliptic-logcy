"""Finite tests for §9 of symplectic-lines.tex (2026-12-27, SymPy).

Actions on the minimal nonsingular enlargement, with all coordinates in
the chain basis, followed in type D by r, then duals of radical vectors.
The framed order is checked independently by orbit-stabilizer on forms.
"""
from math import factorial, prod

from sympy import Matrix, eye, zeros
from sympy.combinatorics import Permutation, PermutationGroup


def lattice(n, fork):
    m = n - 1 + fork
    dim = m + (n % 2 == 0) + fork
    b = zeros(dim)
    for i in range(n - 2):
        b[i, i + 1] = 1
    if n % 2 == 0:
        b[m, 0] = 1
    if fork:
        b[dim - 1, n - 1] = 1
    return b - b.T


def integral(n):
    b = lattice(n, True)
    unit = eye(b.rows)
    v = [unit[:, i] for i in range(n)]

    def shear(a):
        return a * (b * a).T

    def t(a):
        return unit + shear(a)

    r = v[-1]
    chain = v[:-1]
    for offset in (0, 1):
        w = chain[:-1] + [chain[-1] + offset * r]
        s = sum(w[::2], zeros(b.rows, 1))
        assert prod(map(t, w), start=unit)**n == unit + 2 * shear(s)
    lift = prod((t(e + r) * (unit - shear(e)) for e in chain[::2]), start=unit)
    assert lift[:, :n] == unit[:, :n] and (lift - unit) % 2 != zeros(b.rows)
    assert t(v[0]+r) * t(v[0]-r) * (unit-2*shear(v[0])) == unit+2*shear(r)
    if n >= 8:
        triple = [v[i] for i in (0, 2, 4)]
        total = unit
        for mask in range(1, 8):
            a = sum((e for i, e in enumerate(triple) if mask >> i & 1), r)
            total *= unit + (-1)**(1+mask.bit_count()) * shear(a)
        assert total == t(r)


def index(n):
    g = (n - 1) // 2
    sp = 2**(g*g) * prod(4**i - 1 for i in range(1, g+1))
    if n % 4 == 2:
        size = 2 * sp
    else:
        sign = 1 if n % 8 in (0, 1, 7) else -1
        orth = sp // (2**(g-1) * (2**g + sign))
        size = orth * (1 if n % 2 else 4**g)
    assert size % factorial(n) == 0
    return size // factorial(n)


def finite(n, fork):
    b = lattice(n, fork)
    dim = b.rows
    m = n - 1 + fork
    p = dim - m
    g = (m - p) // 2
    masks = [sum((int(b[i, j]) % 2) << i for i in range(dim)) for j in range(m)]
    forms, quad = [0], [0]
    for i, f in enumerate(masks):
        forms += [a ^ f for a in forms]
        quad += [a ^ (i < n-1) ^ ((j & f).bit_count() % 2) for j, a in enumerate(quad)]

    def twist(v):
        return Permutation([x ^ (v if (x & forms[v]).bit_count() % 2 else 0)
                            for x in range(1 << dim)])

    roots = [1 << i for i in range(n-1)]
    if fork:
        roots.append(roots[-1] ^ (1 << (n-1)))
    order = PermutationGroup([twist(v) for v in roots]).order()
    assert order == factorial(n) * (2**(n-1) if fork else 1)
    # No use of the Arf sign here. Act on q + lambda(-,z) via all T_v.
    reached, stack = {0}, [0]
    while stack:
        x = stack.pop()
        for v in range(1, 1 << m):
            if (quad[v] ^ ((x & forms[v]).bit_count() % 2)) == 0:
                y = x ^ v
                if y not in reached:
                    reached.add(y)
                    stack.append(y)
    sp = 2**(g*g) * prod(4**i - 1 for i in range(1, g+1))
    full = sp * 2**(2*g*p + p*(p+1)//2)
    assert full == order * len(reached) * index(n)
    return order


if __name__ == "__main__":
    for n in range(4, 25, 2):
        integral(n)
    for n in range(3, 9):
        print(n, finite(n, False), finite(n, True) if n >= 4 else "-", index(n))
    assert [index(n) for n in range(3, 9)] == [1, 1, 1, 2, 8, 64]
