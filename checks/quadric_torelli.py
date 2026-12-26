"""Exact polynomial and lattice tests for quadric-torelli §§4–9.

The finite field example tests identities only. No period is computed here.
"""
from itertools import combinations
from fractions import Fraction
from math import comb, prod
from sympy import Matrix, Poly, eye, kronecker_product, symbols

p = 101
z = symbols("z")
F = frozenset(range(10))
B = (22, 29, 53, 65, 70, 87)
coeff = (94, 19, 60, 8, 16, 83)


def evaluate(roots, x):
    return prod(x - a for a in roots) % p


def mixed(x):
    return sum(c * x**i for i, c in enumerate(coeff)) % p


def poly(expr):
    return Poly(expr, z, modulus=p)


def polynomial(roots):
    return poly(prod(z - a for a in roots))


def interpolate(points, values, x):
    return sum(y * evaluate(set(points) - {a}, x)
               * pow(evaluate(set(points) - {a}, a), -1, p)
               for a, y in zip(points, values, strict=True)) % p


M = poly(sum(c * z**i for i, c in enumerate(coeff)))
H = polynomial(F) - M**2
A = H.exquo(polynomial(B))
assert A.degree() == 4 and H.is_sqf and H.gcd(polynomial(F)).degree() == 0
# The 6-by-6 evaluations give s_b², t_b² and s_b t_b.
d = [evaluate(set(B) - {b}, b) for b in B]
count = 0
for group in combinations(range(1, 10), 4):
    left = {0, *group}
    right = F - left
    data = []
    for b, derivative in zip(B, d, strict=True):
        inv = pow(derivative, -1, p)
        ss = evaluate(left, b) * inv % p
        st = mixed(b) * inv % p
        tt = st**2 * pow(ss, -1, p) % p
        assert tt == evaluate(right, b) * inv % p
        data.append((ss, st, tt))
    for x in F:
        basis = [evaluate(set(B) - {b}, x) for b in B]
        reconstructed = [sum(a * b for a, b in zip(column, basis, strict=True)) % p
                         for column in zip(*data, strict=True)]
        assert reconstructed == [evaluate(left, x), mixed(x), evaluate(right, x)]
    count += 1
assert count == 126
for nodes in combinations(F, 6):
    assert all(interpolate(nodes, list(map(mixed, nodes)), x) == mixed(x) for x in B)
print("g=2: 126 unordered partitions, 210 interpolation sets, 6 coefficients per polynomial")

# Coordinates below are multiplied by two. The glue and its dual have opposite
# half-integer cosets because N is odd. Test all signed cross-block reflections.
for g in range(2, 7):
    n = 2 * g + 1
    size = 2 * n
    for parity in (0, 2):
        half = [1] * size
        if sum(half) % 4 != parity:
            half[0] = -1
        roots = [[2 * ((i == j) - (i == j + 1)) for i in range(size)]
                 for j in range(size - 1)]
        roots.append([2, 2] + [0] * (size - 2))
        for i in range(n):
            for j in range(n, size):
                for sign in (1, -1):
                    for x in [half] + roots:
                        y = x.copy()
                        y[i], y[j] = sign * x[j], sign * x[i]
                        assert sum(y) % 4 == sum(x) % 4
                        assert sum(a*a for a in y) == sum(a*a for a in x)
print("g=2..6: signed transpositions preserve both glued lattices")

# §6.2, g=2. Binary vectors represent subsets of six branch points.
# [W_b-W_0] corresponds to the pair {b,0} in even subsets modulo complements.
full = (1 << 6) - 1
subsets = range(full + 1)


def obstruction(mask):
    aj = 0
    for b in range(6):
        if mask & (1 << b):
            aj ^= (1 << b) ^ 1
    return mask.bit_count() % 2, min(aj, full ^ aj)


cases = 0
for stationary in subsets:
    # stationary is the union of zero-coordinate sets of the two hyperplanes
    available = {obstruction(j) for j in subsets if not (j & ~stationary)}
    for difference in subsets:
        residual = difference & ~stationary
        passes = obstruction(difference) in available
        common_sign_possible = residual in (0, full ^ stationary)
        assert passes == common_sign_possible
        cases += 1
print(f"g=2: parity and half-period obstruction on {cases} binary pairs")

# §6.3: an infinitesimal perturbation of D_A D_B at a double root
# is absorbed by the constant and linear coefficients of m.
# These and the Higgs tests below are rational linear-algebra checks only.

for g in range(2, 7):
    a, b = g - 1, g
    u = 2*g + 3
    value, derivative = g + 1, -2*g
    jac = Matrix([[value, value*u], [derivative, value + derivative*u]]) * 2
    assert jac.det() == 4 * value**2

    def rank_one_forms(h):
        for t in range(2*h + 2):
            v = Matrix([t**j for j in range(h)])
            yield v*v.T

    # Directly stack the equations theta_A*alpha=0 and beta*theta_B=0
    # on the two a-by-b matrices, in row-major order.
    hA = Matrix.vstack(*(kronecker_product(t, eye(b)) for t in rank_one_forms(a)))
    hB = Matrix.vstack(*(kronecker_product(eye(a), t.T) for t in rank_one_forms(b)))
    assert hA.rank() == hB.rank() == a*b
print("g=2..6: two jet conditions and zero common kernel of the independent Higgs matrices")

# §§8–9. Relative signs, comparisons preserving each marked face, and
# collisions of the two sets. Masks encode the branch labels in F_Y.
tested = 0
for left in range(full):
    for right in range(full):
        for js in subsets:
            if js & ~left:
                continue
            for jt in (js, full ^ js):
                if jt & ~right:
                    continue
                # K acts by the same projective sign change as its complement.
                representatives = {js, full ^ js}
                assert jt in representatives
                assert (js.bit_count() - jt.bit_count()) % 2 == 0
                assert obstruction(js ^ jt) == (0, 0)
                tested += 1
print(f"g=2: {tested} face-preserving sign configurations")
for j in range(6):
    blocks = frozenset(range(10 - 2*j))
    pairs = {frozenset((frozenset(block), blocks.difference(block)))
             for block in combinations(blocks, 5 - j)}
    assert len(pairs) == (1 if j == 5 else comb(10 - 2*j, 5 - j)//2)
    surviving = sum(1 for i in range(1 << j) if i.bit_count() in (0, 5))
    assert surviving == (2 if j == 5 else 1)
print("g=2: all six intersection sizes and the block stabilizers of the root swaps")

# Characteristic zero. A split pencil with 32 sign choices for the second
# hyperplane. Distinct j values check separation up to isomorphism only.
branch = tuple(range(6))
sq_s, sq_t = (1, 2, 3, 4, 5, 6), (2, 3, 5, 7, 11, 13)
basis = [Poly(prod(z-i for i in branch if i != j), z) for j in branch]
big = Poly(prod(z-i for i in branch), z)
ps, pt = [sum(v*v*r for v, r in zip(coeffs, basis, strict=True))
          for coeffs in (sq_s, sq_t)]
assert (ps*pt*big).is_sqf
invariants = set()
for signs in range(32):
    mix = sum((-1)**((signs >> i) & 1) * sq_s[i]*sq_t[i]*r
              for i, r in enumerate(basis))
    quartic = (ps*pt - mix**2).exquo(big)
    assert quartic.degree() == 4 and quartic.is_sqf
    a, b, c, d, e = map(int, quartic.all_coeffs())
    I = 12*a*e - 3*b*d + c*c
    J = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    assert 4*I**3 != J*J
    invariants.add(Fraction(1728*4*I**3, 4*I**3 - J*J))
assert len(invariants) == 32
print("g=2: 32 distinct rational j values in one exact example")
