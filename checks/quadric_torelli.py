"""Exact polynomial and lattice tests for quadric-torelli §§4–13 and mirror lattice tests.

The finite field example tests identities only. No period is computed here.
"""
from itertools import combinations, product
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

# §10. In each D_N^vee use doubled coordinates; the class of e_1 is 2,
# those of a half-spinor and its negative are 1 and 3, in some order.
# The sum of coordinates mod 4 distinguishes the classes for odd N.
for g in range(2, 7):
    n, N = 2*g - 1, 2*g + 1
    counts = {(0, 0): 1}
    for _ in range(N):
        new = {}
        for (d, r), count in counts.items():
            for x in (-2, 0, 2):
                if d+x*x <= 8:
                    key = (d+x*x, (r+x) % 4)
                    new[key] = new.get(key, 0) + count
        counts = new
    assert counts[(8, 0)] == 2*N*(N-1) and counts[(4, 2)] == 2*N
    for m in range(2, n):
        assert m*N > 8  # half-integral coordinates cannot occur at norm 2
        root_count = m*counts[(8, 0)] + (counts[(4, 2)]**2 if m == 2 else 0)
        assert root_count == (4*N*(2*N-1) if m == 2 else m*2*N*(N-1))
        faces = [frozenset(range(i*N, (i+1)*N)) for i in range(m)]
        unions = [a | b for a, b in combinations(faces, 2)]
        if m >= 3:
            assert {a & b for a, b in combinations(unions, 2) if a & b} == set(faces)
print("g=2..6: two-face roots, multi-face roots and reconstruction by pair unions")

# §11. Commutator in one affine block and the two discriminant gluings.
def affine_monodromy(h, b):
    return h.row_join(b).col_join(Matrix([[0, 0, 1]]))


for j in range(-3, 4):
    h = Matrix([[1, 1], [0, 1]])
    d = affine_monodromy(h, Matrix([2, j]))
    b = Matrix([j, 1])
    a = affine_monodromy(eye(2), b)
    assert d*a*d.inv()*a.inv() == affine_monodromy(eye(2), (h-eye(2))*b)
    assert (h-eye(2))*b == Matrix([1, 0])
glue = {(i, i) for i in range(4)}
dual_glue = {(i, -i % 4) for i in range(4)}
common = glue & dual_glue
assert common == {(0, 0), (2, 2)}
assert (len(glue)//len(common))**4 == 16
assert len(glue)**4 == 256
print("single commutator, indices from the upper lattice: 16 and 256")

# §12. A nonzero mod-4 cycle on p-subsets cannot have support <= 2.
# Compare boundary supports (even a coefficient 2 keeps the same support).
for m in range(2, 10):
    for psize in range(2, m+1):
        subsets = list(combinations(range(m), psize))
        faces = [set(combinations(I, psize-1)) for I in subsets]
        assert all(len(face) == psize for face in faces)
        assert all(len(a & b) <= 1 for a, b in combinations(faces, 2))
        assert all(set().union(*map(set, face)) == set(I)
                   for face, I in zip(faces, subsets))
# A common-axis trace scales by 2 on the dual but is still surjective.
# For two different axes one top root has traces (1,0).
for size in (5, 7, 9, 11):
    for i, j in combinations(range(size), 2):
        k = next(k for k in range(size) if k not in (i, j))
        root = tuple(int(t in (i, k)) for t in range(size))
        spin = (Fraction(1, 2),)*(size-2)
        assert sum(root) % 2 == 0 and (root[i], root[j]) == (1, 0)
        assert all(2*z == 1 for z in spin)
print("simplex boundary supports m=2..9, distinct primitive traces and dual halves")

# Mirror §6. Check only the final mod-4 implication, not the Floer operations.
matrices = 0
for a, b, c, d in product(range(4), repeat=4):
    if (a*d - b*c) % 4 != 1:
        continue
    matrices += 1
    for delta in (-1, 1):
        compatible = [eps for eps in (-1, 1)
                      if (a*d - b*c - delta**2*eps) % 4 == 0]
        assert compatible == [1]
assert matrices == 48
print("SL2(Z/4): 48 matrices and both signs of xy force discriminant +1")

# Cor. 6.21: all even subsets, all changes of W, complement and polarization.
branch = range(6)
even = [frozenset(I) for r in range(0, 7, 2) for I in combinations(branch, r)]
def quadratic_at(A, w):
    return (len(A)//2 + (w in A)) % 2


for w in branch:
    for A in even:
        assert quadratic_at(A, w) == quadratic_at(frozenset(branch)-A, w)
        for u in branch:
            assert (quadratic_at(A, w) ^ quadratic_at(A, u)) == ((w in A) ^ (u in A))
        for C in even:
            assert (quadratic_at(A ^ C, w) ^ quadratic_at(A, w)
                    ^ quadratic_at(C, w)) == len(A & C) % 2
# Translation orbit, using representatives missing the last branch point.
representatives = [A for A in even if 5 not in A]
assert len({tuple((quadratic_at(A, 5)+len(A & C)) % 2 for A in representatives)
            for C in representatives}) == 16
print("six branch points: 16 refinements and all changes of reference point")

# §13. Zero extension on dual lattices, using discriminant classes.
# For a block D_N with N odd we use twice the spin coordinates: g=(1,...,1).
# The inner product with g/2 tests orthogonality to diagonal gluing.
for m in range(2, 6):
    n = 7 if m <= 4 else 9
    for residues in product(range(4), repeat=m):
        if sum(residues) % 4:
            continue
        # One lift of each discriminant class. Adding D_N cannot alter
        # integrality of the doubled vector or parity of its coordinate sum.
        twice_w = [a for a in residues for _ in range(n)]
        assert sum(twice_w) % 2 == 0
        if all(t % 2 == 0 for t in twice_w):
            assert sum(twice_w) % 4 == 0
        # Independently change one sign in each block of a zero-extension.
        for signs in product((-1, 1), repeat=m):
            assert sum(a*(n-1+s) for a, s in zip(residues, signs)) % 2 == 0
# A 6+7+1 projection to two faces: one root goes to an isolated coordinate.
kept = [*range(6), *range(7, 14), 14]
root = [int(i == 0) - int(i == 6) for i in range(21)]
def integral_gluing(vector):
    return len({sum(vector[i:i+7]) % 2 for i in range(0, len(vector), 7)}) == 1


assert integral_gluing(root) and not integral_gluing([root[i] for i in kept])
assert integral_gluing([2*root[i] for i in kept])
print("rectangular maps: doubled dual gluing and the 6+7+1 projection")

# Mirror §§6.23–28. Check the Todd coefficient after fibre integration,
# the torsion translations and the sphere transvections in one splitting.
u_sym, d_sym, c_sym = symbols("u_sym d_sym c_sym")
v_sym = 2*u_sym - d_sym
index4 = Poly(2*u_sym**2 - c_sym*u_sym + u_sym*v_sym + v_sym**2/4, u_sym)
assert (index4.nth(2)*d_sym + index4.nth(1)).expand() == 3*d_sym - c_sym
def mu_mod2(x, t):
    return (x[0]*x[1] + x[2]*x[3] + t) % 2


vectors = list(product(range(2), repeat=4))
preserving = []
for a in product(range(4), repeat=4):
    if all(mu_mod2(x, sum(b*c for b,c in zip(a,x))) == mu_mod2(x, 0)
           for x in vectors):
        preserving.append(a)
assert set(preserving) == set(product((0, 2), repeat=4))
for x in vectors[1:]:
    allowed = []
    for t in range(4):
        for y in vectors:
            k = sum(x[i]*y[i ^ 1] for i in range(4)) % 2
            z = tuple(yi ^ (k*xi) for xi, yi in zip(x, y))
            if mu_mod2(z, k*t) != mu_mod2(y, 0):
                break
        else:
            allowed.append(t)
    assert allowed == [t for t in range(4) if mu_mod2(x, t) == 1]
    assert {sum(b*c for b,c in zip(a,x)) % 4 for a in preserving} == {0, 2}
print("line index coefficient 3, 16/256 translations and two lifts per nonzero vector")

# Thm 6.29. Push the degree-six terms formally in the sphere bundle.
# u*z=0 and pi_*z=C, where z is the pullback of the distortion.
k_sym, z_sym = symbols("k_sym z_sym")
ch3 = -5*u_sym**3/3 - u_sym*z_sym
ch2 = -u_sym**2-z_sym
poly = Poly(2*(ch3+ch2*v_sym/2+u_sym*v_sym**2/6), u_sym, z_sym)
push = {(3, 0): d_sym**2+k_sym, (2, 0): d_sym, (1, 0): 1,
        (0, 1): c_sym, (1, 1): 0, (0, 0): 0}
twice_ch2 = sum(coef*push[powers] for powers, coef in poly.terms())
adj = 2*(d_sym**2+4*k_sym)
assert (twice_ch2-adj).expand() == -6*d_sym**2-12*k_sym+d_sym*c_sym
# Degree 4 from the two conics of tangent directions. Test the factor
# versus the smooth lattice 2Z and the 48-divisibility on a spin slice.
assert [t for t in range(0, 48, 2) if (4*t) % 48 == 0] == [0, 12, 24, 36]
assert 16*(12//2)**4 == 20736
print("degree-six family index terms, adjoint subtraction, and 16*6^4")
