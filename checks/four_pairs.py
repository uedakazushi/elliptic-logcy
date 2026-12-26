"""Four pairs on the genus-two curve in Example 24.14 (Python 3.10+, SymPy).
Run formulas.py as well for irreducibility over Q(s). No point approximations.
"""
from itertools import product
from math import prod
from sympy import Matrix, symbols

s, x, y = symbols("s x y")
t = s**2-2
f = x*(x*x+t*x+1)
d, h = (x*x-1)**2, 4*f
B = [x, 1/x, (x*x+2*(t+1)*x+1+2*s*y)/(x-1)**2, d/h,
     x*(x**4-6*x*x-4*t*x-3)**2/(x*h-d)**2,
     (d*d-h*h)**2/(4*d*h*(d*d+t*d*h+h*h))]
m = (1-B[3]*B[5])/(B[0]+B[1]-B[3]-B[5])
n = 1-m*(B[0]+B[1])
H, R = y*y-f, B[2]*B[4]-m*(B[2]+B[4])-n
J = Matrix([H, R]).jacobian([s, x, y])


def sample(q, s0, x0, y0):
    at = {s: s0, x: x0, y: y0}

    def mod(z):
        num, den = z.subs(at).as_numer_denom()
        return int(num)*pow(int(den), -1, q) % q

    def bit(z):
        assert z % q
        return int(pow(z, (q-1)//2, q) != 1)

    b = list(map(mod, B))
    a = [i for i in range(q) if (i*i+(s0*s0-2)*i+1) % q == 0]
    assert len(a) == 2 and len(set(b+a+[0])) == 9
    assert mod(H) == mod(R) == 0 and mod(d-h)
    jac = J.applyfunc(mod)
    det = int(jac[:, 1:].det()) % q
    assert det
    assert mod(R.subs(y, -y))
    u, v = mod(m), mod(n)
    assert (u*u+v) % q
    assert all((b[i]*b[j]-u*(b[i]+b[j])-v) % q == 0
               for i, j in [(0, 1), (2, 4), (3, 5)])

    def poly(z):
        return prod(z-k for k in b) % q

    vals = list(map(poly, [0]+a))
    signs = [bit(z) for z in vals]
    print(q, "a, b, det, f_B(0,r,r'), bits:", a, b, det, vals, signs)
    if q == 43:
        assert signs == [0, 1, 1]
        return []
    assert signs == [0, 0, 0]
    if q == 37:
        assert (u, v, poly(u)) == (31, 14, 14) and bit(poly(u))
        # Implicit differentiation. At 37 the fixed points are u +/- sqrt(13).
        direction = Matrix([1, 24, 17])
        assert (jac*direction) % q == Matrix([0, 0])

        def deriv(z):
            return sum(int(w)*mod(z.diff(z0))
                       for w, z0 in zip(direction, [s, x, y])) % q

        db = list(map(deriv, B))
        assert db == [24, 20, 10, 22, 19, 16]
        assert (deriv(m), deriv(n), deriv(m*m+n)) == (11, 12, 28)
        assert (u*u+v) % q == 13 and bit(13)
        assert 2*13*21 % q == 28
        # r(z)=z+tau(z), branch values r0,r2,r3 and L=2(m-k),
        # k^2=13. Test that the derivative of the cross ratio does not vanish.
        k, w = symbols("k w")
        sums = [(b[i]+b[j])+(db[i]+db[j])*w for i, j in [(0, 1), (2, 4), (3, 5)]]
        a0, a2, a3 = sums
        L = 2*(u+11*w-k*(1+21*w))
        top, bot = (a3-a0)*(a2-L), (a2-a0)*(a3-L)
        def residue(z):
            return z.expand().as_poly(k, modulus=q).rem((k*k-13).as_poly(k, modulus=q))
        numer = residue((top.diff(w)*bot-top*bot.diff(w)).subs(w, 0))
        denom = residue(bot.subs(w, 0))
        assert not numer.is_zero and not denom.is_zero
        print("cross ratio derivative numerator and unsquared denominator:", numer, denom)

    rows = []
    for z in b[1:5]:
        # Evaluation of (X-z)/(X-b5) on P-W0, including the leading term at W_z.
        base = (b[0]-z)*(b[0]-b[5])
        row = [bit(base)] + [bit(base*(c-z)*(c-b[5])) for c in [0]+a]
        for c in b[1:5]:
            value = c-z if c != z else prod(z-j for j in b if j != z)
            row.append(bit(base*value*(c-b[5])))
        print("".join(map(str, row)))
        rows.append(row)
    if q == 53:
        assert all(row[2] == row[3] for row in rows)
    return rows


if __name__ == "__main__":
    rows = sample(37, 9, 13, 24) + sample(43, 19, 23, 42) + sample(53, 9, 16, 50)
    kernel = [v for v in product((0, 1), repeat=8)
              if all(sum(a*b for a, b in zip(row, v)) % 2 == 0 for row in rows)]
    assert kernel == [(0,)*8, (1,)*4+(0,)*4]
    print("Verified: simple reductions, signs, nonconstant cross ratio, binary kernel.")
