"""Check the Hesse quotient characters and fixed-sector counts. Python 3.10+."""

from collections import Counter
from itertools import product
from math import gcd

from sympy import Poly, Symbol, cyclotomic_poly, isprime, primitive_root


def elements(n, a):
    """Exponents for Q with last coordinate zero, then for lambda, mu mod 3n."""
    for i, j in product(range(3), repeat=2):
        chi = (-i - j) % 3
        for k in range(n):
            lam = (a * chi + 3 * k) % (3 * n)
            yield (i, j, 0), lam, (n * chi - lam) % (3 * n)


def check_arcs(n, a):
    """Lift the target arcs and compare with the two summands from the adjunction."""
    for j in range(n):
        # Each entry gives the target, degree and deck exponent on the target.
        hits = [(k, k + n*b - j, a*b % 3)
                for k in range(n) for b in range(3)
                if k + n*b in (j, j+1)]
        assert sorted(hits) == sorted([(j, 0, 0),
                                      ((j+1) % n, 1, a if j == n-1 else 0)])
        if j == n-1 and n >= 2 and a:
            # Input: Euler pairings of V with V, rho V, rho^2 V.
            def pairing(twist):
                return sum((-1)**degree * (2, -1, -1)[(power+twist) % 3]
                           for k, degree, power in hits if k == 0)
            assert (pairing(-a), pairing(a)) == (-2, 1)


def check_exact_sheets(n, a):
    """Check nD at every lift in the integral cyclotomic ring."""
    x = Symbol("x")
    order = 3*n
    phi = Poly(cyclotomic_poly(order, x), x)
    b = (-a-1) % 3 + 1
    for i in range(order):
        sheet, j = divmod(i, n)
        # Inverse Fourier transform for interpolation, evaluated at x^i.
        powers = [((b+3*k)*(i-l)) % order for l in range(n) for k in range(n)]
        val = sum(x**m for m in powers)
        expected = n*x**((-a*n*sheet) % order)
        assert Poly(val-expected, x).rem(phi).is_zero, (n, a, j, sheet)


def check_cycle(n, a):
    """Test interpolation and the sign of the final transition over a split field."""
    p = 3 * n + 1
    while not isprime(p):
        p += 3 * n
    w = pow(int(primitive_root(p)), (p - 1) // (3 * n), p)
    zeta = pow(w, n, p)
    # D(s) = s^b L(s^3), computed by inverse discrete Fourier transform.
    b = (-a - 1) % 3 + 1
    coeff = [sum(pow(w, -(b + 3 * k) * j, p) for j in range(n))
             * pow(n, -1, p) % p for k in range(n)]

    def value(s):
        return sum(c * pow(s, b + 3 * k, p) for k, c in enumerate(coeff)) % p

    assert value(0) == 0
    for j in range(3 * n):
        sheet = pow(w, j, p)
        if j < n:
            assert value(sheet) == 1
        assert value(sheet * zeta) * pow(zeta, a, p) % p == value(sheet)
        # Continue s to w*s, then quotient by (s,y) ~ (zeta*s,zeta^a*y).
        if j < n:
            l = (j + 1) % n
            q = (w * sheet * pow(w, -l, p)) % p
            assert pow(q, 3, p) == 1
            assert pow(q, -a, p) == pow(zeta, -a if l == 0 else 0, p)
    # Tensor by the inverse root on the gerbe, including the wraparound.
    for g, lam, _ in elements(n, a):
        chi = -sum(g) % 3
        for j in range(n):
            l = (j + 1) % n
            assert (-(j + 1) * lam + l * lam
                    + (n * a * chi if l == 0 else 0)) % (3 * n) == 0


def check(n, a):
    b = (n - a) % 3
    r = int(a != 0) + int(b != 0)
    m = 3 * n
    group = list(elements(n, a))
    assert len(set(group)) == 9 * n
    assert {(g, mu, lam) for g, lam, mu in group} == set(elements(n, b))

    # Test a fundamental square of monomials against the entire character image.
    image = {(lam, mu) for _, lam, mu in group}
    assert len(image) == m
    for p, q in product(range(m), repeat=2):
        trivial = all((lam * p + mu * q) % m == 0 for lam, mu in image)
        winding, rem = divmod(p - q, n)
        assert trivial == (rem == 0 and (q + a * winding) % 3 == 0)

    sectors = Counter()
    by_winding = Counter()
    for g, lam, mu in group:
        assert (n * sum(g) + lam + mu) % m == 0  # Calabi--Yau form
        if len(set(g)) == 1:
            if lam == mu == 0:
                sectors["identity"] += 1
                continue
            assert lam and mu
            # H^{j}(Omega^i) of the fixed Fermat curve has weight
            # (i-j) times the character of its holomorphic differential.
            for i, j in product(range(2), repeat=2):
                if all((i - j) * sum(h) % 3 == 0 for h, _, _ in group):
                    assert 3 - i + j == 3
                    sectors["elliptic_HH3"] += 1
            continue
        if len(set(g)) == 3:
            sectors["empty"] += 1
            continue

        # On the coordinate line spanned by the repeated eigenspace, the
        # three points have ratios -zeta^t. Test their orbit and stabilizer.
        (i, j), = [(i, j) for i in range(3) for j in range(i) if g[i] == g[j]]
        assert {(h[i] - h[j]) % 3 for h, _, _ in group} == {0, 1, 2}
        if lam and mu:
            sectors["point_HH3"] += 1
            continue
        assert bool(lam) != bool(mu)
        coord = 1 if lam == 0 else 2
        weights = {u[coord] for u in group if u[0][i] == u[0][j]}
        order = m // gcd(m, *weights)
        assert order == n
        # Lowest nonnegative power multiplying dz (or dh) is n-1.
        assert [k for k in range(n) if all((k + 1) * w % m == 0 for w in weights)] == [n - 1]
        sectors["z_axis" if coord == 1 else "h_axis"] += 1
        # Enumerate invariant forms and functions directly in z or h.
        for form in (0, 1):
            for power in range(6*n+1-form):
                if all((power+form)*w % m == 0 for w in weights):
                    ell, rem = divmod((1 if coord == 1 else -1)*(power+form), n)
                    assert not rem
                    by_winding[3-form, ell] += 1

    assert sectors["identity"] == 1 and sectors["empty"] == 2 * n
    assert sectors["elliptic_HH3"] == 2 * (n - 1)
    assert sectors["point_HH3"] == 6 * (n - 2 + r)
    assert sectors["z_axis"] == 6 * (a == 0)
    assert sectors["h_axis"] == 6 * (b == 0)
    finite = sectors["point_HH3"] + sectors["elliptic_HH3"]
    by_winding[3, 0] += finite
    assert by_winding[3, 0] == 8*n-2 and by_winding[2, 0] == 0
    for k in range(1, 7):
        for j in (2, 3):
            assert by_winding[j, k] == 6*(a == 0)
            assert by_winding[j, -k] == 6*(b == 0)
    assert finite == 8 * n - 14 + 6 * r
    assert finite + sectors["z_axis"] + sectors["h_axis"] == 8 * n - 2


if __name__ == "__main__":
    for n in range(1, 37):
        for a in range(3):
            check(n, a)
            check_cycle(n, a)
            check_arcs(n, a)
            if n in (2, 3):
                check_exact_sheets(n, a)
    print("Lifted arc indices and Euler signs passed. Exact interpolation passed for n=2,3.")
    print("Hesse quotients and cyclic gluing: all 108 ordered cases for 1 <= n <= 36 passed")
