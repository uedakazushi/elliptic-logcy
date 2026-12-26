"""Checks for the covers, Clifford charts and sign action in Sections 36–38 and 40.

All divisor vectors use degrees along C0, F1, E1, F2, E2, L+, L-.
The checks do not establish Floer or derived equivalences.
"""
from itertools import product
import sympy as s


def check_pairs():
    O, T, H, F, H2, S, R = (s.eye(7).col(i) for i in range(7))
    D0, D1 = H-2*O, H-2*T
    D2, D3 = F+O+T-2*H, H2+H-2*F
    arms = (D0, D1, F-H2+R-S, F-H2+S-R)
    assert sum(arms, 2*D2+2*D3) == s.zeros(7, 1)
    V, W, Lc = H-O-T, F-H, F-O-T
    assert (W-V, Lc) == (D2, D0+D1+D2)
    # Lines after the first twist, including the source and target of
    # each of the two resolutions of the bounded cocores.
    pairs = [(0*O, Lc), (V, W), (F-O, V+O), (F-T, V+T),
             (F-O-S, F-T-R), (F-O-R, F-T-S)]
    def second_twist(L):
        assert L[3] in (0, 1)
        return L + L[3]*D3
    pairs = [(second_twist(a), second_twist(b)) for a, b in pairs]
    pairs.append((V-Lc, V+D3))
    def deg(v):
        return (v[0], v[1], v[4]+v[5], v[4]+v[6])
    # F2 after the flop meets the old exceptional curve once.
    def strict_F2_degree(line):
        return line[3] + line[4]
    assert all(strict_F2_degree(L) == 0 for L in arms)
    for i, (a, b) in enumerate(pairs):
        a, b = a-S-R, b-S-R
        assert {a[4], b[4]} <= {0, 1}
        for line in (a, b):
            assert strict_F2_degree(line) == (-1 if i == 6 else 0)
        for u, v in zip(deg(a), deg(b)):
            assert {u, v} == {-1, 0}, (i, u, v)
        # Equality in the full Picard group, including the central curve.
        delta = sum((B for B, d in zip(arms, deg(a)) if d == 0), D2+D3)
        assert b-a == delta, i
        assert all(2*int(d == 0)+e-d == 1 for d, e in zip(deg(a), deg(b)))
    assert pairs[1][0]-pairs[-1][0] == Lc
    assert pairs[1][1]-pairs[-1][1] == D2


def check_coordinates():
    q, h, v, z, T, a = s.symbols('q h v z T a')
    D = v**2+h**2/4
    x = s.Rational(1, 2)+s.I*v/h
    assert s.cancel(h**2*x*(1-x)-D) == 0
    # Reduce the bidegree equation modulo xi^2 = D(1-q^2D).
    xi = s.Symbol('xi')
    b = q*D+s.I*xi
    assert s.expand(b*(2*q*D-b)-D-(xi**2-D*(1-q**2*D))) == 0
    # Transition to u'=u/z, xi'=v/z^2.  Substitute z^2 = D.
    m = (1-q**2*D)/D+q**2
    assert s.cancel(m*(1-h**2*m/4)-v**2/D**2) == 0
    # First exceptional conic on t=1. Off the two fixed points,
    # the quotient parameter 1/(y-q) has order one along h=0.
    u, B = s.symbols("u B")
    gamma = u*u+s.Rational(1,4)
    conic = B*B - gamma*(1-q*q*h*h*gamma)
    assert s.expand((xi**2-D*(1-q*q*D)).subs({xi:h*B,v:h*u})-h*h*conic) == 0
    reciprocal = s.I*h*B/(1-q*q*h*h*gamma)
    assert s.cancel(reciprocal * (-s.I*B/(h*gamma))-1-conic/(gamma*(1-q*q*h*h*gamma))) == 0
    assert s.diff(reciprocal,h).subs(h,0) == s.I*B
    assert s.expand(conic.subs(h,0)-(B-u)*(B+u)) == -s.Rational(1,4)
    # C-axis blow-up, alpha-chart and inverse
    t = a*T
    d = h*t/(h*t/2-s.I)
    W = 1+h**2*t**2/4
    B = -(1-d)*a
    C = h**2/(1-d)
    R = h*T/(h*t/2+s.I)
    assert s.cancel(B*R-d) == 0
    assert s.cancel(R**2+T**2*C/W) == 0
    assert s.cancel(4*(1-d)/(2-d)**2-W) == 0
    assert s.cancel(-2*s.I*d/(2-d)-h*t) == 0
    # Square relation on the first Clifford chart
    assert s.expand((1-q**2*z**2)*z**2-(D*(1-q**2*D)).subs(v**2,z**2-h**2/4)) == 0


def check_node_and_probes():
    r, t, u, v = s.symbols("r s u v")
    D = s.Matrix([[-t, v], [r, -u]])
    adj = s.Matrix([[-u, -v], [-r, -t]])
    assert D*adj == adj*D == (t*u-r*v)*s.eye(2)
    assert s.Matrix([[r,t]])*D == s.Matrix([[0,r*v-t*u]])
    assert D.subs({r:0,t:0}).T*s.Matrix([u,v]) == s.zeros(2,1)
    # Rows act on (Euler characteristic, C0, F1, E1, F2, L+, L-).
    c, d, e, h, lp, lm = list(s.eye(6).columnspace())
    def row(degree):
        return s.Matrix([1,*(-degree)]).T
    probes = s.Matrix.vstack(*(row(line) for line in
        [h-c-d, e-c-d, h-e, h-c, h-d, h-c-lp, h-c-lm]))
    assert abs(probes.det()) == 1
    assert probes.inv()[:,1] == s.Matrix([1,0,0,0,1,0,0])
    # With U instead of Lc, the first column is the shifted dualizing sheaf.
    probes[0,:] = row(0*h)
    assert probes.inv()[:,0] == s.Matrix([1,-1,-1,-1,0,0,0])
    # With only U and V possibly nonzero, the multiplicity h of F2
    # equals chi_V independently of chi_U. Only F2 reaches the node
    # with potentially nonzero coefficient (the two arms have zero).
    chi_U, chi_V = s.symbols("chi_U chi_V")
    cycle = probes.inv()*s.Matrix([chi_U,chi_V,0,0,0,0,0])
    assert cycle == s.Matrix([chi_U]+[chi_V-chi_U]*3+[chi_V,0,0])
    # The two charts of the simultaneous contraction.  x=h/z, y=q*z,
    # b=xi/(v*t), z=v/t.  Work away from the zeroes of z for the overlap.
    z, x, y, h, q = s.symbols("z x y h q")
    D = 1+x**2/4
    central = D*(1-y**2*D)
    for V, T in ((z, 1), (1, 1/z)):
        equation = (V**2+h**2*T**2/4)*(T**2-q**2*(V**2+h**2*T**2/4))
        assert s.cancel(equation.subs(h,z*x)/(V*T)**2 - central.subs(y,z*q)) == 0
    assert s.expand((x*y-h*q).subs({h:z*x,y:z*q})) == 0
    assert s.expand((x*y-h*q).subs({x:h/z,q:y/z})) == 0
    assert central.subs({x:0,y:0}) == 1 and central.subs(y,-y) == central
    # Strict bounds, uniform throughout the real deformation.
    assert 8/s.Rational(9,10)**2 < 16 < 6**3/(4*s.Rational(8,5)**2)


def check_outer_labels():
    # Quarter turns in H, S. The output weight fixes a single top term.
    def winding(pair):
        h, t = pair
        assert (t - 2*h) % 4 == 0
        return (t - 2*h) // 4
    short = [(1, 2), (3, 2), (0, 0), (4, 4), (2, 0), (2, 4)]
    for h, t in short:
        seen = set()
        for k in range(61):
            for i in range(k+1):
                pair = (h+4*i, t+4*(k-i))
                sig = sum(pair), winding(pair)
                assert sig not in seen and sig[1] == winding((h,t)) + k-3*i
                seen.add(sig)
            assert len(seen) == (k+1)*(k+2)//2
    for x, y, expected in [((1,2),(3,2),(0,0)), ((3,2),(1,2),(1,0))]:
        hits = [(i,j) for i,j in product(range(2), repeat=2)
                if sum(y)+4*(i+j) <= 2+sum(x)
                and winding(y)-2*i+j == winding((2,0))+winding(x)]
        assert hits == [expected]
    # For each of the six lines take both signs, then quotient by d for a=1.
    for n in range(1,61):
        for a in (0,1):
            m = (1+a)*n
            def char(j, sign):
                # Values on (2,-2) and (a,n-a), in units of 1/(2n).
                return (2*j % (2*n), (a*j+n*sign) % (2*n))
            labels = {(j,b):char(j,b) for j,b in product(range(m),range(2))}
            assert 6*len(set(labels.values())) == 12*n
            for (j,b), val in labels.items():
                if a:
                    assert labels[(j+n)%m,1-b] == val
                assert labels[(j+1)%m,b] == tuple(
                    (x+y)%(2*n) for x,y in zip(val,char(1,0)))
            if n == 2:
                keys = [(j,0) for j in range(m)]
                if not a:
                    keys += [(0,1),(1,1)]
                vals = [labels[key] for key in keys]
                action = [1+vals.index(labels[(j+1)%m,b]) for j,b in keys]
                assert action == ([2,3,4,1] if a else [2,1,4,3])


def check_groups():
    for n in range(1, 61):
        N = 2*n
        # The involution on the double cover swaps the two sphere sheets.
        orbits = {frozenset((j, (j+n) % N)) for j in range(N)}
        assert len(orbits) == n and all(len(orb) == 2 for orb in orbits)
        assert {min(orb) for orb in orbits} == set(range(n))
        for a in (0, 1):
            # q,h weights in Z/(2n), kernel of chi^n epsilon for a=1.
            group = {(r, (n*b-r) % N) for r,b in product(range(N), (0,1))
                     if (r-a*b) % 2 == 0}
            assert len(group) == N
            stabilizer = {(x,y) for x,y in group if (x+y) % N == 0}
            assert stabilizer == {(2*j, (-2*j) % N) for j in range(n)}
            if a:
                for j in range(n):
                    extensions = {k for k in range(N) if 2*(k-j) % N == 0}
                    assert extensions == {j, j+n}
            assert all((2*(r+s)) % N == 0 for r,s in group)
            r = a + ((n-a) % 2)
            axes = {(x, y) for x, y in group if (x == 0) != (y == 0)}
            curves = {(x, y) for x, y in group if x*y and (x+y) % N == 0}
            points = {(x, y) for x, y in group if x*y and (x+y) % N == n}
            assert len(axes) == 2-r
            assert len(curves) == n-1 and len(points) == n-2+r
            assert 4*(len(curves)+len(points)) == 8*n-12+4*r
            dim = 3*len(curves)+4*len(points)
            assert dim == 7*n-11+4*r
            assert ((dim+11)*2) % 7 == r
            assert (dim+11-4*r)//7 == n
            if n == 2:
                assert dim == (3,11)[a]
            # Two generators suffice to test all monomials.
            gens = ((2 % N, -2 % N), (a, (n-a) % N))
            assert {((i*2+j*a)%N,(-i*2+j*(n-a))%N)
                    for i,j in product(range(n), (0,1))} == group
            for i,j in product(range(N), repeat=2):
                inv = all((u*i+v*j) % N == 0 for u,v in gens)
                assert inv == ((i-j) % n == 0 and (j+a*((i-j)//n)) % 2 == 0)
                if a:
                    assert inv == ((i+(n-1)*j) % N == 0)


def check_marked_and_massey():
    A, B, C, k, u, v, b, c, q, r = s.symbols('A B C k u v b c q r')
    z = A, B, C, k, u, v, b, c

    def relations(z):
        A, B, C, k, u, v, b, c = z
        return A*C-A*B-k*C-u*A+c, B*C-A*B-v*(C-u)-b

    def swap12(z):
        A, B, C, k, u, v, b, c = z
        return A, A-B+v-k-u, A-C, k, -v, -u, b+c, -c

    def swap34(z):
        A, B, C, k, u, v, b, c = z
        return k-A, u-C, v-B, k, v, u, b+c-k*u, k*(u+v)-c

    ideal = s.groebner(relations(z), *z)
    fixed = []
    for swap in (swap12, swap34):
        assert all(s.expand(x-y) == 0 for x,y in zip(swap(swap(z)), z))
        assert all(ideal.reduce(s.expand(f))[1] == 0 for f in relations(swap(z)))
        fixed.extend(x-y for x, y in zip(swap(z)[3:], z[3:]))
    assert all(s.expand(x-y) == 0 for x,y in zip(swap12(swap34(z)),swap34(swap12(z))))
    assert list(s.groebner(fixed,k,u,v,b,c)) == [u,v,c]
    p = B*(C-A)
    K = s.Matrix([[A-C,A-B-2*p*q],[C,B]])
    f = A*B-(A-2*p*q)*C
    assert s.expand(K.det()-f) == 0
    assert (K*K.adjugate()-s.eye(2)*f).applyfunc(s.expand).is_zero_matrix
    assert (s.Matrix([[B*C,p]])*K).applyfunc(s.expand) == s.Matrix([[0,s.expand(-B*f)]])
    tensor = s.kronecker_product
    d1, d2 = s.Matrix([[0,q*r**2],[r,0]]), s.Matrix([[0,-v],[u,0]])
    unit = s.eye(4)
    d = tensor(d1, s.eye(2)) + tensor(s.diag(1,-1), d2)
    assert d.extract([2,1],[0,3]) == s.Matrix([[r,v],[u,q*r**2]])
    assert d.extract([0,3],[2,1]) == s.Matrix([[q*r**2,-v],[-u,r]])
    theta = tensor(s.Matrix([[0,-q*r],[1,0]]), s.eye(2))
    H = tensor(s.Matrix([[0,-q],[0,0]]), s.eye(2))
    assert d*d == (q*r**3-u*v)*unit
    assert (d*theta+theta*d).is_zero_matrix
    assert d*H+H*d == theta*theta == -q*r*unit
    assert theta*H+H*theta == -q*unit and (H*H).is_zero_matrix


if __name__ == '__main__':
    check_marked_and_massey()
    check_pairs()
    check_coordinates()
    check_node_and_probes()
    check_groups()
    check_outer_labels()
    print('Four marks, presentation, Massey matrices, outer dimensions, first exceptional divisor, quarter turns through 60, outer labels and lifts, node matrices and probes, bounds, sheets, seven pairs, both arrows, Clifford and flop charts, all character residues for n=1..60 passed.')
