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


def check_smoothing():
    h, q, v, t, x, y, b, w, l, u, z = s.symbols("h q v t X Y B W l u z")
    c = 1-l**2/4
    first = x*y-l*w**2-u*b*w
    second = b**2+y**2-c*x**2/4-(1-l**2/2)*w**2
    central = {x:h*t**2, y:q*v**2, w:v*t, l:h*q, u:0}
    g = v**2+h**2*t**2/4
    assert s.expand(first.subs(central)) == 0
    assert s.expand(second.subs(central)-b**2+g*(t**2-q**2*g)) == 0
    S, T, V = s.symbols('S T V')
    f = (x*y-l)**2/S+y**2-c*x**2/4-1+l**2/2
    crit = l*x/(x**2+S)
    slope = 1/(x**2+S)+x**2/16+s.Rational(1, 2)
    assert s.cancel(s.diff(f, y).subs(y,crit)) == 0
    assert s.cancel(f.subs(y,crit)+1+x**2/4-l**2*slope) == 0
    assert s.cancel(slope.subs(x**2,-4)-S/(4*(S-4))) == 0
    assert s.expand(f.subs({l:0,S:4})-(x**2+4)*(y**2-1)/4) == 0
    for x0,y0 in product((2*s.I,-2*s.I),(1,-1)):
        node = f.subs({l:q*h,S:4,x:x+x0,y:y+y0})
        tangent = s.Poly(s.expand(node), x,y,h,q)
        assert all(sum(m) >= 2 for m in tangent.monoms())
        assert s.hessian(node,(x,y,h,q)).subs({x:0,y:0,h:0,q:0}).det() != 0
    # Linear coefficient of DL = f I at the two nodes.
    P, Q = (s.Matrix(2, 2, s.symbols(a + '0:4')) for a in ('P','Q'))
    units = [s.eye(4).col(i).reshape(2, 2) for i in range(4)]
    linear = s.Matrix([e for U in units for e in U*Q-P*U.adjugate()])
    assert linear.jacobian(list(P)+list(Q)).rank() == 8
    # Determinant of the pencil, invariant I and binary discriminant.
    pencil = s.hessian(second+z*first, (x,y,b,w))/2
    quartic = (z**2+c)*(u**2*z**2+4*l*z+4-2*l**2)
    assert s.expand(16*pencil.det()-quartic) == 0
    R = (4-2*T-S*(1-T/4))**2+16*T*(1-T/4)
    L = 8*(T-4)*((S+2)*T-2*S)
    a0,a1,a2,a3,a4 = s.Poly(quartic,z).all_coeffs()
    def normalize(p):
        return s.expand(p).subs({l**2:T,u**2:S})
    assert s.expand(normalize(12*a0*a4-3*a1*a3+a2**2)-R-L) == 0
    assert s.expand(normalize(s.discriminant(quartic,z))-L*R**2) == 0
    U = L/R
    assert s.expand(R.subs(T,4)) == 16
    assert s.cancel(s.diff(U,T).subs(T,4)-S-4) == 0
    assert s.cancel(U.subs(T,0)-64*S/(S-4)**2) == 0
    assert s.expand(R.subs(S,0)-16) == s.expand(R.subs(S,4)-T*(16-3*T)) == 0
    assert s.cancel(s.diff(U,T).subs(T,0)+16*(S+4)*(S**2+16)/(S-4)**4) == 0
    J = (1+U)**3/U
    assert s.series(J.subs(S,4),T,0,0).removeO() == 256/T**2-368/T
    assert s.series(J.subs(S,-4),T,0,4).removeO() == (
        s.Rational(27,4)-81*T**2/256-81*T**3/512)
    assert s.expand(S*(V-4)**2-V*(S-4)**2-(S-V)*(16-S*V)) == 0
    assert s.cancel((2*S/(S+2)*2*V/(V+2)-16).subs(V,16/S)
                    +16*(S+4)**2/((S+2)*(S+8))) == 0


def check_four_nodes():
    x,y,h,q,t,u,v,l,z,d = s.symbols('x y h q t u v l z d')
    f = (x*x+4)*(y*y-1)/4-u-v*x-l*x*y/2+l**2*(x*x+12)/16
    numer = x**4+12*x**2+48
    g = numer/(16*(x**2+4))
    assert s.cancel(f.subs(y,l*x/(x**2+4))+1+x**2/4+u+v*x-l**2*g) == 0
    assert s.gcd(numer,(x**2+4)*s.diff(numer,x)) == 1
    assert s.expand(f.subs({x:-2*v,l:0,y:0,u:v**2-1})) == 0
    for rho in (2*s.I,-2*s.I):
        Y = (x+rho)*(y*y-1)/4-v
        Q = q*(x*y/2-q*h*(x*x+12)/16)
        assert s.expand(f.subs(l,q*h)-(x-rho)*Y+h*Q+u+rho*v) == 0
        assert s.simplify(Y.subs({x:rho,y**2:1+2*v/rho})) == 0
        assert s.expand((v**2-1+rho*v)-(v+rho/2)**2) == 0
        # Saturated closure in P^3, with l=hq=0 and W=t.
        assert s.expand((rho*y/2)**2+y**2-(rho*t)**2/4
                        -(1-rho*v)*t*t-v*rho*t*t) == 0
        for sign in (1,-1):
            jac = s.Matrix([x-rho,Y,h,Q]).jacobian([x,y,h,q])
            assert jac.det().subs({x:rho,y:sign,q:0,h:0}) != 0
    assert s.Matrix([[1,2*s.I],[1,-2*s.I]]).det() != 0
    # Cech obstruction for a degree d line on the punctured formal node.
    # On the special fibre xy=hq. In the first non-trivial layer xy=hq+z.
    assert s.cancel(s.diff((h*q/(h*q+z))**d,z).subs(z,0)+d/(h*q)) == 0
    assert s.cancel((-d/(x*y)+d/(h*q))/(x*y-h*q)-d/(x*h*q*y)) == 0
    # In contrast, a pair of opposite syzygies can deform together.
    D = s.Matrix([[x,h],[q,y]])
    E = D.adjugate()
    B = t*s.eye(2)
    U = D.row_join(B).col_join(B.row_join(E))
    V = E.row_join(-B).col_join((-B).row_join(D))
    assert U*V == V*U == (x*y-h*q-t**2)*s.eye(4)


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
            smooth = 2*len(curves)+4*len(points)
            assert smooth == 6*n-10+4*r and smooth+n-1 == dim
            assert (-(smooth+10)//2) % 3 == r
            assert (smooth+10-4*r)//6 == n
            if n == 2:
                assert dim == (3,11)[a] and smooth == (2,10)[a]
            # Two generators suffice to test all monomials.
            gens = ((2 % N, -2 % N), (a, (n-a) % N))
            assert {((i*2+j*a)%N,(-i*2+j*(n-a))%N)
                    for i,j in product(range(n), (0,1))} == group
            eq = sum(y == 0 for x,y in group)
            eh = sum(x == 0 for x,y in group)
            assert (2//eq,2//eh).count(2) == r
            assert ({(y,x) for x,y in group} == group) == (n % 2 == 0)
            valuations = set()
            for i,j in product(range(N), repeat=2):
                inv = all((u*i+v*j) % N == 0 for u,v in gens)
                if inv:
                    assert i % eq == j % eh == 0
                    valuations.add((i//eq,j//eh))
                assert inv == ((i-j) % n == 0 and (j+a*((i-j)//n)) % 2 == 0)
                if a:
                    assert inv == ((i+(n-1)*j) % N == 0)
            index, rem = divmod((N//eq)*(N//eh),len(valuations))
            assert not rem and eq*eh*index == 2*n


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


def check_nonprojective_and_transport():
    x,y,t,u,v,r,w,e = s.symbols('x y t u v r w e')
    a,b = -3,t+2
    delta = -16*(4*a**3+27*b**2)
    assert s.expand(delta+432*t*(t+4)) == 0
    j = s.cancel(-1728*64*a**3/delta)
    assert s.cancel(j+6912/(t*(t+4))) == 0
    assert s.cancel(t*j.diff(t)-13824*(t+2)/(t*(t+4)**2)) == 0
    assert s.cancel(j.subs(t,(1+e)*t).diff(e).subs(e,0)-t*j.diff(t)) == 0
    assert s.expand(y**2-(x-1)**2*(x+2)-t-(y**2-x**3-a*x-b)) == 0
    assert s.expand(u*v-r*w-((u-r)*v-r*(w-v))) == 0
    assert s.expand(((1-e)*(1+e)-1)*u*v + e**2*u*v) == 0
    # Points over the fibre product of two dual-number rings.
    coeffs = s.Matrix([[1,2*s.I],[1,-2*s.I]])
    uv = s.Matrix([[-2*s.I,2*s.I],[1,1]])
    assert coeffs*uv == s.Matrix([[0,4*s.I],[-4*s.I,0]])
    # Consecutive monomial relations for O(d) on the exceptional line.
    for d in range(1,10):
        relations = s.zeros(d,d-1)
        for k in range(d-1):
            relations[k,k],relations[k+1,k] = -v,u
        for k in range(d):
            minor = relations.copy()
            minor.row_del(k)
            assert s.expand((-1)**k*minor.det()-u**(d-k-1)*v**k) == 0


def check_plane_powers():
    """Bidegree (m,m) in the completed node, truncating by total degree."""
    # Store the exponents of a,c. The exponents of b,e are then forced.
    def piece(m):
        return set(product(range(m+1), repeat=2))

    def multiply(left, right):
        return {(a+c,b+d) for a,b in left for c,d in right}

    ip, jp = {(0,0)}, {(0,0)}
    I, J = {(1,1),(1,0)}, {(1,1),(0,1)}
    assert multiply(I,J) == multiply({(1,1)},piece(1))
    for d in range(1,13):
        ip, jp = multiply(ip,I), multiply(jp,J)
        assert len(ip) == len(jp) == d+1
        for m in range(d,17):
            assert multiply(ip,piece(m-d)) == {(i,j) for i,j in piece(m) if i>=d}
            assert multiply(jp,piece(m-d)) == {(i,j) for i,j in piece(m) if j>=d}


def check_stabilizer_and_hesse():
    # Degrees of the two maps in the syzygy of (x,h), repeated with a twist.
    for m in range(1,61):
        weights = ((1,1),(2,1),(2,2))
        for k in range(m):
            for j,mat in enumerate(( ((1,0),(1,0)), ((0,0),(1,1)) )):
                for i,l in product(range(2), repeat=2):
                    assert (weights[j][i]+k+mat[i][l]-weights[j+1][l]-k)%m == 0
            assert tuple((w+k)%m for w in weights[2]) == tuple((w+k+1)%m for w in weights[0])
        # For even shift cycles there are two possible choices of alternating vertices.
        cycle = set(range(2*m))
        for parity in (0,1):
            half = {(2*i+parity)%(2*m) for i in range(m)}
            assert {(x+1)%(2*m) for x in half} == cycle-half
            assert {(x+2)%(2*m) for x in half} == half

    # Node chart: ab=c^3 and c=t(1+a+b); a-chart and c-chart of the blowup.
    a,b,c,w,r,z,x,y,u,v = s.symbols('a b c w r z x y u v')
    assert s.expand((a*b-c**3).subs({b:a**2*w**3,c:a*w})) == 0
    assert s.expand((a*b-c**3).subs({a:c*r,b:c*z}) - c**2*(r*z-c)) == 0
    t = z/(1+z+z**2)
    assert s.cancel((a*w/(1+a+a**2*w**3)).subs({w:1,a:z})-t) == 0
    assert s.cancel(t.diff(z)-(1-z**2)/(1+z+z**2)**2) == 0
    assert s.hessian(u*v-x*y*(1+u**3+v**3),(u,v,x,y)).subs({u:0,v:0,x:0,y:0}).det()==1
    # Three invariant variations evaluated at the coordinate vertices.
    coords = s.symbols('U V W')
    vertices = [dict(zip(coords,row)) for row in s.eye(3).tolist()]
    assert s.Matrix([[(var**3).subs(p) for var in coords] for p in vertices]) == s.eye(3)
    assert all((3*k)%3==0 for k in (0,1,-1))
    # The three consecutive groups of three edges and all powers of the rotation.
    blocks = [set(range(3*i,3*i+3)) for i in range(3)]
    for k in range(9):
        for mask in range(1,7):
            chosen = set.union(*(block for j,block in enumerate(blocks) if mask & (1<<j)))
            image = {(j+k)%9 for j in chosen}
            counts = sorted(len(B & image) for B in blocks)
            assert all(n in (0,3) for n in counts) == (k%3==0)
            if k%3:
                assert counts == ([0,1,2] if len(chosen)==3 else [1,2,3])
    # Invariant residues on the I4 fibre: oriented flow is constant and changes
    # sign under the involution fixing both vertical components.
    incidence = s.Matrix(4,4,lambda i,j: int(i==j)-int(i==(j+1)%4))
    assert incidence.rank()==3 and incidence.nullspace()==[s.ones(4,1)]
    assert incidence.col_join(s.Matrix([[1,1,0,0]])).rank()==4


if __name__ == '__main__':
    check_stabilizer_and_hesse()
    check_plane_powers()
    check_nonprojective_and_transport()
    check_marked_and_massey()
    check_pairs()
    check_coordinates()
    check_node_and_probes()
    check_smoothing()
    check_four_nodes()
    check_groups()
    check_outer_labels()
    print('Four marks, presentation, Massey matrices, outer and smooth dimensions, two quadrics, nodal obstruction, j-invariant, axis valuations, four-node strata, fibre product, elliptic deformation, consecutive minors, Segre plane powers, stabilizer cycles, Hesse charts and rotations, I4 residues, Cech class, paired syzygies, center symmetries, first exceptional divisor, quarter turns through 60, outer labels and lifts, node matrices and probes, bounds, sheets, seven pairs, both arrows, Clifford and flop charts, all character residues for n=1..60 passed.')
