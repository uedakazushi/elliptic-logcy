"""Exact checks for the numerical formulas in both papers. Python 3.10+, SymPy."""
from itertools import permutations, product
from math import gcd
from sympy import discriminant, prod, expand, symbols, series, zeros, Rational, eye, Matrix, ZZ, kronecker_product
from sympy.matrices.normalforms import smith_normal_form
from sympy import I as imaginary_unit, Poly


def chern(d, e):
    # c(TZ) and the projective bundle relations z^(d+1)=n*b*z^d, b^2=0.
    z, n, t, b = symbols('z n t b')
    c = d - 2
    inv = series((1 + e*z*t)**(-c), t, 0, 4).removeO()
    total = expand((1+2*b*t)*(1+(z-n*b)*t)*(1+z*t)**d*inv).coeff(t, 3)
    top = expand(total*(e*z)**c)
    chi = expand(n*top.coeff(z, d+1) + top.coeff(z, d).coeff(b, 1))
    assert expand(chi-2*(12-d)+8*e*n) == 0
    print("d =", d, "chi(Z) =", chi)


def numerical(d, e, n, a, b):
    # The integer counts refer to exact congruences on the two affine charts.
    r = int(a != 0) + int(b != 0)
    k = (n - a - b)//e
    dims = (3, 3, 1) if d == 3 else (4, 2)
    dim = -1
    for j, coeff in enumerate(dims, 1):
        exps = [p for p in range(n*j+1) if (p-j*a) % e == 0]
        assert exps[::-1] == [n*j-q for q in range(n*j+1) if (q-j*b) % e == 0]
        assert len(exps) == 1+j*k+j*a//e+j*b//e
        dim += len(exps)*coeff
    assert dim == (4*n+6-3*r if d == 3 else 4*n+5-2*r)
    chi_y = -8*n + sum(12-d*(e if s else 1) for s in (a, b))
    rank = 4-chi_y
    assert rank == (8*n-14+6*r if d == 3 else 8*n-12+4*r)
    assert 0 <= rank <= 8*n and rank % 2 == 0
    if n == 1:
        print("d =", d, "ends =", (a, b), "iota =", rank, "dimension =", dim)
    return rank


def leg(e, a):
    # Minimal paths of (multiplicity, coefficient) from H to the end.
    if not a:
        return [(0, 1), (1, 0)]
    if (e, a) == (3, 1):
        return [(0, 1), (1, 1), (2, 1), (3, 1)]
    return [(0, 1), (1, 1), (e, a)]


def check_refinements():
    # Refine by inserting sums of neighbouring multiplicities at corners.
    chains = {tuple(m for m, _ in leg(e, s)) for e in (2, 3) for s in range(e)}
    for _ in range(6):
        chains |= {m[:j]+(m[j-1]+m[j],)+m[j:] for m in chains for j in range(1, len(m))}
    for m in chains:
        a = [None]*len(m)
        # Equation (4.1): the penultimate multiplicity matters for M=3.
        a[-1] = next(b for b in range(m[-1]) if (1+m[-2]*b) % m[-1] == 0)
        for j in range(len(m)-1, 0, -1):
            a[j-1], remainder = divmod(1+m[j-1]*a[j], m[j])
            assert not remainder
        assert a[0] == 1 and min(a) >= 0
        for h in (-3, -1, 0, 2):
            b = [x+h*y for x, y in zip(a, m)]
            assert b[-1]//m[-1] == h
            assert all(m[j]*b[j-1]-m[j-1]*b[j] == 1 for j in range(1, len(m)))
        for j in range(1, len(m)-1):
            assert m[j]*(a[j-1]+a[j+1]) == a[j]*(m[j-1]+m[j+1])
    print(len(chains), "boundary chains: integral lift and slope conditions OK")


def check_matrix(e, n, a, b):
    legs = [leg(e, s) for s in (a, b)]
    for subdivision in range(4):
        for chain in legs:
            assert all(m*y-x*p == 1 for (p, y), (m, x) in zip(chain, chain[1:]))
        k = (n-a-b)//e
        diagonal = []
        for path in legs:
            side = []
            for j in range(1, len(path)-1):
                x, y = path[j-1][0]+path[j+1][0], path[j][0]
                assert x % y == 0
                side.append(x//y)
            diagonal.append(side)
        center = k+sum(path[1][1] for path in legs)
        diag = diagonal[0][::-1]+[center]+diagonal[1]
        size = len(diag)
        mat = zeros(size)
        for j in range(size):
            mat[j,j] = diag[j]
            if j:
                mat[j,j-1] = mat[j-1,j] = -1
        assert mat.det() == Rational(n, e)*legs[0][-1][0]*legs[1][-1][0]
        assert abs(mat[:-1,1:].det()) == 1
        # Transport the two circle directions through each intermediate face.
        prev, cur = Matrix([1, 0]), Matrix([0, 1])
        for normal in diag:
            prev, cur = cur, normal*cur-prev
            assert prev.row_join(cur).det() == 1
        assert cur[1] == mat.det()
        side = legs[subdivision % 2]
        j = len(side)//2
        side.insert(j, tuple(x+y for x,y in zip(side[j-1],side[j])))


def quotient_centres():
    # The lattice from the two covers, after dividing out pseudoreflections.
    for n in range(1, 61):
        signatures = set()
        for e in (2, 3):
            for a in range(e):
                b = (n-a) % e
                ga, gb = gcd(e, a), gcd(e, b)
                order = n*e//(ga*gb)
                assert (n-a)//gb * (e//ga) + (a//ga) * (e//gb) == order
                assert gcd((n-a)//gb, e//gb) == gcd(a//ga, e//ga) == 1
                r = int(a != 0) + int(b != 0)
                if a <= b:
                    # At r=1 the number of torsion curves distinguishes d=3,4.
                    sig = order, (1 if e == 3 else 2) if r == 1 else 0
                    assert sig not in signatures
                    signatures.add(sig)
                for ell in range(-12, 13):
                    # The smallest exponent at fixed winding; multiply by (xy)^e.
                    q0 = max(0, -n*ell)
                    q = q0 + (-a*ell-q0) % e
                    p = q+n*ell
                    m = (-a*ell-q)//e
                    assert min(p, q) in range(e)
                    assert (p-q, q+e*m) == (n*ell, -a*ell)
                    assert (p % gb, q % ga) == (0, 0)
                    assert (p % e, q % e) == ((b*ell) % e, (-a*ell) % e)
                    # A winding divisible by e is the AB=H^n subring.
                    if ell % e == 0:
                        assert (p, q) == (n*max(ell, 0), n*max(-ell, 0))
                if (e, n, a) in ((2, 2, 1), (3, 1, 2)):
                    for p, q in product(range(25), repeat=2):
                        lattice = (p-q) % n == 0 and (q+a*((p-q)//n)) % e == 0
                        assert lattice == ((p+q) % order == 0)
                if r == 1:
                    # Redistribute the powers of a unit on each principal open.
                    for weight in (-e, 1):
                        assert len({weight*i % n for i in range(n)}) == n
        assert len(signatures) == (3 if n % 2 else 4)
    print("Quotient lattices, both Veronese examples and fixed-n counts OK (n=1..60)")


def recover_by_finite_length():
    seen, coincidences = {}, []
    for n in range(1, 121):
        if gcd(n, 6) == 1:
            if any(sorted([1 % n, -3 % n]) == sorted([k, (-2*k) % n])
                   for k in range(n) if gcd(k, n) == 1):
                coincidences.append(n)
        for d, e in ((3, 3), (4, 2)):
            for a in range(e):
                b = (n-a) % e
                # Compute the two invariants from the endpoint multiplicities.
                ma, mb = leg(e, a)[-1][0], leg(e, b)[-1][0]
                order, rem = divmod(n*ma*mb, e)
                assert not rem
                dimension = 4+8*n-sum(12-d*m for m in (ma, mb))
                r = (a != 0)+(b != 0)
                pair = order, dimension
                assert seen.setdefault(pair, (n, r)) == (n, r)
    assert coincidences == [1, 5]
    print("Link order and compact image recover n and r (1..120), shared centres at 1,5")


def end_and_period():
    # Classification 10.2. Test the formulas, not the topology.
    links, covers, rings = set(), set(), set()
    for n in range(61):
        for d, e in ((3, 3), (4, 2)):
            if n == 0 and d == 4:
                continue
            q = 6*n//e
            A = Matrix([[0, q], [-q, 0]])
            B = Matrix([[0, 1], [1, -q], [0, 1]])
            b6 = 2*(10-d)+2-B.rank()+2-A.rank()
            assert b6 == (16 if not n else 14 if d == 3 else 12)
            assert smith_normal_form(A, domain=ZZ).applyfunc(abs) == q*eye(2)
            if not n:
                continue
            for a in range(e):
                b = (n-a) % e
                if a > b:
                    continue
                def defect(m):
                    r = sum(m*x % e != 0 for x in (a,b))
                    return 2*(10-d)-2*e*r
                link, cover = (b6, q, defect(1)), (n, defect(1), defect(2))
                assert link not in links and cover not in covers
                links.add(link)
                covers.add(cover)
                # 10.3. Squares include the nonsaturated image at two multiple ends.
                m0, m1 = (e//gcd(e,x) for x in (a,b))
                inertia = tuple(sorted((9-d*m0, 9-d*m1)))
                assert sum(inertia)+2 == defect(1)
                det = Rational(n*m0*m1, e)
                assert det.is_integer
                tau = (gcd(m0,m1)*int(det))**2
                assert (defect(1),tau) != (4,9)  # cone
                assert (inertia,tau) not in rings
                rings.add((inertia,tau))
    assert len(links) == len(covers) == len(rings) == 210

    # Mirror 24.12-13. Representatives with b=0 in the glued lattice.
    n, *v = symbols('n v1:6')
    deg = (3*n-sum(v))/2
    assert expand(deg**2-sum((n-deg-x)**2 for x in v)) == n**2-sum(x*x for x in v)
    I = eye(6)
    Q = I.copy()
    for i in range(1,6):
        Q[i,i] = -1
    u, w = I[:,0]+I[:,1], I[:,0]-I[:,1]
    for i in range(2,6):
        z = 2*I[:,i]
        T = I + (z*u.T-u*z.T+2*u*u.T)*Q
        assert T.T*Q*T == Q and T*u == u
        assert T*z == z+4*u and T*w == w+2*z+4*u
    roots = [I[:,i]+s*I[:,j] for i in range(6) for j in range(i+1,6) for s in (-1,1)]
    assert sum((r*r.T for r in roots), zeros(6)) == 10*I
    assert sum(p[0]==0 for p in permutations(range(6))) == 120
    # Example 24.14 in the subgroup Z*p + Z/4*c.
    x = Matrix([[1, 0], [-1, 2], [-1, 1], [2, 0], [3, 0], [4, 0]])
    z = 2*I[:,2]
    T = I + (z*u.T-u*z.T+2*u*u.T)*Q
    delta = T.T*x - x[[1,0,2,3,4,5],:]
    assert delta[:,0] == zeros(6,1) and all(c%4 == 0 for c in delta[:,1])
    def unoriented(i, shift=0):
        a,b = x[i,0], x[i,1]+shift
        return abs(a), (b if a>0 else -b)%4
    target = {unoriented(i) for i in range(6)}
    assert len(target)==6
    assert unoriented(0,2) == unoriented(1) and unoriented(2,2) not in target
    # 24.15 and 24.17. Local system and odd theta characteristics.
    swap = Matrix([[0,1],[1,0]])
    assert (-swap)**4 * swap**6 == eye(2)
    assert smith_normal_form(swap-eye(2),domain=ZZ).applyfunc(abs) == Matrix.diag(1,0)
    assert abs(Matrix([[1,2],[0,1]]).det()) == 1
    def half(i, a):
        return (sum(a)//2+a[i])%2
    even = [a for a in product(range(2),repeat=6) if sum(a)%2 == 0]
    for i in range(6):
        assert all(half(i,a)==half(i,[1-t for t in a]) for a in even)
        assert {a for a in even if sum(a)==2 and not half(i,a)} == {
            a for a in even if sum(a)==2 and a[i]}
        for a in product(range(4),repeat=6):
            if sum(a)%2 == 0:
                assert half(i,[t%2 for t in a]) == ((2*a[i]**2-sum(t*t for t in a))//2)%2
    print("210 link, ring and double-cover tuples, isometries, roots, special pair, local system and six forms OK")


def trace_exceptions():
    # Mirror 24.18. Common labels for the two marked pencils.
    Q = Matrix.diag(1,-1,-1,-1,-1,-1)
    k = Matrix([[1,-1,-1,2,3,4]])
    m = Matrix([[0,2,1,0,0,0]])
    def swap(a,b):
        P = eye(6)
        P.row_swap(a,b)
        return P
    def reflection(v):
        v = Matrix(v)
        return eye(6)-2*v*v.T*Q/(v.T*Q*v)[0]
    u = Matrix([1,1,0,0,0,0])
    z = Matrix([0,0,2,0,0,0])
    t_inv = eye(6)+(u*z.T-z*u.T+2*u*u.T)*Q
    maps = [
        (swap(0,1)*t_inv,0,1),
        (reflection([1,0,0,-1,-1,1]),1,2),
        (reflection([3,1,-2,-1,-2,1]),2,4),
        (reflection([1,0,0,1,0,-1])*reflection([1,0,0,0,0,0])*swap(3,5),3,5),
    ]
    for g,a,b in maps:
        P = swap(a,b)
        assert g.T*(P*Q*P)*g == Q and abs(g.det())==1
        assert k*g == k and all(n%4 == 0 for n in m*g-m)
        for v in product(range(2),repeat=6):
            if sum(v)%2 == 0:
                assert len({n%2 for n in (g-P)*Matrix(v)}) == 1
    allowed = set()
    for p in permutations(range(6)):
        if p[0]!=1 or {p[3],p[5]}!={3,5}:
            continue
        sizes = []
        for a in range(6):
            n,b = 1,p[a]
            while b!=a:
                n,b = n+1,p[b]
            sizes.append(n)
        if sizes.count(1)<=2 and len(set(sizes)-{1})==1:
            allowed.add(p)
    assert allowed == {(1,0,4,3,2,5), (1,0,2,5,4,3), (1,0,4,5,2,3),
                       (1,2,4,3,0,5), (1,4,0,3,2,5)}
    i,z = imaginary_unit,symbols("z")
    def quotient(a):
        return a+1/a
    B = [quotient(a) for a in (z,-1/z,i/z,z**2,z**3,z**4)]
    det = Matrix([[B[a]*B[b],B[a]+B[b],1] for a,b in ((0,1),(2,4),(3,5))]).det()
    coeff = Poly(expand(-z**9*det),z).all_coeffs()
    assert len(coeff)==19 and coeff[-1]==1 and coeff[:6]==[1,i,-i,-1,2+i,-3-i]
    power = [0]
    for j in range(1,6):
        power.append(expand(-j*coeff[j]-sum(coeff[h]*power[j-h] for h in range(1,j))))
    assert power[5] == 24*i
    print("Trace exceptions: four integral maps, five permutations, degree 18 and fifth power sum OK")


def count_exceptions():
    # Verify x(3p) by the line through p and 2p in characteristic zero.
    x,t = symbols("x t")
    f = x*(x**2+t*x+1)
    d,h = (x**2-1)**2,4*f
    den = x*h-d
    num = (3*x**2+2*t*x+1)*den-4*f*h
    phi = x*(x**4-6*x**2-4*t*x-3)**2
    assert expand(num**2-((t+x)*h+d)*den**2-h*phi)==0
    # Homogeneous coordinates, specialized at s=3 modulo 11.
    x = Poly(symbols('x'),symbols('x'),modulus=11)
    one = x**0
    s,t = 3,7
    cubic = x*(x**2+t*x+1)
    d,h = (x*x-1)**2,4*cubic
    b = [(x,one),(one,x),None,(d,h),
         (x*(x**4-6*x**2-4*t*x-3)**2,(x*h-d)**2),
         ((d**2-h**2)**2,4*d*h*(d**2+t*d*h+h**2))]
    def norm(expr):
        # split into coefficients of the two homogeneous coordinates at label 2
        b[2] = (one,0*x)
        L = expr()
        b[2] = (0*x,one)
        M = expr()
        b[2] = None
        a = x**2+2*(t+1)*x+1
        return (L*(x-1))**2 + 2*L*M*a + (M*(x-1))**2
    def row(i,j):
        u,v = b[i]
        w,z = b[j]
        return u*w,u*z+w*v,v*z
    def F():
        a,e,f = row(0,1)
        r,w,v = row(2,4)
        j,k,l = row(3,5)
        return a*(w*l-k*v)-e*(r*l-j*v)+f*(r*k-j*w)
    G=norm(F).exquo(d-h)
    assert G.degree() == 58 and G.is_irreducible
    # Frobenius criterion, with the two prime divisors of 58.
    power = x
    for j in range(1,59):
        square = power**2 % G
        fourth = square**2 % G
        power = (((fourth**2 % G)*square % G)*power) % G
        if j in (2,29):
            assert (power-x).gcd(G).degree()==0
    assert power == x
    def bracket(i,j):
        return b[i][0]*b[j][1]-b[i][1]*b[j][0]
    def H(i,j,k,l):
        return bracket(i,k)*bracket(j,l)+bracket(i,l)*bracket(j,k)
    C = (bracket(1,3)*bracket(0,5))**2+(bracket(0,3)*bracket(1,5))**2
    A = H(0,1,3,5)
    B = norm(lambda:H(0,1,2,4))
    assert (A.degree(),B.degree(),C.degree())==(21,24,42)
    assert A.gcd(norm(lambda:H(2,4,3,5))).degree()==0
    assert B.gcd(norm(lambda:H(3,5,2,4))).degree()==0
    for i,j in [(0,1),(1,0)]:
        assert C.gcd(H(i,4,3,5)).gcd(norm(lambda:H(j,2,3,5))).degree()==0
    print("Mod 11, s=3: degree 58 irreducible, all four other gcds constant")


def veronese():
    # Check the weights as linear functions of k for all relevant exponents.
    # A standard monomial involves a single vertex or two neighbors.
    # A total exponent >= 6 has weight >= 6k, above all three targets.
    basis = [p for p in product(range(6), repeat=4)
             if sum(p) < 6 and not (p[0]*p[2] or p[1]*p[3] or p[0]*p[3])]
    winding = (3, 1, -1, -3)
    for w, limit, expected in [
        (2, (4, -1), {(0,2,0,0)}), (-2, (4, -1), {(0,0,2,0)}),
        (0, (6, -2), {(0,i,i,0) for i in range(3)})]:
        out = set()
        for p in basis:
            if sum(x*y for x,y in zip(p,winding)) != w:
                continue
            slope = 3*(p[0]+p[3])+p[1]+p[2]-limit[0]
            offset = -p[0]-p[3]-limit[1]
            assert ((slope, offset) < (0,0)) == (slope*2+offset < 0)
            if (slope, offset) < (0,0):
                out.add(p)
        assert out == expected
    for ell in range(1, 24):
        image = [(3-i)*(ell-j)+(2-i)*j for i in range(3) for j in range(ell)]
        assert sorted(image+[0]) == list(range(3*ell+1))
    print("Veronese relations: weight bounds and standard monomials OK")


def mixed():
    # Representatives (u,v,0) of Q. In units of chi the parameter m has weight 1.
    # Count invariant monomials on each possible chart m=h*z.
    for j in range(3):
        for degree in range(25):
            count = sum(((1-j)*i+j*(degree-i)) % 3 == 0
                        for i in range(degree+1))
            assert count == ((degree+1 if degree % 3 == 0 else 0)
                             if j == 2 else degree//3+1)
    orbits = []
    for u, v in product(range(3), repeat=2):
        if u == v == 0:
            continue
        weights = [u, v, 0]
        delta = (u+v) % 3
        if delta == 0:
            assert len(set(weights)) == 3
            continue
        # A repeated eigenvalue cuts out three points of the Fermat curve.
        repeated, = [i for i in set(weights) if weights.count(i) == 2]
        single, = [i for i in weights if i != repeated]
        tangent = [(single-repeated) % 3, delta, delta]
        assert all(tangent) and sum(tangent) % 3 == 0
        orbits.append(weights.index(single))
    assert sorted(orbits) == [0,0,1,1,2,2]
    # u=q^3, y=q^(lambda/2)*Y. Write q^lambda as w^2.
    w, x, a = symbols("w x a")
    assert expand((w*x)**3-3*w**2*a**2*w*x-w**3*(x**3-3*a**2*x)) == 0
    # Highest weight of a^(l-i)*b^(3i) is strictly increasing with i.
    for ell in range(1, 25):
        for k in (2, 5, 100):
            assert [(ell-i)*(3*k-1)+3*i*k for i in range(ell+1)] == [
                ell*(3*k-1)+i for i in range(ell+1)]
    print("Mixed chart, six twisted sectors, scaling and weight test OK")


def compare_models():
    # Monomial map of HKLV (A.12) on the chart x5=1.  The character
    # sublattice generated by all nine monomials has cyclic cokernel of order 3.
    cols = Matrix([[3,0,0,0], [0,3,0,0], [0,0,3,0], [0,0,0,3],
                   [1,1,1,0], [1,0,0,1], [0,1,0,1], [0,0,1,1], [0,0,0,0]]).T
    assert smith_normal_form(cols, domain=ZZ) == Matrix.diag(1,1,1,3).row_join(zeros(4,5))
    assert all(n % 3 == 0 for n in cols.T * Matrix([-1,-1,-1,1]))
    # HKLV (A.14), patch Y5=1.  Column order as in cols above.
    rel = Matrix([[1,1,1,0,-3,0,0,0,0], [1,0,0,1,0,-3,0,0,1],
                  [0,1,0,1,0,0,-3,0,1], [0,0,1,1,0,0,0,-3,1]])
    sat = Matrix([[0,0,0,1,1,-1,-1,-1,1]])
    assert cols*rel.T == zeros(4,4) and cols*sat.T == zeros(4,1)
    assert 3*sat == Matrix([[-1,1,1,1]])*rel
    for mat,last in ((rel,3),(rel[1:,:].col_join(sat),1)):
        assert [abs(v) for v in smith_normal_form(mat,domain=ZZ).diagonal()] == [1,1,1,last]
    x, y, w, q, c, a, b, l, m, n = symbols('x y w q c a b l m n')
    def eq(x,y,w,t):
        return x**3+y**3+w**3+c*x*y*w+t*(l*x+m*y+n*w)+a*t+b*t**2
    assert expand(eq(q*x,q*y,q*w,q**3)-q**3*(
        x**3+y**3+w**3+c*x*y*w+q*(l*x+m*y+n*w)+a+b*q**3)) == 0
    # The two presentations: Laurent pants cover and the formal transpose.
    assert smith_normal_form(Matrix([[3,0,0,-1], [0,3,0,-1], [0,0,3,-1],
                                     [0,0,0,1]]), domain=ZZ) == Matrix.diag(1,3,3,3)
    A = Matrix([[3,0,0,2], [0,3,0,2], [0,0,3,2], [0,0,0,1]])
    assert A.det() == 27 and A*Matrix([-1,-1,-1,3]) == Matrix([3]*4)
    for i,j,k in product(range(3), repeat=3):
        r = (i+j+k) % 3
        assert all(t % 3 == 0 for t in A.T*Matrix([i,j,k,r]))
        assert (i+j+k+2*r) % 3 == 0
    # Sakamoto, Cor. 3. Simultaneous sign does not affect Smith forms.
    H = Matrix([[1,0],[-1,1]])
    V = kronecker_product(H,H,H)
    T = -V.T.inv()*V
    assert T**3 == eye(8)
    B = (V+V.T) * (T.inv()-T)
    assert B == V*(eye(8)-T)**2 == (eye(8)-T).T*(V-V.T)*(eye(8)-T)
    assert smith_normal_form(B, domain=ZZ) == Matrix.diag(1,1,3,3,3,3,0,0)
    assert smith_normal_form(V-V.T, domain=ZZ) == Matrix.diag(1,1,1,1,1,1,2,2)
    # Gysin and HKR dimension polynomials, d=rank of Kodaira-Spencer.
    s = symbols("s")
    for d in (0,1):
        ans = expand((1+s)*(1+(3-d)*(s+s**2)+s**3))
        assert ans == expand((1+s)*(1+2*s+2*s**2+s**3) if d else (1+s)**4)
    print("Local mirror, monomial lattices, Seifert matrices and generic rank polynomials OK")


def handle_and_cuts():
    # Contact form 2 z.dw + w.dz on the rounded exit, dV = d(g-f).
    # f', g' are separate variables. Check the identities before judging signs.
    z = symbols("z0:3")
    w = symbols("w0:3")
    fp, gp = symbols("fp gp")
    dz = [2*fp*x for x in w]
    dw = [2*gp*x for x in z]
    time_derivative = sum(z[i]*dw[i]+w[i]*dz[i] for i in range(3))
    alpha = sum(2*z[i]*dw[i]+w[i]*dz[i] for i in range(3))
    assert expand(time_derivative - 2*sum(gp*x*x for x in z)
                  - 2*sum(fp*x*x for x in w)) == 0
    assert expand(alpha-time_derivative-2*sum(gp*x*x for x in z)) == 0
    for i, j in permutations(range(3), 2):
        assert expand(dw[i]*z[j] + w[i]*dz[j] - dw[j]*z[i] - w[j]*dz[i]) == 0
    # Keating Figure 10, clockwise. u,v delimit the outer detour.
    order = 'u r1 q1 p1 v r2 r3 q2 q3 p2 p3 e1 e2 e3'.split()
    labels = set(order) - {'u', 'v'}
    tests = {label: [] for label in labels}
    for arm in 'rqp':
        for i in (1, 2):
            pair = (arm+str(i), arm+str(i+1))
            for end in pair:
                tests[end].append(pair)
    detour = set(order[order.index('u')+1:order.index('v')])
    assert detour == {'r1', 'q1', 'p1'}
    for i in (1, 2):
        a, b = 'e'+str(i), 'e'+str(i+1)
        # Chords from a to v and from u to b do not alternate.
        assert order.index('u') < order.index('v') < order.index(a) < order.index(b)
        assert not detour.intersection({a, b})
        for end in (a, b):
            tests[end].append((a, b))
    assert len(tests) == 12 and all(tests.values())
    assert sorted(map(len, tests.values())) == [1]*8 + [2]*4
    print("Handle identities and incidence of eight arcs at twelve cuts OK")


def marked_fibre():
    # Order: two central objects, then the near and far object of each arm.
    # Directed Euler form on the stacky line and symmetric form after i_*.
    upper = zeros(8)
    for i in range(8):
        upper[i, i] = 1
    upper[0, 1] = 2
    for i in range(2, 8, 2):
        upper[0, i] = upper[1, i] = upper[i, i+1] = 1
    gram = upper + upper.T
    identity = eye(8)
    monodromy = identity
    for i in range(8):
        monodromy = monodromy * (identity - identity[:, i] * gram[i, :])
    # Serre = tensor by the restricted normal line, followed by [1].
    assert monodromy == -upper.inv() * upper.T
    assert monodromy**3 == identity and monodromy != monodromy.inv()
    assert gram.rank() == 6 and (monodromy-identity).rank() == 6
    assert monodromy.T * gram * monodromy == gram
    # Ordered right mutations, with the fibre convention for the dual basis.
    dual = identity.copy()
    for j in range(8):
        for l in range(j+1, 8):
            dual[l, j] -= (dual[:, j].T * upper[:, l])[0]
    assert dual.T * upper == identity
    # Integral Euler form supported at h=z=0. Use both a unimodular
    # congruence and Smith normal form (which alone forgets the pairing).
    pairing = upper * (identity - monodromy.inv())**2
    u, v, a, b, c, d, e, f = (identity[:, j] for j in range(8))
    p, q, r = b-2*a, d-2*c, f-2*e
    change = Matrix.hstack(u, a, c-a, q, e-a, r, v-u, 3*u+p+q+r)
    assert abs(change.det()) == 1
    assert gram * (monodromy-monodromy.inv()) == pairing
    assert (identity-monodromy.inv()) * (monodromy.inv()-monodromy) == (identity-monodromy)**2
    normal = zeros(8)
    for j, entry in enumerate([1, 3, 3]):
        normal[2*j, 2*j+1] = entry
        normal[2*j+1, 2*j] = -entry
    assert change.T * pairing * change == normal
    assert smith_normal_form(pairing, domain=ZZ) == Matrix.diag(1,1,3,3,3,3,0,0)
    # Degree differences on the three double curves of the boundary.
    edges = Matrix([[3,1,0,0], [0,-1,1,0], [0,0,-1,3]])
    assert smith_normal_form(edges, domain=ZZ) == Matrix.diag(1,1,3).row_join(zeros(3,1))
    print("Dual basis, boundary torsion and integral alternating blocks 1,3,3 OK")
    # Local McKay: functions x,y have weights -1,1. Compare changes
    # of cluster bases in the order 1, x, x^2 of characters.
    charts = [(0, -1, -2), (0, -1, 1), (0, 2, 1)]
    for j, (left, right) in enumerate(zip(charts, charts[1:]), 1):
        changed, = [k for k in range(3) if left[k] != right[k]]
        assert (left[changed] % 3) == (right[changed] % 3) == j
        assert (1-j) % 3 == (0, 2)[j-1]  # dual and tensor by N^{-1}
    # The forbidden defect picks precisely the three reverse orders.
    for a, b, c in permutations(range(3)):
        defect = 2 * (int(a > b) + int(b > c) - int(a > c))
        assert defect == (0 if (b-a) % 3 == 1 else 2)
    print("Marked fibre: arm characters, cyclic order, rank 6 and cubic rotation OK")


if __name__ == '__main__':
    check_refinements()
    quotient_centres()
    recover_by_finite_length()
    end_and_period()
    trace_exceptions()
    count_exceptions()
    # A diagonal pencil, fixed smooth infinity section and smooth fibre at t=0.
    x, t = symbols("x t")
    delta = discriminant(prod(x-a for a in range(1, 5)) * (x-5-t), x)
    assert delta.as_poly(t).degree() == 8 and delta.subs(t, 0) != 0
    for d, e in [(3,3), (4,2)]:
        chern(d,e)
        for n in range(1, 61):
            seen = set()
            for a in range(e):
                b = (n-a) % e
                if b < a:
                    continue
                rank = numerical(d,e,n,a,b)
                assert rank not in seen
                seen.add(rank)
                if n <= 12:
                    check_matrix(e,n,a,b)
    veronese()
    mixed()
    marked_fibre()
    handle_and_cuts()
    compare_models()
    print("All checks passed.")
