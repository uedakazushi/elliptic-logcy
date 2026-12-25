"""Arithmetic checks for the Fermat model in elliptic-logcy-mirror.tex. Python 3 and SymPy only."""
from itertools import combinations, product
from sympy import Matrix, ZZ, eye, zeros, kronecker_product as tensor, symbols, cancel
from sympy.matrices.normalforms import hermite_normal_form as hnf, smith_normal_decomp

# Z[zeta]^tensor 3 on the integral Pham basis. Last coordinate varies fastest.
I = eye(2)
g = Matrix([[0, -1], [1, -1]])
G = [tensor(*(g if i == j else I for j in range(3))) for i in range(3)]
T = G[0]*G[1]*G[2]
eval_map = Matrix.hstack(*[(g**sum(b))[:, 0] for b in product(range(2), repeat=3)])
assert hnf(eval_map) == I
for a, b in [(1, 1), (0, 2), (2, 0), (1, 2)]:
    w = G[0]**a*G[1]**b*G[2]**(-a-b)
    diag_w, left, right = smith_normal_decomp(w-eye(8), domain=ZZ)
    assert abs(left.det()) == abs(right.det()) == 1
    assert left*(w-eye(8))*right == diag_w
    N = right[:,diag_w.rank():]
    assert w*N == N
    assert abs(hnf(eval_map*N).det()) == (9 if w == T else 3)
print("Pham lattice: full evaluation is onto, diagonal index 9, other lines index 3.")

# Exterior complexes. Basis order x,y,alpha,beta vs P,Z,V,M.
h,z = symbols("h z", nonzero=True)
u,v = h**3,z
def basis(i):
    return list(combinations(range(4), i))

def differential(i, p, q):
    d = zeros(len(basis(i+1)), len(basis(i)))
    for col, w in enumerate(basis(i)):
        for j, k in enumerate(w):
            if k > 1 or any(a >= 2 for a in w):
                continue
            # Move the even pair (2,3) past all remaining symbols.
            out = tuple(a for a in w if a != k) + (2,3)
            d[basis(i+1).index(out), col] += (-1)**j * (p,q)[k]
    return d

def diag(i, coeff):
    m = eye(len(basis(i)))
    for j, w in enumerate(basis(i)):
        for k in w:
            m[j,j] *= coeff[k]
    return m

def mono(i, *terms):
    a = zeros(len(basis(i)), 1)
    for c, w in terms:
        a[basis(i).index(tuple(int(x) for x in w))] += c
    return a

# (A-side basis, B-side image), coefficients include the scalar in (13.4), label eq:dict.
pairs = [[(mono(0,(1,"")),mono(0,(1,"")))],
         [(mono(1,(1,"1"),(-3,"0")),mono(1,(-3*h,"0"),(3*z,"1")))],
         [],[],[]]
for i in "23":
    for j, a, w, b in [(1,u*v,i,h**2),(2,u,"1"+i,3*h**2),
                       (2,v,"0"+i,1),(3,1,"01"+i,3)]:
        pairs[j].append((mono(j,(a,w)),mono(j,(b,w))))
pairs[3].append((mono(3,(u*v,"023")),mono(3,(h,"123"))))
pairs[4].append((mono(4,(u*v,"0123")),mono(4,(3*h**2,"0123"))))
for j in range(5):
    da = differential(j,3,9)
    db = differential(j,-z,-h)
    change = diag(j,(h,3*z,1/(h*z),1/(h*z)))
    assert (db*change + (h*z)**3/3*diag(j+1,(h,3*z,1/(h*z),1/(h*z)))*da).applyfunc(cancel).is_zero_matrix
    boundaries = differential(j-1,-z,-h) if j else zeros(1,0)
    cols = []
    for source,target in pairs[j]:
        assert (da*source).is_zero_matrix and (db*target).is_zero_matrix
        assert boundaries.row_join(change*source-target).rank() == boundaries.rank()
        cols.append(target)
    assert boundaries.row_join(Matrix.hstack(*cols)).rank() == len(basis(j))-db.rank()
    assert len(cols) == len(basis(j))-db.rank()-boundaries.rank()
print("Exterior change, boundaries and free bases of ranks 1,3,4,3,1 verified.")

# Columns are cycles. Compare the Chern shear and the I_3 pullback.
normal = Matrix([[1, 0, 3], [0, 1, 9], [0, 0, 1]])
dual = eye(3)
dual[2, 0], dual[2, 1] = [-3*j for j in (1, 3)]
assert normal.T*dual == eye(3)
assert normal*Matrix([1, 3, 0]) == Matrix([1, 3, 0])
assert Matrix([[-3, 1, 0]])*(normal-eye(3)) == zeros(1, 3)
print("Dual shears and zero-winding normal cycle verified.")

# The I_3 period. Work in delta=-1/s and use j(Q)=Q**(-1)+O(1).
from sympy import diff, series, exp, pi, Rational
t = symbols("t")
b2,b4,b6 = 4,16*t,64*t*t
b8 = (b2*b6-b4*b4)/4
disc = -b2*b2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
assert (disc-4096*t**3*(1-27*t)).expand()==0
j = (b2**2-24*b4)**3/disc
assert series((1/j)/(t*exp(6*t))**3,t,0,2).removeO()==1+27*t
print("Weierstrass discriminant and the corrected first Fourier coefficient verified.")

# The shear for the normalized action and volume periods, both base maps.
J1,J2,T,U1,U2,Z,Lam=symbols("J1 J2 T U1 U2 Z Lam",nonzero=True)
D=Matrix([3,9])
q=T/(-3*J1-9*J2)
assert cancel(q.subs(T,T+3*J1+9*J2)-q+1)==0
p_shift={Z:Z+Lam,U1:U1-3*(Z+Lam/2),U2:U2-9*(Z+Lam/2)}
q2=-Z/Lam
for coord in ((U1/Lam+3*q2**2/2)/(6*pi**2),(U2-3*U1)/(4*pi**2*Lam)):
    assert cancel(coord.subs(p_shift,simultaneous=True)-coord)==0
# The transverse action and its reciprocal-affine coefficient.
l,y,A,B,c=symbols("l y A B c")
g1=1/(A*l+B)
h1=diff(g1,l)*y+c*g1**2
assert cancel(diff(h1,y)-diff(g1,l))==0
assert cancel(diff(h1,l)-diff(h1**2/g1,y))==0
for coord,val in ((l,h1),(y,g1)):
    assert cancel(diff(h1/g1,coord)+A*val)==0
print("Affine deck translations and all transverse-action ODEs verified.")

# General 3x3 Hessian in (l,a,y) and partial Legendre transform in y.
Kll,Kaa,Kla,Kly,Kay,Kyy=symbols("Kll Kaa Kla Kly Kay Kyy")
H=Matrix([[Kll,Kla,Kly],[Kla,Kaa,Kay],[Kly,Kay,Kyy]])
VV=H[:2,:2]-H[:2,2]*H[2,:2]/Kyy
Vrr=-1/Kyy
assert cancel(-VV.trace()/Vrr-((Kll+Kaa)*Kyy-Kly**2-Kay**2))==0
rho,s0,M,C,tau=symbols("rho s0 M C tau")
wall=l**(-2)*(1-M*(rho/l**Rational(3,2)-s0)**2)
wall_op=(diff(wall,l,2)+C*tau*diff(wall,rho,2))*l**4
assert cancel(wall_op.subs(rho,s0*l**Rational(3,2))-(6-2*M*(9*s0**2/4+C*tau/l)))==0

# The leading two affine developing maps and the common period metric.
rH,rS,b=symbols("rH rS b")
rad=Matrix([rH,rS])
vol=rad/(2*pi)-D*Lam*b*b/2
P0=rH/(2*pi)-3*Lam*(-b)**2/2
assert (vol-Matrix([P0,3*P0+(rS-3*rH)/(2*pi)])).applyfunc(cancel).is_zero_matrix
actions=Matrix([J1,J2,b*(3*J1+9*J2)])
periods=vol.col_join(Matrix([Lam*b]))
DJ=actions.jacobian([J1,J2,b])
DC=periods.jacobian([rH,rS,b])
assert (DJ.T*DC-Matrix.diag(1/(2*pi),1/(2*pi),Lam*(3*J1+9*J2))).applyfunc(cancel).is_zero_matrix
print("Partial Legendre determinant, barrier and period metric cancellations verified.")

# Euler (and total forward Hom) matrix of the strong collection on P^1_{3,3,3}.
E=eye(8)
E[0,1]=2
for k in (2,4,6):
    E[0,k]=E[1,k]=E[k,k+1]=1
assert E.det()==1 and (E+E.T).rank()==6
assert (E.inv()*E.T)**3==-eye(8)
print("Directed Euler form, symmetrization rank and Coxeter order verified.")

# Section 7. Conjugation, resonant forcing and the averaged determinant.
from sympy import Function, sqrt, simplify
s, ell, r, c0, k = symbols("s ell r c0 k", positive=True)
V = Function("V")
sv = 2*sqrt(3*c0)*ell**Rational(3, 2)/3
assert simplify(diff(sv, ell)**2/(3*c0*ell)-1) == 0
assert simplify(diff(sv, ell, 2)/(3*c0*ell)-1/(3*sv)) == 0
psi = s**(-Rational(1, 6))*V(s)
assert simplify(s**Rational(1, 6)*(diff(psi, s, 2)+diff(psi, s)/(3*s))
                -diff(V(s), s, 2)-5*V(s)/(36*s**2)) == 0

def radial_pde(f):
    return diff(f, ell, 2)+3*c0*ell*diff(f, r, 2)

amp = V(ell, r)
v = exp(-k*ell)*amp
assert simplify(exp(k*ell)*(radial_pde(v)-k**2*v)
                -radial_pde(amp)+2*k*diff(amp, ell)) == 0
a11, a12, a22, b11, b12, b22, wt = symbols("a11 a12 a22 b11 b12 b22 wt")
S = Matrix([[a11, a12], [a12, a22]])
Q = Matrix([[b11, b12], [b12, b22]])
mean = wt*S+(1-wt)*Q
assert (wt*S.det()+(1-wt)*Q.det()-mean.det()
        -wt*(S-mean).det()-(1-wt)*(Q-mean).det()).expand() == 0
assert cancel((Kll-Kly**2/Kyy-3*C*l/Kyy)*Kyy -
              (Kll*Kyy-Kly**2-3*C*l)) == 0
print("Weighted conjugation, resonant mode and determinant identities verified.")

# Sections 11--13. Ordered as in Figure 10, from r1 to Wv.
# Columns of boundary: rank and degrees on the three components of the triangle.
# Columns of cycles: A, B, C_p1, C_p2, C_q1, C_q2, C_r1, C_r2, including shifts.
arms = ((2, 7, 8), (1, 5, 6), (0, 3, 4))
unit = eye(12)
boundary = zeros(4, 12)
for nu, arm in enumerate(arms):
    for index in arm:
        boundary[nu+1, index] = 1
for d in range(3):
    boundary[:, 9+d] = Matrix([1, d, d, d])
upper = sum((unit[:, arm[0]] for arm in arms), zeros(12, 1))
central = [unit[:, d+10]-unit[:, d+9]-upper for d in (0, 1)]
side = [(-1)**(j+1)*(unit[:, arm[j]]-unit[:, arm[j+1]])
        for arm in arms for j in (0, 1)]
cycles = Matrix.hstack(*(central+side))
section = unit[:, [9, 2, 1, 0]]
assert boundary*cycles == zeros(4, 8) and boundary*section == eye(4)
assert abs(cycles.row_join(section).det()) == 1
assert [sum(map(abs, col)) for col in central+side] == [5, 5]+[2]*6
# Euler(Y) for i < j is Euler(D) on the restrictions.
alternating = zeros(4)
for i in (1, 2, 3):
    alternating[0, i], alternating[i, 0] = 1, -1
skew = boundary.T*alternating*boundary
ambient = eye(12)
for i, j in combinations(range(12), 2):
    ambient[i, j] = skew[i, j]
assert cycles.T*ambient*cycles == E+E.T
# Restriction kills the rank and the three multidegrees. On this kernel
# the Euler form is the dot product on the arms minus the degree product.
degrees = Matrix([[0]*9+[0, 1, 2]])*cycles
assert cycles[:9, :].T*cycles[:9, :]-degrees.T*degrees == E+E.T
print("Eight sphere classes: primitive kernel, Euler form and marked supports verified.")

# Independent exhaustive test of the possible classes with multiplicities <= 1.
# Split the search by the last three entries (sum zero) and the common arm sum.
from collections import Counter
triples = list(product((-1, 0, 1), repeat=3))
supports = {}
for terminal in triples:
    if sum(terminal):
        continue
    degree = terminal[1]+2*terminal[2]
    row_choices = [x for x in triples if sum(x) == -degree]
    for rows in product(row_choices, repeat=3):
        vec = [0]*9 + list(terminal)
        for arm, row in zip(arms, rows):
            for i, x in zip(arm, row):
                vec[i] = x
        support = tuple(i for i, x in enumerate(vec) if x)
        if not support or vec[support[0]] < 0:
            continue
        col = Matrix(vec)
        assert boundary*col == zeros(4, 1)
        if (col.T*ambient*col)[0] != 2:
            continue
        assert support not in supports
        supports[support] = tuple(vec)
assert Counter(map(len, supports)) == {2: 9, 5: 54, 8: 27}
for col in central+side:
    key = tuple(i for i, x in enumerate(col) if x)
    assert Matrix(supports[key]) == col[key[0]]*col
print("Numerical candidates up to sign (supports of size 2, 5, 8): 9, 54, 27.")

# Section 12. Specializations for three blown-up coordinate lines.
x, y, z, lam = symbols("x y z lam")
for power in (1, 2):
    # Match the coefficients of pure monomials on the common vertices.
    vertex = Matrix([[1, -1, 0], [1, 0, -1], [0, 1, -lam**power]])
    assert (vertex.det()/(lam**power-1)).cancel() in (1, -1)
quad = Matrix([[1, -1, 1], [-1, 1, 1], [1, 1, 1]])
assert quad.det() == -4
xyz = Matrix([x, y, z])
poly = (xyz.T*quad*xyz)[0]
for var, square in ((x, (y+z)**2), (y, (x+z)**2), (z, (x-y)**2)):
    assert (poly.subs(var, 0)-square).expand() == 0
assert [sum(1 for key in supports if len(key) == 2 or
            (len(key) == 5 and s == 1) or (len(key) == 8 and s*s == 1))
        for s in (1, -1, 2)] == [90, 36, 9]
print("Line and tangent conic tests: candidate counts 90, 36, 9 verified.")
