from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, prod

def elliptic_check():
    # Lagrange interpolation, two changes of coordinates, rational identities only.
    for alpha in combinations(range(1,10),4):
        d=[prod(x-y for y in alpha if x!=y) for x in alpha]
        assert prod(d)==prod((x-y)**2 for x,y in combinations(alpha,2))
        for j in range(3):
            assert sum(F(x**j,v) for x,v in zip(alpha,d))==0
        for s in (F(1,13),F(-2,7)):
            tau=F(5,9)
            t=tau/(1+s*tau)
            beta=[x/(1-s*x) for x in alpha]
            assert prod(t+y for y in beta)*(1+s*tau)**4*prod(1-s*x for x in alpha)==prod(tau+x for x in alpha)
            assert prod((tau-s)+(x+s) for x in alpha)==prod(tau+x for x in alpha)
    for signs in product((-1,1),repeat=5):
        if prod(signs)==1:
            assert sum(signs)=={0:5,2:1,4:-3}[signs.count(-1)]

def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]) if x)

def model_check():
    # Row lattices in Z^6. Subscripts of e run from 0 to 5.
    def root(i,j,sign=-1):
        return [int(k==i)+sign*int(k==j) for k in range(6)]
    spheres=[root(0,1,1)]+[root(0,i) for i in range(1,6)]
    d5=[root(i,i+1) for i in range(1,5)]+[root(4,5,1)]
    j=root(0,0,1)
    assert abs(determinant(spheres))==2
    assert abs(determinant(d5+[j]))==4
    assert abs(determinant(d5+[root(0,5,1)]))==2
    cartan=[[sum(a*b for a,b in zip(x,y)) for x in d5] for y in d5]
    assert determinant(cartan)==4
    for i in range(6):
        assert j[i]+d5[4][i]-d5[3][i]==2*root(0,5,1)[i]
        assert j[i]-d5[4][i]+d5[3][i]==2*root(0,5)[i]
    # Convolution in t. Each checked coefficient is a polynomial in a
    # of degree at most four, so five different evaluation points suffice.
    def multiply(x,y):
        r=[0]*(len(x)+len(y)-1)
        for i,v in enumerate(x):
            for k,u in enumerate(y):
                r[i+k]+=v*u
        return r
    for a in range(-4,4):
        f=[-3,-3*a,-3]
        g=[2,3+F(3,4)*a*a,3*a,2]
        delta=[4*u+27*v for u,v in zip(multiply(multiply(f,f),f),multiply(g,g))]
        assert delta[4:]==[0,0,0] and delta[3]==F(27,2)*(a-2)**2*(a+4)
        if a==-4:
            assert delta==[0,2916,-729,0,0,0,0]
        if a==2:
            assert not any(delta)
    # Binomial coordinate changes, and both charts at each of three centers.
    vals=range(-2,4)
    for p,q,x in product(vals,repeat=3):
        t=p*q*q
        z=t-2
        old=3*x+p*z
        assert old**3-3*p*p*(z*z-3)*old+p**3*(2*z**3-9*z)==27*(x*(x-p)**2+(p*q*x)**2)
    def eq0(u,v,y,q):
        return y*y-v*u*u-v*v*(v-u)**2*q*q
    def eq1(v,U,Y,q):
        return Y*Y-v*U*U-v*v*(1-U)**2*q*q
    def eq2(v,w,h,q):
        return h*h-v*w*w-(1-v*w)**2*q*q
    for x,a,b,q in product(vals,repeat=4):
        assert eq0(x,x*a,x*b,q)==x*x*(b*b-x*a-x*x*a*a*(a-1)**2*q*q)
        assert eq0(x*a,x,x*b,q)==x*x*eq1(x,a,b,q)
        assert eq1(x*a,x,x*b,q)==x*x*(b*b-x*a-a*a*(1-x)**2*q*q)
        assert eq1(x,x*a,x*b,q)==x*x*eq2(x,a,b,q)
        assert eq2(x,a,a*b,a*q)==a*a*(b*b-x-(1-x*a)**2*q*q)
        assert eq2(x,q*a,q*b,q)==q*q*(b*b-x*a*a-(1-x*q*a)**2)

def compactification_check():
    # Exact samples on the torus and its inverse, including q = 0.
    nz = [F(j) for j in (-3,-2,-1,1,2,3)]
    saw_zero = False
    for p,u,v in product(nz+[F(1,2)],nz,nz):
        if u==1:
            continue
        q=(v+1/(p*u*(1-u)*v))/2
        saw_zero |= (q==0)
        x=p*(1-1/u)
        y=-p*x*(v-q)
        assert y*y==x*(x-p)**2+(p*q*x)**2
        assert (p/(p-x),q-y/(p*x))==(u,v)
        # Jacobian times the two residue denominators, without dividing by y.
        assert -(v-q)/v*p/u**2 * p*u*(1-u)*v == -y
        d=1/(1-u)
        A,B,C=(1-d)*(2*q-v),-(1-d)*v,p/(1-d)
        assert d*d==A*B*C and C==x
        assert (C*(1-d),(A-B)/(2*(1-d)))==(p,q)
    assert saw_zero
    # Central chart, including the three axes, and all cyclic permutations.
    for r,s,w in product(range(-2,3),repeat=3):
        A,B,C,d=s*w,r*w,r*s,r*s*w
        assert (B*C,A*C,A*B)==(r*d,s*d,w*d)
        assert A*B*C==d*d
        if r:
            T=F(1,r)
            assert (T*C*B,T*T*C*B)==(d,A)
    # The two charts over finite z of the common blow-up of the flop.
    for a,b,z in product(range(-2,3),repeat=3):
        R=a*b
        A,B,C,d=z*b,b,a*a*z*b*b,a*z*b*b
        assert (R*R*z,R*z*B,z*B)==(C,d,A)
        assert d*d==A*B*C
    # The canonical quadric charts extend across both coordinate divisors.
    for a,b,c in product(nz+[F(0)],nz+[F(0)],nz):
        delta=a*b-c
        if not delta:
            continue
        d=a*b/delta
        h=1-d
        assert h==-c/delta
        for axis,p,v,u,R,z,B in [
            ("C",b*b/delta,a,a/c,-b,-1/c,c*a/delta),
            ("A",a,a/c,b*b/delta,-b*c/delta**2,-delta**2/c,a/delta),
        ]:
            assert R*z*B==d and z and p+u+v==a+a/c+b*b/delta
            A,C=(z*B,R*R*z) if axis=="C" else (R*R*z,z*B)
            assert (A,B,C)==(h*u,-h*v,p/h) and A*B*C==d*d
            if axis=="C":
                assert (-B/h,-R,-1/z)==(a,b,c)
            else:
                assert (z*B*h,R*z,-z*h*h)==(a,b,c)
                assert (-B,-A,C)==(h*v,-h*u,p/h)  # B-first chart
            if a*b:
                lam=c/(a*b)
                assert p*lam*(1-lam)*v*u==1
            if (a,b,c)==(0,0,-1):
                assert (R,z,B)==(0,1,0)
    # Independent Laurent expansion of the sum of the two potentials.
    P={(1,0,0):1,(0,1,0):1,(-1,-1,1):1,(-1,-1,0):2,(-1,-1,-1):1}
    origin=(0,0,0)
    second=dict(P)
    del second[(1,0,0)]
    def multiply(left,right):
        acc={}
        for i,c in left.items():
            for j,e in right.items():
                h=tuple(x+y for x,y in zip(i,j))
                acc[h]=acc.get(h,0)+c*e
        return acc
    power=terms={origin:1}
    for k in range(19):
        for a in range(19-k):
            assert terms.get((-a,0,0),0)==(comb(2*a,a)**2 if k==2*a else 0)
        m=k//3
        expected=0 if k%3 else factorial(k)*factorial(2*m)//factorial(m)**5
        assert power.get(origin,0)==expected
        terms=multiply(terms,second)
        power=multiply(power,P)

def three_spheres_check():
    # Angles and phase lifts in units of pi, with the middle arc shifted by one.
    phi,theta=F(5,8),F(3,4)
    for end in [1,-1]:
        phases = [0, end*(1-3*phi/2), end*(3*theta/2-1)]
        planes = [0, -end*phi/2, end*theta/2]
        def degree(i,j):
            return 3+phases[j]-phases[i]-3*((planes[j]-planes[i])%1)
        order = (0,1,2) if end == 1 else (0,2,1)
        for i,j,k in zip(order,order[1:]+order[:1],order[2:]+order[:2]):
            assert degree(i,j)==degree(j,k)==1 and degree(i,k)==2
    # Winding weights and the three distal charts.
    axes = (1,-2,1)
    assert sum(axes)==0
    assert [axes[i]+axes[j] for i,j in combinations(range(3),2)]==[-1,2,-1]
    for r,s,w in product(map(F,(-3,-2,-1,1,2,3)),repeat=3):
        v=r*s
        U=v*w
        if U==1:
            continue
        H,B=(s+r)/2,(s-r)/(2*(1-U))
        q=w*B
        assert H*H==v+(1-U)**2*B*B
        for x,y,z in permutations((r,s,w)):
            a,b,c=1/x,x*y,x*z
            assert a*b*c==U and (1/a,a*b,a*c)==(x,y,z)
        a,ell=1/w,w*H
        assert a*(ell**2-(1-U)**2*q*q)==U
        assert (ell-(1-U)*q,ell+(1-U)*q)==(w*r,w*s)
    # Minors for the invariant coordinates (x_i^2, x_1 x_2 x_3).
    for x,y,z in product(range(-3,4),repeat=3):
        rows=[(2*x,0,0),(0,2*y,0),(0,0,2*z),(y*z,x*z,x*y)]
        def minor(u,v,w):
            return sum(u[i]*(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3])
                       for i in range(3))
        assert [minor(*t) for t in combinations(rows,3)]==[
            8*x*y*z,4*x*x*y*y,-4*x*x*z*z,4*y*y*z*z]
    # A cyclic word using all vertices contains two sides of a triangle.
    for n in range(3,15):
        for steps in product((-1,1),repeat=n):
            vertices=[0]
            for step in steps:
                vertices.append((vertices[-1]+step)%3)
            if vertices[-1]!=0:
                continue
            turns=any(steps[j-1]==steps[j] for j in range(n))
            assert turns==(len(set(vertices))==3)


def generators_check():
    # Morse indices, signs of all the diagonal quadratic coefficients.
    for alpha in combinations(range(1,10),4):
        counts=[0]*4
        for i,a in enumerate(alpha):
            counts[sum(k>a for k in alpha)]+=2
            for j,b in enumerate(alpha):
                if j<=i:
                    continue
                r2=2+F(3*a,b-a)
                assert a-(b-a)*r2==-2*b
                assert r2>1 and 3*(1-r2)/(1+r2)**2<0
                coeff=[v for c in alpha if c not in (a,b)
                       for v in (F(c-a,b),F(b-c,b))]
                assert 0 not in coeff
                counts[1+sum(v<0 for v in coeff)]+=4
        assert counts==[2,6,10,14]
    disks={'A+','1++','1+-','1-+','2-+','2--','3-+','3--'}
    for i,s,t in [(1,'+','+'),(1,'+','-'),(1,'-','+'),(2,'-','+'),(2,'-','-')]:
        ends={str(i)+s+k for k in '+-'}|{str(i+1)+k+t for k in '+-'}
        assert len(ends-disks)==1
        disks.update(ends)
    assert len(disks)==13
    # With C3^{+tau} instead, the same last two relations recover C3^{-tau}.
    alt={'A+','1++','1+-','1-+','2-+','2--','3++','3+-'}
    for i,s,t in [(1,'+','+'),(1,'+','-'),(1,'-','+'),(2,'-','+'),(2,'-','-')]:
        ends={str(i)+s+k for k in '+-'}|{str(i+1)+k+t for k in '+-'}
        assert len(ends-alt)==1
        alt.update(ends)
    assert disks==alt
    actual={'A+','1--','1+-','1-+','2-+','2--','3++','3+-'}
    for i,s,t in [(1,'-','+'),(1,'+','+'),(1,'+','-'),(2,'-','+'),(2,'-','-')]:
        ends={str(i)+s+k for k in '+-'}|{str(i+1)+k+t for k in '+-'}
        assert len(ends-actual)==1
        actual.update(ends)
    assert disks==actual
    # Rows are multidegrees on C0, F1, E1, F2, E2, L+, L-.
    O,T,H,P,E,S1,S2=tuple(tuple(int(i==j) for i in range(7)) for j in range(7))
    def add(*rows):
        return tuple(map(sum,zip(*rows)))
    def neg(row):
        return tuple(-x for x in row)
    def sub(x,y):
        return add(x,neg(y))
    D=[(i,*v) for i,v in enumerate((
        (-2,0,1,0,0,0,0),(0,-2,1,0,0,0,0),(1,1,-2,1,0,0,0),
        (0,0,1,-2,1,0,0)))]
    U,V,W,X,Y,Z1,Z2=lines=[(0,)*7,add(H,neg(T),neg(O)),sub(P,H),
        sub(P,O),sub(P,T),add(P,neg(O),neg(S1)),add(P,neg(O),neg(S2))]
    assert sub(X,V)==add(O,D[0][1:],D[2][1:])
    assert sub(X,U)==add(T,*(D[i][1:] for i in range(3)))
    assert add(V,D[2][1:])==W
    assert add(X,Y)==add(W,P,V)
    mult=(1,1,2,2,2,1,1)
    assert [sum(x*y for x,y in zip(row,mult)) for row in lines]==[0,0,0,1,1,0,0]
    assert [row[3] for row in lines]==[0,0,1,1,1,1,1]
    assert [row[4:] for row in lines]==[(0,0,0)]*5+[(0,-1,0),(0,0,-1)]
    L=add(*(D[i][1:] for i in range(3)))
    assert L==sub(sub(P,O),T)==add(V,W)
    assert L[:3]==(-1,-1,0) and L[3:]==(1,0,0,0)
    # Sections on C0--E1--F1. Remove negative degree components first
    # and impose vanishing on adjacent components at the separating nodes.
    def no_sections_on_chain(line):
        adj={0:{2},1:{2},2:{0,1}}
        remaining=set(adj)
        while remaining:
            killed={i for i in remaining if line[i]<len(adj[i]-remaining)}
            if not killed:
                return False
            remaining-=killed
        return True
    for row in (V,W,X,Y,Z1,Z2):
        assert sum(row[:3])==-1 and no_sections_on_chain(row)
    # After contracting E2, the four degree tests differ on every leaf.
    for i in [0,1,3]:
        assert len({line[i] for line in (U,W,X,Y)})>1
    assert [line[3] for line in (U,W,X,Y)]==[0,1,1,1]
    # Euler tests on C0, F1, E1, F2 and the remaining two curves.
    for c,d,e,h,l1,l2,chi in product(range(-1,2),repeat=7):
        def chi_test(line):
            return chi-sum(x*y for x,y in zip(line,(c,d,e,h,0,l1,l2)))
        vanishing=all(chi_test(line)==0 for line in (W,X,Y,Z1,Z2))
        assert vanishing==(c==d==e and l1==l2==0 and chi==h-e)
        if vanishing:
            assert chi_test(V)==h
        if all(chi_test(line)==-1 for line in (X,W,L,V)):
            assert e==c and d==0 and h==e and chi_test(Y)==-1-c
            if c>=0 and chi_test(Y)>=-1:
                assert c==d==e==h==0
        if all(chi_test(line)==0 for line in (W,X,Y)):
            assert chi_test(V)==h and chi_test(L)==e
            assert (chi_test(Z1),chi_test(Z2))==(l1,l2)
            if chi_test(V)==chi_test(L)==0:
                assert c==d==e==h==chi==0
    # The upper bounds for H come from sections supported on one branch.
    valency=(1,1,3,1)
    bounds=tuple(min(line[i]+valency[i]-1 for line in (U,W,X,Y))
                 for i in range(4))
    assert bounds==(-1,-1,1,0) and sum(bounds)==-1
    # The extra class O_D3[-1] contributes c1 = -D3.
    def determinant_for(vertices):
        matrix=[[F(x) for x in row] for row in
                [(1,)+row for row in vertices]+[(0,)+neg(D[3][1:])]]
        det=1
        for i in range(8):
            j=next(k for k in range(i,8) if matrix[k][i])
            matrix[i],matrix[j]=matrix[j],matrix[i]
            pivot=matrix[i][i]
            det*=pivot if i==j else -pivot
            for k in range(i+1,8):
                ratio=matrix[k][i]/pivot
                matrix[k]=[x-ratio*y for x,y in zip(matrix[k],matrix[i])]
        return det
    assert abs(determinant_for(lines))==1
    assert determinant_for([L,*lines[1:]])==-determinant_for(lines)
    def reflect(a,b,indices,target,sign=1):
        v=sub(a,b)
        for i in indices:
            axis,*d=D[i]
            assert v[axis]==sign
            v=add(v,d if sign==1 else neg(d))
        assert v==target
    reflect(U,V,[1],sub(O,T))
    reflect(U,W,[2,1],sub(O,T))
    for Z,S in [(Z1,S1),(Z2,S2)]:
        reflect(Z,U,[0,2,1],sub(T,S),-1)
        reflect(Z,V,[2,0],sub(O,S),-1)
        reflect(Z,W,[0],sub(O,S),-1)
        assert sub(Z,X)==neg(S) and sub(Z,Y)==add(T,neg(O),neg(S))
    assert sub(Z1,Z2)==sub(S2,S1) and sub(X,Y)==sub(T,O)
    for a,b,steps,target in [(U,X,[0,2,1],T),(U,Y,[1,2,0],O),
                              (V,X,[2,0],O),(V,Y,[2,1],T),
                              (W,X,[0],O),(W,Y,[1],T)]:
        reflect(a,b,steps,neg(target))

def marked_check():
    # Exact identities in independently chosen A,B,C,k and b=BC-AB.
    for A,B,C,k in product(range(-3,4),repeat=4):
        b=B*(C-A)
        x=B*C
        y=x*(F(k,2)-A)
        rel=A*(C-B)-k*C
        assert A*B**2-(A*A*B-k*A*B+b*A-k*b)==-B*rel
        assert y*y-x*(x-b)**2-(F(k,2)*x)**2==x*A*B*rel
        if rel==0 and x*(x-b)!=0:
            assert A==F(k,2)-y/x
            assert B==-(y+k*x/F(2))/(x-b) and C==-(y-k*x/F(2))/(x-b)
    # Change of coordinates at the singular line, including the divisor d=0.
    for A,r,C,q in product(map(F,range(-3,4)),repeat=4):
        d=1+2*q*r
        u=d*C-r
        v=(d*d*A-2*q*r*(u+2*r))/2
        p=r*(C-A)
        assert d*d*(A*(C-r)-2*p*q*C)==2*(u*v-q*r**3)
        if d:
            assert C==(u+r)/d and A==(2*v+2*q*r*(u+2*r))/(d*d)
        else:
            assert u==-r and u
    # The two sign changes on the four leaves after inverting p.
    leaves=[(1,-1),(1,1),(3,-1),(3,1)]  # (i, product of the two signs)
    for j,perm in [(1,[1,0,2,3]),(4,[0,1,3,2])]:
        assert [leaves.index((i,-s if j in (i,i+1) else s))
                for i,s in leaves]==perm

    # Half-lines measured in counterclockwise quarters. The flow is clockwise.
    def winding(start,end):
        turns=(start-end)%4
        assert turns in (1,3)
        return (1-turns)//2
    a=[winding(3,2),winding(1,2),winding(2,3),winding(0,3)]
    b=[winding(3,2),winding(1,2),winding(2,1),winding(0,1)]
    assert a==[0,-1,-1,0] and b==[0,-1,0,-1]
    for j in [0,1]:
        assert [-1-a[j]+b[j]+a[i]-b[i] for i in (2,3)]==[-2,0]
    assert -1+a[3]-a[2]==0 and -1+b[3]-b[2]==-2

def node_check():
    for r,s,w in product(map(F,range(-3,4)),repeat=3):
        u,v=w*r,w*s
        assert r*v==s*u
        if 1-s*u:
            p=r*s*(1-s*u)
            q=(v-u)/(2*(1-s*u))
            assert p==r*s*(1-r*s*w) and 2*q*(1-r*s*w)==w*(s-r)
            if w:
                a=1/w
                assert (a*u,a*v)==(r,s)
                assert p==a*a*u*v*(1-a*u*v)
                assert 2*q*(1-a*u*v)==v-u

def mckay_check():
    # Equivariant universal multiplication table. The first component
    # is a character of the Klein group, the tuple is a monomial in r,s,w.
    zero=(0,0,0)
    def multiply(left,right):
        i,a=left
        j,b=right
        if i==0 or j==0:
            shift=zero
        elif i==j:
            shift=tuple(int(k!=i) for k in (1,2,3))
        else:
            shift=tuple(int(k==(i^j)) for k in (1,2,3))
        return (i^j,tuple(x+y+z for x,y,z in zip(a,b,shift)))
    basis=[(i,zero) for i in range(4)]
    for x,y,z in product(basis,repeat=3):
        assert multiply(multiply(x,y),z)==multiply(x,multiply(y,z))
    assert multiply(multiply(basis[1],basis[2]),basis[3])==(0,(1,1,1))
    for i in (1,2,3):
        j,k=[l for l in (1,2,3) if l!=i]
        assert multiply(basis[j],basis[k])==(i,tuple(int(l==i) for l in (1,2,3)))
        # At the three vertices, every product with two different colors
        # meets 0 in one order (including its last vertex).
        for start in (1,2,3):
            assert 0 in (start^i,start^j,start^i^j)
    for i in (1,2,3):
        # xi_i on an alternating path shifts by one; its square gives
        # p or +/-2q. Work modulo the fifth power of this shift.
        def act(vec):
            return (0,)+vec[:-1]
        v=(1,0,0,0,0)
        factor={1:F(1,2),2:F(-1,2),3:F(1)}[i]
        for _ in range(2):
            v=tuple(factor*a for a in act(act(v)))
        assert v==(0,0,0,0,factor**2)
        for j in (1,2,3):
            if i==j:
                continue
            walk=[i,j]
            for step in range(2,31):
                walk.append(walk[-1]^walk[-2])
                assert (walk[-1]==i)==(step%3==0)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    elliptic_check()
    model_check()
    compactification_check()
    three_spheres_check()
    generators_check()
    marked_check()
    node_check()
    mckay_check()
    print("OK: checks/quadric.py")
