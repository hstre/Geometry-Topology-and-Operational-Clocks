"""Independent integer cellular calculation on (S^3 x K)/C2.
Requires Python 3 and SymPy. Run with assertions enabled."""
from sympy import Matrix, zeros, eye, ZZ
from sympy.matrices.normalforms import smith_normal_form
from math import gcd,prod
if not __debug__: raise RuntimeError("Enable assertions")
# Coordinates scaled by two in y and four in z. Cell = (i,j,h,v)
# with lower corner i,j and dimensions h,v in the two directions.
cells=[[(i,j,h,v) for i in range(2) for j in range(2)
        for h in range(2) for v in range(2) if h+v==d] for d in range(3)]
def reduce_cell(i,j,h,v):
    # Glide reflection contributes (-1)^h on cell orientation
    # and -1 on the local orientation coefficient.
    if (j//2)%2: return ((-i-h)%2,j%2,h,v),(-1)**(h+1)
    return (i%2,j%2,h,v),1
def boundary(d):
    m=zeros(len(cells[d-1]),len(cells[d]))
    for col,(i,j,h,v) in enumerate(cells[d]):
        for a in range(2):
            def add(face,c):
                f,r=reduce_cell(*face)
                m[cells[d-1].index(f),col]+=c*r
            if h: add((i+a,j,0,v),2*a-1)
            if v: add((i,j+a,h,0),(2*a-1)*(-1)**h)
    return m
def action(d,k):
    m=zeros(len(cells[d]))
    for col,(i,j,h,v) in enumerate(cells[d]):
        f,c=reduce_cell(i+k,-j-v,h,v)
        m[cells[d].index(f),col]=(-1)**(v+1)*c
    assert m*m==eye(m.rows)
    return m
def blocks(n):
    return [(n-j,j) for j in range(3) if 0<=n-j<=3]
def total(n,k):
    # S^3 has a free antipodal cell pair in each dimension 0..3.
    rows=[]
    for p,j in blocks(n-1):
        row=[]
        for r,l in blocks(n):
            if l==j: a=eye(len(cells[j]))+(-1)**r*action(j,k)
            elif r==p: a=(-1)**r*boundary(l)
            else: a=zeros(len(cells[j]),len(cells[l]))
            row.append(a)
        rows.append(Matrix.hstack(*row))
    return Matrix.vstack(*rows)
assert boundary(1)*boundary(2)==zeros(4,4)
for k in (0,1):
    D=[None]+[total(n,k) for n in range(1,6)]
    for n in range(1,5): assert (D[n]*D[n+1]).is_zero_matrix
    # Twisted cochains use transposes. Image orders are unchanged.
    smith=[[]]+[[abs(int(t)) for t in smith_normal_form(d,domain=ZZ).diagonal() if t] for d in D[1:]]
    for n in (1,2):
        print('k',k,'degree',n,'free rank',D[n].cols-len(smith[n])-len(smith[n+1]),
              'nonunit factors adjacent',[[t for t in smith[i] if t>1] for i in (n,n+1)])
    for N in range(1,65):
        def image(i):return prod(N//gcd(N,t) for t in smith[i])
        h=[N**D[i].cols//(image(i)*image(i+1)) for i in (1,2)]
        if N in (2,3,4,8): print('N',N,'H1,H2 sizes',h)
        g=gcd(2,N)
        assert h==[g**(3-k),N*g**(3-2*k)]
print("Both twists and levels 1 through 64 passed.")
