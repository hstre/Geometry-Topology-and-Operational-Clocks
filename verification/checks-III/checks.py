"""Surface insertion via a cellular kernel."""
from cellular import total, cells, blocks, smith_normal_form, ZZ, Matrix, gcd, prod
def image_order(M,N):
    return prod(N//gcd(N,int(t)) for t in smith_normal_form(M,domain=ZZ).diagonal())
for k in (0,1):
    d1=total(2,k).T
    d2=total(3,k).T
    # RP1 times the horizontal y circle, with its ends glued by c_k.
    row=Matrix([[int(p==1 and j==1 and y==0 and h==1)
        for p,j in blocks(2) for i,y,h,v in cells[j]]])
    assert sum(row)==2 and all(x%2==0 for x in row*d1)
    for N in range(2,65,2):
        # Ratio equals size of the image of the sign observable on ker(d2).
        raw=image_order(d2,N)
        marked=image_order(d2.col_join((N//2)*row),N)
        assert marked in (raw,2*raw)
        trace=2*raw//marked-1
        assert trace==k
    print('k',k,'normalized surface trace',trace,'even levels 2..64')
