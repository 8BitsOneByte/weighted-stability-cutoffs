"""Independent multichain check of binomial sections and their discriminants."""
from flint import fmpz_poly as F, fmpz
from math import comb, factorial as fac
from independent import chains,coeff
import sympy as S
from hashlib import sha256
from pathlib import Path
def tables(last):
    for k,a in chains(last):
        w=[F([0]*d+list(coeff(k,d,s)))*comb(k,d)*(-1)**d for d,s in enumerate(a)]
        yield k,w
def reconstruct(k,w):
    B=k*(6*k-4)
    v=[sum((p*y**j for j,p in enumerate(w)),F([])).discriminant() for y in range(1,B+2)]
    p=F([]);g=F([1])
    for i in range(B+1):
        s,t=divmod(v[0],fac(i))
        assert not t
        p+=g*s
        g*=F([-1-i,1])
        v=[v[j+1]-x for j,x in enumerate(v[:-1])]
    assert p(-2)==sum((p*(-2)**j for j,p in enumerate(w)),F([])).discriminant()
    return p
def word(p):
    v=list(map(int,p.coeffs()))
    return sha256(' '.join(map(str,v)).encode()).hexdigest()
def real(p):
    return S.Poly.from_list(list(map(int,p.coeffs()))[::-1],gens=S.Symbol('x')).intervals()

def signature(p):
    # The Bezout form for p and p' has signature equal to the number
    # of real roots when the discriminant is nonzero. Real symmetric
    # matrices have only real eigenvalues. Descartes' rule is exact.
    from flint import fmpz_mat
    a=list(map(int,p.coeffs()))
    n=len(a)-1
    b=[i*a[i] for i in range(1,n+1)]+[0]
    H=[[0]*n for _ in range(n)]
    for i in range(n+1):
        for j in range(i):
            z=a[i]*b[j]-a[j]*b[i]
            for l in range(i-j):
                H[i-1-l][j+l]+=z
    assert all(H[i][j]==H[j][i] for i in range(n) for j in range(i))
    c=fmpz_mat(H).charpoly().coeffs()
    assert c[0]
    def changes(w):
        x=[q>0 for q in w if q]
        return sum(t!=z for t,z in zip(x,x[1:]))
    plus=changes(c)
    minus=changes([(-1)**i*t for i,t in enumerate(c)])
    assert plus+minus==n
    return plus-minus

def confirm():
    rows=Path('runs/binomial2.txt').read_text(encoding='utf8').splitlines()
    for k,w in tables(23):
        if k<=9:
            p=reconstruct(k,w)
            e=next(j for j,x in enumerate(p.coeffs()) if x)
            h=p.right_shift(e)
            assert e==k*(k-1) and h.degree()==3*k*k-k
            assert not real(h)
            assert rows[k-1].split()[-1]==word(h)
            for y in [-1,0,1]:
                q=sum((p*y**j for j,p in enumerate(w)),F([]))
                assert signature(q)==q.degree()
            print('discriminant matches',k,word(h),flush=True)
        elif k==10:
            p=reconstruct(k,w)
            h=p.right_shift(90)
            assert h.left_shift(90)==p and h.degree()==290 and h[0]
            assert [(int(u),int(v),m) for (u,v),m in real(h)]==[(41052,41053,1),(122004,122005,1)]
            print('first interval',k,word(h),flush=True)
            for y in [-1,0,1,50000,200000]:
                q=sum((p*y**j for j,p in enumerate(w)),F([]))
                assert q.discriminant()
                assert signature(q)==q.degree()-2*int(y==50000)
        else:
            y=(8*4**k)//(k*k)
            q=sum((p*y**j for j,p in enumerate(w)),F([]))
            assert q.degree()==3*k-1 and q.discriminant()
            assert signature(q)==3*k-3
            print('pair confirmed',k,y,flush=True)
    print('Independent checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    confirm()
