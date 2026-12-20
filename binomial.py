"""Exact cutoff for the bivariate binomial weights. Uses Python integers."""
from discriminant import *
def sec(k,v,r):
    p=[0];power=[1]
    for d,w in enumerate(reversed(v)):
        p=plus(p,scale(mul(w,power),comb(k,d)))
        power=mul(power,[0,-r,-r])
    while len(p)>1 and not p[-1]:p.pop()
    assert p[0]==1
    return p

def discriminant_in_y(k,v):
    top=k*(6*k-4)
    a=[discr(sec(k,v,i)) for i in range(1,top+2)]
    basis=[1];p=[0]
    for j in range(top+1):
        u,r=divmod(a[0],fact(j))
        assert r==0
        p=plus(p,scale(basis,u))
        basis=mul(basis,[-(1+j),1])
        a=[y-x for x,y in zip(a,a[1:])]
    while not p[-1]:p.pop()
    for y in [-2,top+2]:assert evalp(p,y)==discr(sec(k,v,y))
    return p
def verify():
    assert 27*Q(11,10)**2*Q(3,4)**24/(1-Q(33,10)*Q(2,3)**24)<Q(1,10)
    assert Q(20,9)*(1+Q(11,10*2**24))**2<Q(25,11)
    assert 24**2-1-3*24>20*24
    for k,v in rows(23):
        if k<=9:
            p=discriminant_in_y(k,v)
            e=k*(k-1)
            assert not any(p[:e])
            h=p[e:]
            assert h[0] and len(h)==3*k*k-k+1
            assert count(h)==0
            assert count([comb(k,d)**2*2**d for d in range(k+1)])==k
            for y in [-1,0,1]:
                f=sec(k,v,y)
                assert len(f)==(3 if y else 2)*k and count(f)==len(f)-1
            print('stable',k,e,len(h)-1,sha256(' '.join(map(str,h)).encode()).hexdigest(),flush=True)
        else:
            y=(8*4**k)//(k*k)
            f=sec(k,v,y)
            assert len(f)==3*k and count(f)==3*k-3
            print('failure',k,y,len(f)-1,3*k-3,flush=True)
    print('All checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    verify()
