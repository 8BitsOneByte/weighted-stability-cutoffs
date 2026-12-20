"""Independent discriminant by primitive pseudo-division.
Integer arithmetic only. Use as an optional accelerator."""
from math import gcd
def resultant(a,b):
    m=len(a)-1
    n=len(b)-1
    assert a[m] and b[n] and m>=n>=0
    if not n:return b[0]**m
    r=a[:];u=b[n]
    for i in range(m,n-1,-1):
        x=r.pop()
        r=[y*u for y in r]
        for j in range(n):r[i-n+j]-=x*b[j]
    while r and not r[-1]:r.pop()
    if not r:return 0
    d=gcd(*r)
    h=[v//d for v in r]
    # Res(a,b)=(-1)^(mn) u^(m-deg(r)-n(m-n+1)) d^n Res(b,h).
    e=m-(len(h)-1)-n*(m-n+1)
    w=(-1)**(m*n)*resultant(b,h)
    if e>=0:return w*d**n*u**e
    # Reduce the shared powers before the exact division.
    g=gcd(u,d)
    common=min(n,-e)
    num=w*(d//g)**common*d**(n-common)
    den=(u//g)**common*u**(-e-common)
    x,y=divmod(num,den)
    assert y==0
    return x
def disc(a):
    m=len(a)-1
    b=[i*x for i,x in enumerate(a) if i]
    x,y=divmod((-1)**(m*(m-1)//2)*resultant(a,b),a[-1])
    assert not y
    return x
def test():
    import discriminant as D
    import random
    rng=random.Random(270091)
    for a in [[1,2,1],[1,0,-2,0,1],[-1,2],[0,0,0,1],[3,0,0,0,7]]:
        assert D.discr(a)==disc(a)
    for n in range(2,12):
        for _ in range(20):
            a=[rng.randint(-50,50) for _ in range(n)]+[rng.randrange(1,80)]
            assert D.discr(a)==disc(a)
    print('205 comparisons with the Sylvester determinant passed.',flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    test()
    import binomial,bin_first
    binomial.discr=disc
    binomial.verify()
    bin_first.check()
