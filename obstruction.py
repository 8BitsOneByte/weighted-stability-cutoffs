"""Verify one rational obstruction for EVERY order k >= 5.

All arithmetic uses Python integers and fractions. Coefficients are ascending.
No floating-point root finder or numerical tolerance is used.
"""
from math import comb, factorial as fact, prod
from fractions import Fraction as Q
from hashlib import sha256
import sys

def plus(f,g):
    return [(f[i] if i<len(f) else 0)+(g[i] if i<len(g) else 0)
            for i in range(max(len(f),len(g)))]
def scale(f,x):return [v*x for v in f]
def mul(f,g):
    h=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):h[i+j]+=a*b
    return h
def falling(d,j):
    return 1 if not j else d if j==1 else d*(d-1)
def L(f,m):
    return plus([(i+1)*c for i,c in enumerate(f)],
                [0]+[(m+2+i)*c for i,c in enumerate(f)]) if f else []
def rows(last):
    v=[[1],[1,2]]
    for k in range(1,last+1):
        if k>1:v=[L(plus(a,L(b,k-1)),k-1) for a,b in zip(v+[[]],[[]]+v)]
        assert len(v)==k+1
        for c,w in enumerate(v):
            assert len(w)==k+c and min(w)>0 and w[0]==comb(k,c)
        yield k,v
def jet(k,v,a=7,b=16,z=3):
    # tau = a/(b * 4^k), y = z/(tau*k^2).
    den=b*4**k
    M=2*k-1
    D=k**(2*k)*den**M
    weights=[a**i*den**(M-i) for i in range(M+1)]
    result=[0]*3
    for d,p in enumerate(reversed(v)):
        w=mul(p,[comb(d,i) for i in range(d+1)])
        assert len(w)==M+1
        c=fact(k)//fact(k-d)*(-z)**d*k**(2*k-2*d)
        for i,x in enumerate(w):
            value=c*weights[i]*x
            for j in range(3):result[j]+=falling(d+i,j)*value
    return [Q(r,D) for r in result]
def lag(abc):
    a,b,c=abc
    return b*b-a*c

def part(a,b):
    # Product over a <= i < b of 1-i*h.
    f=[1]
    for i in range(a,b):f=mul(f,[1,-i])
    return f
def approx(D=26):
    out=[[0] for j in range(3)]
    for d in range(D+1):
        fd=Q((-3)**d,fact(d))
        p=part(0,d)
        q=scale(mul(p,p),fd)
        s=[0]
        for i in range(d+1):
            x=Q(fact(d),fact(d-i)*3**i)
            s=plus(s,[0]*i+scale(part(i,d),x))
        r=scale(mul(p,s),fd*Q(7,12*2**d))
        for j in range(3):
            out[j]=plus(out[j],plus(scale(q,falling(d,j)),scale(r,falling(d+1,j))))
    return out
def enclosure(f,K=64):
    # Coefficient bounds for h in [0,1/K].
    u=v=f[0]
    for i,a in enumerate(f[1:],1):
        y=Q(a,K**i)
        if y>=0:v+=y
        else:u+=y
    return u,v
def bernstein(f,K=64):
    # Extra check. Bernstein controls on that same interval.
    n=len(f)-1
    u=[Q(a,K**i*comb(n,i)) for i,a in enumerate(f)]
    v=[sum(comb(j,i)*u[i] for i in range(j+1)) for j in range(n+1)]
    return min(v),max(v)
def report(a,b):
    return a*10**6//1,-((-b)*10**6//1)
def large():
    k=64;D=26
    assert 3*Q(4,9)**k<=Q(1,2)
    err=9*k*k*27*(54*Q(9,16)**k + Q(1,2)**k+(k+2)*Q(1,4)**k)
    tail=4*(D+2)**2*Q(3**(D+1),fact(D+1))
    assert err+tail<Q(1,10**6)
    print('Errors times 10^12, rounded up',*[ -(-r*10**12//1) for r in (err,tail)])
    p=approx(D)
    lagp=plus(mul(p[1],p[1]),scale(mul(p[0],p[2]),-1))
    for i,f in enumerate(p+[lagp]):
        a,b=enclosure(f)
        c,d=bernstein(f)
        assert a<=c<=d<=b
        print('control',i,'degree at most',len(f)-1,
              'ordinary x10^6',report(a,b),'Bernstein x10^6',report(c,d))
        if i<3:assert max(abs(c),abs(d))<2
        else:assert d<Q(-1,100)
def small():
    digest=sha256()
    top=Q(-100)
    for k,v in rows(63):
        if k<5:continue
        a=jet(k,v)
        q=lag(a)
        assert q<Q(-1,200),(k,report(q,q))
        top=max(q,top)
        for r in a:
            digest.update((str(r.numerator)+'/'+str(r.denominator)+'\n').encode())
        print(k,'defect times 10^6',report(q,q),flush=True)
    print('maximum in units of 10^-6',report(top,top),'jet digest',digest.hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(50000)
    large()
    small()
