"""Exact discriminant certificate in degrees one to five.
No algebra libraries are required. All arrays have ascending coefficients.
"""
from obstruction import rows,plus,scale,mul
from math import factorial as fact,comb
from fractions import Fraction as Q
from hashlib import sha256
def special(k,v,r):
    p=[0];power=[1]
    for d,w in enumerate(reversed(v)):
        p=plus(p,scale(mul(w,power),fact(k)//fact(k-d)))
        power=mul(power,[0,-r,-r])
    while len(p)>1 and not p[-1]:p.pop()
    assert p[0]==1
    return p
def det(a):
    # Bareiss elimination on an integer copy.
    a=[row[:] for row in a]
    n=len(a);den=sign=1
    for i in range(n-1):
        if not a[i][i]:
            pos=next((j for j in range(i+1,n) if a[j][i]),None)
            if pos is None:return 0
            a[i],a[pos]=a[pos],a[i]
            sign=-sign
        for j in range(i+1,n):
            for l in range(i+1,n):
                u,v=divmod(a[j][l]*a[i][i]-a[j][i]*a[i][l],den)
                assert not v
                a[j][l]=u
            a[j][i]=0
        den=a[i][i]
    return sign*a[-1][-1]
def discr(p):
    n=len(p)-1
    a=p[::-1]
    b=[(n-i)*v for i,v in enumerate(a[:-1])]
    M=[[0]*i+a+[0]*(n-2-i) for i in range(n-1)]
    M.extend([0]*i+b+[0]*(n-1-i) for i in range(n))
    d,r=divmod((-1)**(n*(n-1)//2)*det(M),p[-1])
    assert r==0
    return d
def evalp(p,u):
    v=0
    for x in p[::-1]:v=v*u+x
    return v
def disc_poly(k,v):
    top=k*(2*(3*k-1)-2)
    a=[discr(special(k,v,i+1)) for i in range(top+1)]
    basis=[1];p=[Q(0)]
    for j in range(top+1):
        p=plus(p,scale(basis,Q(a[0],fact(j))))
        basis=mul(basis,[-(1+j),1])
        a=[y-x for x,y in zip(a,a[1:])]
    assert all(x.denominator==1 for x in p)
    p=list(map(int,p))
    while not p[-1]:p.pop()
    for i in (-3,-1,top+2,200):
        assert evalp(p,i)==discr(special(k,v,i))
    return p
def variations(a):
    s=[x>0 for x in a if x]
    return sum(x!=y for x,y in zip(s,s[1:]))
def split(b):
    m=len(b)-1
    left=[];right=[]
    for j in range(m+1):
        left.append(b[0]<<(m-j));right.append(b[-1]<<(m-j))
        b=[x+y for x,y in zip(b,b[1:])]
    return left,right[::-1]
def isolate(p,sign=1,want=None):
    # Under x=sign*t/(1-t), use Bernstein subdivision on [0,1].
    n=len(p)-1
    a=[x*sign**j*fact(j)*fact(n-j) for j,x in enumerate(p)]
    assert a[0] and a[-1]
    roots=[];nodes=0
    work=[(a,0,1)]
    while work:
        b,i,m=work.pop()
        nodes+=1
        assert m<=2**300
        v=variations(b)
        if not v:continue
        if v==1:
            assert b[0]*b[-1]<0
            if want is None:
                roots.append((i,m))
                continue
            if i+1<m:
                lo=Q(i,m-i);hi=Q(i+1,m-i-1)
                if hi-lo<want:
                    roots.append((lo,hi) if sign>0 else (-hi,-lo))
                    continue
        c,d=split(b)
        assert c[-1]==d[0] and c[-1]
        work.extend([(d,2*i+1,2*m),(c,2*i,2*m)])
    return roots,nodes
def count(p):
    return sum(len(isolate(p,sign)[0]) for sign in [1,-1])
def main():
    assert det([[0,1],[1,0]])==-1
    assert discr([1,1,1])==-3 and discr([-1,0,1])==4
    assert count([1,1,1])==0 and count([-3,0,1])==2
    for k,v in rows(5):
        p=disc_poly(k,v)
        e=k*(k-1)
        assert p[e] and all(not a for a in p[:e])
        h=p[e:]
        assert len(h)-1==3*k*k-k
        neg,r=isolate(h,-1,Q(1,10**11))
        pos,s=isolate(h,1,Q(1,10**11))
        assert not neg and len(pos)==(2 if k==5 else 0)
        print('k',k,'disc order',e,'remaining degree',len(h)-1,'nodes',r,s,'positive roots',len(pos))
        print('regularized discriminant',sha256(' '.join(map(str,h)).encode()).hexdigest())
        if pos:
            for u,vv in pos:
                print('isolated in units of 10^-10',u*10**10//1,-(-vv*10**10//1))
            assert 79<pos[0][0]<pos[0][1]<80 and 372<pos[1][0]<pos[1][1]<373
        for r in [-1,0,1]+([200,400] if k==5 else []):
            f=special(k,v,r)
            c=count(f)
            n=3*k-1 if r else 2*k-1
            assert n==len(f)-1 and c==n-2*int(k==5 and r==200)
            print('parameter',r,'degree',n,'real roots',c)
        laguerre=[comb(k,j)*fact(k)//fact(k-j)*(-1)**j for j in range(k+1)]
        assert len(isolate(laguerre,1)[0])==k
    print('All checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
