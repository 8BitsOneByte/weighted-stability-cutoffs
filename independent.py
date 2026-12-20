"""Independent check via integer multichains, power sums and exact polynomial isolation."""
import sympy as S
from fractions import Fraction as Q
from math import factorial as fac,comb
from hashlib import sha256
from pathlib import Path
import sys
def chains(last):
    n=2*last
    a=[[1]*(n+1)]
    for k in range(1,last+1):
        b=[]
        for d in range(k+1):
            p=[0]
            for j in range(1,n+1):
                g=p[-1]
                if d<k:g+=j*j*a[d][j]
                if d:g+=j*a[d-1][j]
                p.append(g)
            b.append(p)
        a=b
        yield k,a

def coeff(k,d,p):
    # Expand the power series with the change x = t/(1+t).
    for j in range(2*k):
        yield sum((-1)**(j-s)*comb(k-d+1+j,j-s)*p[s+1] for s in range(j+1))

def finite():
    t,y=S.symbols('t y')
    digest=sha256()
    discs=[]
    for k,a in chains(63):
        p=0
        F=G=H=0
        for d,s in enumerate(a):
            m=list(coeff(k,d,s))
            assert m[0]==comb(k,d)
            assert min(m)>0
            if k<=5:
                p+=S.Poly.from_list(m[::-1],gens=t).as_expr()*(-y*t)**d*(fac(k)//fac(k-d))
            if k>=5:
                # Ordinary and Euler derivatives at s=1, unscaled integers.
                b=16*4**k
                x=j1=j2=0
                r=1
                for i,u in enumerate(m):
                    h=u*r*b**(2*k-1-i)
                    x+=h
                    j1+=h*(d+i)
                    j2+=h*(d+i)**2
                    r*=7
                z=(-3)**d*(fac(k)//fac(k-d))*k**(2*k-2*d)
                F+=x*z
                G+=j1*z
                H+=(j2-j1)*z
        if k<=5:
            f=S.Poly(p,t)
            h=S.Poly(f.discriminant(),y)
            g,r=S.div(h,S.Poly(y**(k*k-k),y))
            assert r.is_zero and g.eval(0)!=0
            coeffstring=' '.join(map(str,g.all_coeffs()[::-1]))
            discs.append(sha256(coeffstring.encode()).hexdigest())
            I=g.intervals(eps=S.Rational(1,10**14))
            assert len(I)==2*int(k==5)
            if I:
                for ((lo,hi),m),base in zip(I,[799767386162,3726508281720]):
                    assert m==1 and base<lo*10**10<=hi*10**10<base+1
            for u in [-1,0,1]+([200,400] if k==5 else []):
                q=S.Poly(p.subs(y,u),t)
                r=q.intervals()
                assert all(m==1 for z,m in r)
                assert len(r)==q.degree()-2*int(k==5 and u==200)
                if k==5 and u==200:
                    point=S.Rational(1,1500)
                    e=q.eval(point);b1=q.diff().eval(point);b2=q.diff().diff().eval(point)
                    assert S.Rational(26,1000)<e<S.Rational(27,1000)
                    assert -56<b1<0 and b2>2000000
            print('multichain discriminant',k,g.degree(),I,discs[-1],flush=True)
        if k>=5:
            den=k**(2*k)*(16*4**k)**(2*k-1)
            assert 200*(G*G-F*H)<-den*den
            for value in (F,G,H):
                r=Q(value,den)
                digest.update((str(r.numerator)+'/'+str(r.denominator)+'\n').encode())
            if k%10==0:print('verified through',k,flush=True)
    assert discs==[l.split()[-1] for l in Path('runs/disc1.txt').read_text(encoding='utf-8-sig').splitlines()
                   if l.startswith('regularized')]
    assert digest.hexdigest()=='7408f4d538caaba12fdb2c5fe104f7451b9ab9bb95f554fb4086a8f47793f6e6'
    print('all orders 5 to 63',digest.hexdigest(),flush=True)

def polynomial():
    # Evaluate the truncated polynomials on 53 reciprocal integers,
    # then use Newton divided differences to recover the coefficients.
    # For m=2, compute the d-subset expectation by its factorial moments.
    D=26
    X=[Q(1,b) for b in range(64,117)]
    data=[]
    for h in X:
        k=int(1/h)
        R=[0,0,0]
        for d in range(D+1):
            weight=Q((-3)**d*comb(k,d)**2*fac(d),k**(2*d))
            ratio=sum(Q(comb(d,i),3**i*comb(k,i)) for i in range(d+1))
            extra=weight*ratio*Q(7,12*2**d)
            R[0]+=weight+extra
            R[1]+=d*weight+(d+1)*extra
            R[2]+=d*(d-1)*weight+(d+1)*d*extra
        data.append(R)
    for j,values in enumerate(zip(*data)):
        new=[values[0]]
        while len(values)>1:
            r=len(new)
            values=[(v-u)/(X[i+r]-X[i]) for i,(u,v) in enumerate(zip(values,values[1:]))]
            new.append(values[0])
        coef=[new[-1]]
        for i in range(len(new)-2,-1,-1):
            coef=[u-X[i]*v for u,v in zip([new[i]]+coef,coef+[0])]
        lo=hi=coef[0]
        for i,x in enumerate(coef[1:],1):
            lo+=min(0,x/64**i)
            hi+=max(0,x/64**i)
        L=[167285,-214812,350464];U=[179948,-214063,363069]
        assert L[j]<lo*10**6<=hi*10**6<U[j]
        print('independent derivative bounds',j,L[j],U[j])
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(50000)
    polynomial()
    finite()
    print('All independent checks passed.')
