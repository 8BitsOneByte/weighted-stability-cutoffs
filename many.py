"""Rational checks on the constants and identities in Section 5.

The complex-analytic argument itself is in the proof of Theorem 7.
"""
from fractions import Fraction as Q
from math import comb, factorial as fac, prod

def fall(n,j):
    return fac(n)//fac(n-j)

def identities(n):
    for k in range(1,n+1):
        c=[Q((-3)**j*fall(k,j)**2,fac(j)*k**(2*j)) for j in range(k+1)]
        # Reverse the Laguerre coefficients and apply the change of variable.
        z=[Q(fac(k)*(-3)**k,k**(2*k))*Q(comb(k,i)*k**(2*i),fac(i)*(-3)**i)
           for i in range(k+1)][::-1]
        assert c==z and c[1]==-3
        assert 9-2*(c[2] if k>=2 else 0)==Q(18,k)-Q(9,k**2)
        for d in range(k+1):
            deriv=c[d]*sum(Q(fall(d,j),3**j*fall(k,j)) for j in range(d+1))/2**d
            actual=Q((-3)**d,2**d*fac(d))*Q(fall(k,d),k**d)*sum(
               Q(fall(d,i), (3*k)**i)*prod(1-Q(j,k) for j in range(i,d))
               for i in range(d+1))
            assert deriv==actual

def bounds():
    k=1500
    R=Q(k,20)
    assert R/(3*(Q(k,6)-R))==Q(1,7)
    assert 3*R*Q(4,9)**k<Q(1,2)
    z=Q(3,20)
    assert 1+z+z**2/(2*(1-z))<Q(7,6)
    assert Q(7,6)*Q(10,7)*Q(9,16)==Q(15,16)
    assert Q(12,7)*(54*R+k+3)*Q(15,16)**k<Q(1,100)
    assert Q(k+1,k)*Q(15,16)<1
    assert Q(1,6)+Q(1,100)<Q(1,5)
    assert (Q(3,8)*2*Q(18,20))**2<3*Q(39,100)**2
    # exp(4) > 50, 3 < pi < 22/7, hence log(s) <= 4 at s=50.
    assert sum(Q(4**i,fac(i)) for i in range(9))>50
    assert Q(585,1000)*50+4+Q(22,7)+Q(1,4)<Q(3,4)*50
    assert Q(585,1000)+Q(1,50)<Q(3,4)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions required")
    bounds()
    identities(32)
    print("All Section 5 constants and test identities passed.")
