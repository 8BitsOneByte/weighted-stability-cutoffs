"""The full first failure interval for the binomial weighting, at order ten."""
from binomial import discriminant_in_y,rows,count,sec,isolate,sha256,Q
def check():
    k=10
    v=list(rows(k))[-1][1]
    p=discriminant_in_y(k,v)
    assert len(p)==381 and not any(p[:90])
    h=p[90:]
    assert h[0] and not isolate(h,-1)[0]
    print('degree',len(h)-1,'digest',sha256(' '.join(map(str,h)).encode()).hexdigest())
    roots,nodes=isolate(h,1,Q(1,100))
    roots.sort()
    assert len(roots)==2
    for (lo,hi),a in zip(roots,[41052,122004]):
        assert a<lo<hi<a+1
        print('rational interval',lo,hi)
    for y,b in [(-1,29),(0,19),(1,29),(50000,27),(200000,29)]:
        assert count(sec(k,v,y))==b
        print('section',y,b)
    print('All checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    check()
