"""Finite, outward-rounded certificate for a planar log kernel."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from arith import *
import morse as m
from morse import LO,HI,frac,zero,one
scale=10
def target(data,s,side,K):
    x=LAM*s
    b=exp_di(-x)
    if side:
        a=b/x
    else:
        r=DI(0,ONE)
        n=4096 if x.lo<ONE else 192
        for j in range(n,0,-1):
            r=j/(x+2*j+1-(j+1)*r)
        a=b/(x+1-r)
    out=[a]
    c=b
    for j in range(K):
        out.append((c+(j+side)*out[-1])/s)
        c=c*LAM
    return [z*(scale*(-1)**side)for z in out]
m.target=target
cs=m.fit(None)
spec=m.spectral(cs)
for side in [0,1]:
    row=cs[side]
    g=row[30]*(-1)**(1-side)
    cap=sum(abs(z).hi for z in row[:30])
    tv=sum(z.abs_di().hi for z in spec[side])
    w=sum([z.abs_di()*x.abs_di()**2*exp_di(-x.re*21)/2 for i,(z,x)in enumerate(zip(spec[side],ZV_ALL))if i%2==1 or i>=126],zero)
    print('side',side,'gamma',g.lo/ONE,g.hi/ONE,'cap',cap/ONE,'TV',tv/ONE,'tail',w.hi/ONE)

    assert 1000*g.lo>24*ONE and 1000*g.hi<25*ONE
    assert cap<5*ONE and tv<150*ONE and 10000*w.hi<ONE
m.spec=[[m.mid_spec(s)] for s in spec]
def cells():
    left=F(1,1024)
    while left<F(7,8):
        width=min(left/7,F(7,8)-left)
        yield left+width/2,width/2
        left+=width
    for j in range(4,85):
        yield F(j,4),F(1,8)
def check(side,c,r):
    assert c<22 and r<=F(1,8) and 7*r<=c-F(1,2048)
    order=2 if c in NODES else 0
    row=m.vals_at([None],side,c,r)[0][order:]
    margin=(frac(1,10**10)*frac(r)**(-order)).hi
    def check_part(a,b,depth):
        err=m.err(c+(min(a,0) if order else a),side,order)
        x=DI.iv_frac(a,b)
        y=zero
        for v in reversed(row):
            y=y*x+v
        lower=y.lo-margin-err
        if lower>0:
            if a+c==F(1,1024):
                assert lower>10*ONE
            return lower,1
        assert depth<9,(side,c,r,a,b,lower/ONE)
        z=(a+b)/2
        left,n=check_part(a,z,depth+1)
        right,m2=check_part(z,b,depth+1)
        return min(left,right),n+m2
    return check_part(-r,r,0)
cells=list(cells())
for side in (0,1):
    results=[check(side,c,r) for c,r in cells]
    print('side',side,'initial',len(cells),'final',sum(k for v,k in results),'minimum',min(v/ONE for v,k in results))
