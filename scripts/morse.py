"""Finite interpolation and proofs of positivity for a range of Morse potentials."""
from arith import *
from functools import lru_cache
import sys
from time import monotonic

N=112
HI=PI*H_HIGH
LO=PI*H_LOW
sqpi=PI.sqrt()
sqL=LAM.sqrt()
zero,one=DI_ZERO,DI_ONE
def frac(a,b=1):
    return DI.from_frac(F(a,b))
def widen(v,e):
    return DI(v.lo-e.hi,v.hi+e.hi)
def mills(x):
    # exp(x*x) erfc(x). Remainder certificates use only interval operations.
    if x.hi<0:
        return 2*exp_di(x*x)-mills(-x)
    if x.lo>2*ONE:
        a=DI(0,(1/x).hi) # each inverse denominator is bounded by 1/x
        for j in range(96,0,-1):
            a=1/(x+j*a/2)
        return a/sqpi
    assert abs(x).hi < 3*ONE
    x2=2*x*x
    t=x
    u=x
    for k in range(1,96):
        t=t*x2/(2*k+1)
        u=u+t
    return exp_di(x*x)-2/sqpi*widen(u,abs(t))
def mkS(A):
    # Sum through squared length 400. The remaining annuli start at r=20.
    s=zero
    for k,c in counts.items():
        r=frac(k).sqrt()
        s+=r*exp_di(-A*(r-1))*c
    return s/6+DI(0,frac(1,10**25).hi)
counts={}
for x in range(-25,26):
    for y in range(-25,26):
        m=x*x+x*y+y*y
        if 0<m<=400:
            counts[m]=counts.get(m,0)+1
def moments(A,s,side,K):
    # Unsigned moments t^k against exp(A) times Gaussian density at s.
    y=A/(2*sqL)
    u=s+(A/(2*LAM))**2
    X=exp_di(A-LAM*u)
    if side==0:
        x=(s*LAM).sqrt()
        a,b=mills(x-y),mills(x+y)
        M=[X*(a-b)/2,A*X*(a+b)/(4*s.sqrt())]
        boundary=A*X*sqL/(2*sqpi)
        for k in range(1,K):
            M.append(((2*k-1)*M[k]/2+A**2*M[k-1]/4+boundary)/s)
            boundary=boundary*LAM
        return M
    x=(u*LAM).sqrt()
    c=A*X/(2*sqpi*LAM**2)
    M=[c*(x+sqpi*mills(x)/2)/(u*u.sqrt())]
    boundary=c*LAM*sqL
    for k in range(K):
        M.append(((2*k+3)*M[k]/2+boundary)/u)
        boundary=boundary*LAM
    return M
def target(data,s,side,K):
    A,d1,d2=data
    positives=moments(2*A,s,side,K)
    negatives=moments(A,s,side,K)
    return [(d1*x-2*d2*y)*(-1)**side for x,y in zip(positives,negatives)]
def mul(matrix,vector):
    return [sum((a*b for a,b in zip(row,vector)),zero)for row in matrix]
def add(v,u,sign=1):
    return [a+sign*b for a,b in zip(v,u)]
def muladd(v,u,scale):
    return [a+scale*b for a,b in zip(v,u)]
def fit(data):
    def source(side):
        vals=[]
        for n in NODES:
            a,z=target(data,frac(n),side,1)
            fac=exp_di(n*HI)/Q_NODE[n]
            vals.extend((fac*a,fac*(-z+(HI-D_NODE[n])*a)))
            if n==1:
                mass=(z-LO*a)*exp_di(LO)/Q_NODE[1]
        return vals,mass
    x,a=source(0)
    y,b=source(1)
    m=11*(a+b)/25
    gamma=3*(a-b)/500
    p=mul(INV_PLUS,muladd(add(x,y),[v[0] for v in FOURIER_MAT],2*m))
    q=mul(INV_MINUS,muladd(add(x,y,-1),[v[30]for v in FOURIER_MAT],2*gamma))
    return [[m,zero]+[(x+sgn*y)/2 for x,y in zip(p,q)]+[-sgn*gamma]for sgn in (1,-1)]
def spectral(cs):
    specs=[]
    for row in cs:
        slow=[z*row[30] for z in P_POLY]
        fast=[sum((z*u for z,u in zip(col,row)),CDI(0)) for col in zip(*COLS[:30])]
        specs.append((slow,fast))
    return [[term for kind in range(2)for j in range(63)for term in (
        specs[side][kind][j],specs[1-side][kind][j]*LF[kind][j])]for side in (0,1)]
def check_point():
    for k in [4,6,8]:
        A=frac(k)
        data=(A,mkS(A),mkS(2*A))
        cs=fit(data)
        print(k,[x.to_float_mid()for x in data])
        for row in cs:
            print(row[0].to_float_mid(),row[30].to_float_mid(),sum(abs(x).to_float_high()for x in row),max(x.rad_di().to_float_high()for x in row))
        spec=spectral(cs)
        for side in (0,1):
            print('spectral max rad',max(z.re.rad_di().to_float_high() for z in spec[side]))
            for n in [16,21,25]:
                cap=sum([z.abs_di()*abs(x.abs_di())**2*exp_di(-x.re*n)/2 for i,(z,x)in enumerate(zip(spec[side],ZV_ALL))if i%2==1 or i>=126],zero)
                print(n,cap.to_float_high())
if __name__=='__main__' and 'test' in sys.argv: check_point()
# Coefficient bounds on [4,8] by interpolation at Chebyshev points.
# All signed coefficients use the fixed grid of arith.py.
def angles():
    tab=[sincos_di(PI*j/(2*N))[1] for j in range(4*N)]
    points=[tab[2*j+1] for j in range(N)]
    dct=[[tab[(2*j+1)*k%(4*N)] for j in range(N)]for k in range(1,N)]
    return points,dct
points,dct=angles()
dct_mid=[[(z.lo+z.hi)//2 for z in row]for row in dct]
dct_err=max(z.rad_di().hi for row in dct for z in row)
def interpolation_margin(values):
    # |d²/dtheta²| for cosine interpolant, times max angular chord error
    v=[(x.lo+x.hi)//2 for x in values]
    e=2*(sum(x.rad_di().hi for x in values)+up_div(sum(abs(x)for x in v)*dct_err,ONE))
    total=0
    for k,row in enumerate(dct_mid,1):
        total+=k*k*(e+up_div(2*abs(sum(a*b for a,b in zip(v,row))),ONE))
    # sup |p''| times (pi/N)^2/8, and interpolation error e-10
    return up_div(total*10,8*N**3)+frac(1,10**10).hi
def bound(v):
    e=interpolation_margin(v)
    return DI(min(t.lo for t in v)-e,max(t.hi for t in v)+e)
def basis():
    assert mkS(frac(4)).hi*100<114*ONE and mkS(frac(8)).hi*100<101*ONE
    data=[]
    cs=[]
    waves=[]
    for t in points:
        A=6+2*t
        row=A,mkS(A),mkS(2*A)
        data.append(row)
        z=fit(row)
        cs.append(z)
        waves.append(spectral(z))
    for side in [0,1]:
        co=[bound([x[side][j]for x in cs])for j in range(31)]
        g=co[30]*(-1)**(1-side)
        cap=sum(abs(z).hi for z in co[:30])
        print('side',side,'gamma',g.lo/ONE,g.hi/ONE,'cap',cap/ONE)
        assert g.lo*100>8*ONE and g.hi*100<15*ONE and cap<150*ONE
        spec=[CDI(bound([x[side][j].re for x in waves]),bound([x[side][j].im for x in waves])) for j in range(len(ZV_ALL))]
        for s in [0,16,21,25]:
            w=sum([z.abs_di()*x.abs_di()**2*exp_di(-x.re*s)/2 for i,(z,x)in enumerate(zip(spec,ZV_ALL))if i%2==1 or i>=126],zero)
            print('tail',s,w.hi/ONE)
            if s==16: assert 10*w.hi<ONE
            if s==21: assert 1000*w.hi<3*ONE
        print('spectral TV',sum(u.abs_di().hi for u in spec)/ONE)
        assert sum(u.abs_di().hi for u in spec)<2000*ONE
    return data,waves
if __name__=='__main__' and 'fit' in sys.argv:
    data,waves=basis()
DEG=20
def kernel(data,s,side):
    vals=target(data,s,side,DEG)
    return [((-1)**i)*z/math.factorial(i) for i,z in enumerate(vals)]
def sequence(Z,s):
    z=cexp_cdi(-Z*s)
    out=[z]
    for k in range(1,DEG+1):
        z=-(z*Z)/k
        out.append(z)
    return out
def midpoint(w):
    return tuple((x.lo+x.hi)//2 for x in w)
def mid_spec(row):
    v=[z.re for z in row]+[-z.im for z in row]
    return midpoint(v),sum(z.rad_di().hi for z in v)
def mid_ker(row):
    v=[z.re for z in row]+[z.im for z in row]
    m=midpoint(v)
    return m,max(abs(c)for c in m),max(z.rad_di().hi for z in v)
def vals_at(data,side,center,rad):
    s=frac(center)
    q=[[z/math.factorial(i) for i,z in enumerate([LO**k for k in range(DEG+1)])]]
    ex=exp_di(LO*s)
    decay=[x*ex for x in q[0]]
    wav=[mid_ker(t) for t in zip(*(sequence(z,s)for z in ZV_ALL))]
    out=[]
    for args,row in zip(data,spec[side]):
        v=kernel(args,s,side)
        values=[]
        w,r=row
        for j,(x,xmax,xrad) in enumerate(wav):
            t=sum((decay[k]*v[j-k]for k in range(j+1)),zero)
            yy=sum(a*b for a,b in zip(w,x))
            eps=r*xmax+2000000*ONE*xrad
            est=DI((yy-eps)//ONE,up_div(yy+eps,ONE))
            values.append((t-est)*(-1)**side)
        out.append(values)
    return out
def err(s,side,mult):
    # Interval for variation due to the infinite correction, after scaling
    # by exp(LO*s). j-th derivative divided by j!, j=0,1,2.
    j=mult
    x=frac(s)
    slow=frac(18,10**11)*119*(3**j+frac(35,10)*13**j)
    fast=frac(6,10**6)*58*(3**j*exp_di(-frac(62,100)*x)+frac(22,10)*8**j*exp_di(-frac(11,10)*x))
    return ((slow+fast)/math.factorial(j)).hi
def poly_lower(rows,center,rad,side,order):
    z=frac(rad)
    # coefficient-wise bound on interpolation margin in A, no n-fold
    # interpolation error for the truncation since summing absolute DCT.
    R=frac(1,10**8)*z**(-order)
    margin=R.hi
    for vals in reversed(list(zip(*rows))[order:]):
        margin=interpolation_margin(vals)+up_div((margin-R.hi)*z.hi,ONE)+R.hi
    shifted=[[x for x in row[order:]] for row in rows]
    return margin,shifted
def prove_one(data,side,center,rad):
    contact=(center in NODES or (side==1 and center==0))
    m=int(contact)*(1 if center==0 else 2)
    rows=vals_at(data,side,center,rad)
    mrg,L=poly_lower(rows,center,rad,side,m)
    assert 7*rad <= center+(F(3,20) if side else F(-1,8)) and rad <= F(1,8)
    lower=[]
    def cover(a,b,d):
        x=DI.iv_frac(a,b)
        e=err(center+(min(a,0) if m else a),side,m)
        best=None
        for row in L:
            c=zero
            for cf in reversed(row): c=c*x+cf
            value=c.lo-e-mrg
            if value<=0 and d<6:
                mid=(a+b)/2
                cover(a,mid,d+1);cover(mid,b,d+1)
                return
            if best is None or value<best: best=value
        lower.append(best)
    cover(-rad if center else F(0),rad,0)
    assert min(lower)>0
    ans=(side,center,rad,m,min(lower)/ONE,len(lower),mrg/ONE)
    print(*ans,flush=True)
    return ans
def cells(side):
    # first expand dyadic short intervals starting at zero for Fourier
    # and at 1/4 for spatial. All integer contacts are centers.
    left=F(0) if side else F(1,4)
    if side:
        yield (0,F(1,64))
        left=F(1,64)
    while left<F(7,8):
        r=min((left+(F(3,20)if side else F(-1,8)))/9,F(1,16))
        w=min(2*r,F(7,8)-left)
        yield left+w/2,w/2
        left+=w
    for j in range(4,85):yield F(j,4),F(1,8)
def runjob(job):
    side,x,r=job
    return prove_one(data,side,x,r)
if __name__=='__main__' and 'fit' not in sys.argv and 'test' not in sys.argv:
    data,waves=basis()
    spec=[[mid_spec(w[side]) for w in waves]for side in [0,1]]
    jobs=[(side,c,r)for side in [0,1]for c,r in cells(side)]
    if 'short' in sys.argv:
        jobs=[jobs[0],(1,0,F(1,64)),(0,1,F(1,8)),(1,F(7,2),F(1,8)),(0,F(21),F(1,8))]
    import multiprocessing as mp
    with mp.get_context('fork').Pool(4)as pool:
        results=pool.map(runjob,jobs,chunksize=1)
    print('minimum',min(results,key=lambda r:r[4]))
    assert all(x[4]>0 for x in results)
