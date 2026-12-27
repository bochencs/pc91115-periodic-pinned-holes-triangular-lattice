from arith import *
h=PI*H_LOW
H=PI*H_HIGH
def mx(vs):
    return max(vs,key=lambda x:x.hi)
def norm(m):
    return mx([sum((abs(z) for z in col),DI_ZERO)for col in zip(*m)])
def check(name,x,y=None):
    print(name, round(x.to_float_high(),9) if x.hi>ONE//100 else x.to_float_high())
    if y is not None: assert x.hi < DI.from_frac(F(y)).lo
def tail():
    assert all(Q_NODE[r].lo*1000>157*ONE and abs(D_NODE[r]).hi<3*ONE for r in RESIDUES)
    check('inverse',norm(INV_PLUS)+norm(INV_MINUS),21)
    check('R',norm(FOURIER_MAT),34)
    # Half line bin masses for the continuous transform of Pi/(s-m)^d.
    W=[[],[]]
    fr=DI_ONE/18
    for j in range(1,16):
        coeff = [P_POLY[31+2*l].abs_di() for l in range(j,16)]
        W[0].append(2*PI**2*fr**2*sum([v*(2*l+1)/2 for l,v in enumerate(coeff)],DI_ZERO))
        W[1].append(2*PI*fr*sum(coeff,DI_ZERO))
    check('P TV',sum([x.abs_di() for x in P_POLY],DI_ZERO),123)
    check('W',mx([sum(w,DI_ZERO)for w in W]),119)
    def inv_flux(k,v,large):
        t=v
        rho=(4*k/(3*(k**2+t**2)))-(H_LOW if large else H_HIGH)
        coeff_max=DI_ONE/(B_CONST*k)
        # |4/3/(k-it)-h| <= 4/3/k when real h<=8/3*k/(k^2+t^2)
        z_b=4/(3*k)
        g=DI_ZERO
        for m in RESIDUES:
            if m==0 and not large:
                continue
            n=m+(36 if large else 0)
            g=g+coeff_max*(1+PI*z_b+abs(D_NODE[m]))/Q_NODE[m]*exp_di(-rho*PI*n)
        if large:
            g=g/(1-exp_di(-rho*PI*36))
        return g
    low=[inv_flux(H_LOW,fr*j,False) for j in range(1,16)]
    high=[inv_flux(H_LOW,fr*j,True) for j in range(1,16)]
    check('B',mx([sum([x*t for x,t in zip(low,w)],DI_ZERO)for w in W]),1500)
    check('D',mx([sum([x*t for x,t in zip(high,w)],DI_ZERO)for w in W]),F(1,10**8))
    check('slow leakage',sum([z.abs_di()*inv_flux(H_LOW,abs(t),True) for t,z in zip(TV,P_POLY)],DI_ZERO))
    low_sum=zero_sum=DI_ZERO
    for m in RESIDUES:
        n=36+m
        for k in (0,1):
            w=sum((P_POLY[j]*LF[0][j]*cexp_cdi(-ZF[0][j]*n)*((-ZF[0][j]-D_NODE[m])**k) for j in range(len(TV))),CDI(0))/Q_NODE[m]
            low_sum+=abs(w.re)
    for t,z in zip(TV,P_POLY):
        rho=4*H_LOW/(3*(H_LOW**2+t**2))-H_LOW
        zero_sum+=z.abs_di()*inv_flux(H_LOW,abs(t),True)*exp_di(-rho*PI*36)
    check('slow tail refined',low_sum+zero_sum,F(55,10**11))
    fast=[inv_flux(H_HIGH,abs(t),True)for t in TV]
    check('fast leakage',mx([sum([z.abs_di()*t for t,z in zip(fast,c)],DI_ZERO)for c in COLS[:30]]),F(7,10**18))
    check('fast TV',mx([sum([x.abs_di() for x in row],DI_ZERO)for row in COLS[:30]]),58)
    for m,n in zip(RESIDUES,RESIDUES[1:]+[36]):
        g=DI.from_int(4)/(n-m)**2
        for v in RESIDUES:
            g=g*4*(sincos_di(KAPPA*(m+n-2*v)/2)[0])**2
        print('seam',m,g.to_float_low())
        assert g.lo*1000>54*ONE
if __name__=='__main__': tail()
