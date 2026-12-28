"""Rigorous bounds for the quartic frequency integrals, using python-flint."""
from flint import arb,acb,ctx
from math import factorial
ctx.prec=96
i=acb(0,1)
pi=arb.pi()
A=arb(2)**arb('-.75')*arb('.25').gamma()*(i*pi/8).exp()
B=-i*arb(2)**arb('-.25')*arb('.75').gamma()*(3*i*pi/8).exp()
def square(z):
    return z.real*z.real+z.imag*z.imag
def interval(l,r):
    return (l+r)/2+arb(0,(r-l)/2)
def center_moments(t):
    # R and R' at the center
    z=t.mid()
    h=t.rad()
    v= -z**4/64
    R=A*v.hypgeom_0f1(arb('.75'))+B*z*v.hypgeom_0f1(arb('1.25'))
    Rp=B*v.hypgeom_0f1(arb('1.25'))-z**3/16*(
         A*v.hypgeom_0f1(arb('1.75'))*4/3+B*z*v.hypgeom_0f1(arb('2.25'))*4/5)
    c=t.upper()**2/4
    assert c*h*h<1
    m=(abs(R)+h*abs(Rp))/(1-c*h*h/2)
    f=arb(0,h)
    rem=arb(0,c*h*h*m/2)
    F=R+f*Rp+acb(rem,rem)
    return F,t*F/2+i*(Rp-f*t*t*F/4)

cut=10
jmax=20
def mesh(fine):
    points=[arb(2)**(-36)]
    points.extend(arb(2)**j for j in range(-35,-9))
    for j in range(-9,4):
        lo=arb(2)**j
        count=max(8,fine//(2**(-j))) if j<=0 else 2*fine
        points.extend(lo*(1+arb(k)/count) for k in range(count) if lo*(1+arb(k)/count)<cut)
    points.append(arb(cut))
    assert all(u<v for u,v in zip(points,points[1:]))
    weights=[(2*u).bessel_k(0) for u in points]
    for j,(l,r) in enumerate(zip(points,points[1:])):
        sigma=interval(l,r)
        w=4/pi*(r-l)*sigma.sqrt()*interval(weights[j+1],weights[j])
        # h=.25, h0=.5, Taylor index 60
        tail=arb(0,500*(sigma*arb('.77')).exp()*arb(2)**(-60))
        # d(t) = t + i(.2-.5t), t capped
        tau=sigma if l<arb('1.5') else arb('1.5')
        lam=acb(tau,arb('.2')-tau/2)
        yield sigma,sigma.sqrt(),w,lam,acb(tail,tail)

def estimate(steps,p,squares,qmax):
    E2=qmax**2/2
    scale=[qmax**(m-2)/factorial(m) for m in range(3,jmax+1)]
    us=[((-1)**j)*arb(1)/factorial(2*j+1) for j in range(30)]
    vs=[-us[j]/(2*j+2) for j in range(30)]
    val=[[arb(0),arb(0)] for _ in squares]
    for s,u,w,lam,rem in steps:
        # All parameter boxes share the same frequency grid.
        f,h=center_moments(p*u)
        h=h*u
        Y=[f,h]
        M=p*s
        for n in range(1,31):
            Y.append(M*Y[-1]+i*s*(2*n-1)*Y[-2]/2)
        for k,g2 in enumerate(squares):
            y=g2*s
            z0,z1,z2=acb(0),acb(0),acb(0)
            for j in reversed(range(30)):
                z0=z0*y+vs[j]*Y[j+1]
                z1=z1*y+us[j]*Y[j+1]
                z2=z2*y+vs[j]*Y[j+2]
            z0=z0*s+rem
            z1=z1*(i*u)+rem
            z2=z2*s+rem
            # z0=(T0-F)/g^2 , z1=T1/g , z2=(T2-H)/g².
            U=f+g2*z0
            V=h+g2*z2
            odd= -2*(f*z0.conjugate()).real-g2*square(z0)-qmax*square(z1)
            even=square(V)/2-square(V-lam*U)/(1-E2*square(lam))
            ps=[U,z1,V]
            E=s*u/2
            for m in range(jmax-2):
                ps.append(M*ps[m+1]-E*ps[m]*(g2 if m%2 else 1)+(i*m*s/2)*ps[m-1])
                even-=scale[m]*square(ps[-1])*(g2 if m%2==0 else 1)
            val[k][0]+=w*odd
            val[k][1]+=w*even
    return val
if __name__=='__main__':
    steps=list(mesh(128))
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print('cells',len(steps),flush=True)
    for low in range(1300,2150,20):
        hi=min(low+20,2150)
        p=interval(arb(low)/1000,arb(hi)/1000)
        qmax=arb(min(340,2*(2150-low)))/1000
        squares=[interval(arb(k)/64,arb(k+1)/64) for k in range(4)]
        res=estimate(steps,p,squares,qmax)
        print(low,hi,[(round(float(x.lower()),5),round(float(y.lower()),5)) for x,y in res],flush=True)
        assert all(x>arb('.09') and y>arb('.09') for x,y in res)
