"""Certified cubic envelope for PC-91106. Python-flint and NumPy, no external input."""

from flint import arb, ctx
import numpy as np

ctx.prec = 96


def slope(u, p):
    return ((1+2*u)**2*p**3 + (28*u*u+12*u-10)*p*p
            + (140*u*u-100*u+5)*p + 20*u*(1-7*u))


def critical_box(m):
    if 7*m**3 >= 1:
        return arb(0)
    u = m**3
    lo, hi = arb(0), arb(1)
    for _ in range(25):
        mid = (lo+hi)/2
        value = slope(u, mid)
        if value > 0:
            lo = mid
        else:
            assert value < 0
            hi = mid
    return lo.union(hi)


def curvature_bounds():
    maxima = [0.0]*7
    bounds = [arb(n)/100 for n in (52,30,80,50,200)]
    grid = 4096
    previous = critical_box(arb(0))
    for i in range(grid):
        a, b = arb(i)/grid, arb(i+1)/grid
        m = a.union(b)
        u = m**3
        k = 1+2*u
        if 7*a**3 < 1:
            current = critical_box(b)
            p = previous.union(current)
            previous = current
            z = p*k*k + 12*u*(1-u)
            numerator = 6*u*(1-2*p-p*p/3)+3*p-p*p
            value = m*numerator/(6*k**3*(1+p)**3)
            e = k*p*p+(20*u-8)*p+3-30*u
            h = k*p*p+(28*u-13)*p+10-70*u
            j = (k*k*p**3+(44*u*u+12*u-23)*p*p
                 +(364*u*u-324*u+35)*p-700*u*u+180*u-5)
            l = (k**3*p**4+(64*u**3+68*u*u-28*u-23)*p**3
                 +(272*u**3+76*u*u-392*u+35)*p*p
                 +(1792*u**3-2212*u*u+380*u-5)*p
                 -2520*u**3+840*u*u-30*u)
            assert l > 0
            first = -2*e/(k**5*(1+p)**4)
            second = (-48*h+18*j*j/l)/(k**7*(1+p)**5)
            vals = [value, m**5*first, m**9*second, -m*z*first/12, m*z*z*second/144]
            power4 = 12**4*z*numerator**4/(12*k**12*(1+p)**12)
            if not z < 48*m**4:
                assert power4.abs_upper() < (arb(202)/100)**4
                maxima[6] = max(maxima[6],float(power4.abs_upper())**.25)
            assert power4.abs_upper() < (arb(36)/10)**4
            maxima[5] = max(maxima[5],float(power4.abs_upper())**.25)
            for s,v in enumerate(vals):
                assert v.abs_upper() < bounds[s]/10
                maxima[s] = max(maxima[s],float(v.abs_upper()))
        if 7*b**3 >= 1:
            power4 = 72**4*(1-u)*u**5/k**12
            assert power4.abs_upper() < (arb(36)/10)**4
            maxima[5] = max(maxima[5],float(power4.abs_upper())**.25)
    for i in range(grid//2):
        if 9*(i+1)<grid:
            continue
        t = arb(i)/grid
        z = t.union(t+1/arb(grid))
        c = 1-2*z
        root = (z**4*c**5).abs_upper().root(3)
        first = (z**5*c**7).abs_upper().root(3)
        vals = [root, 2*first*(2-9*z),20*z*z*(3*z-1)*(9*z-1)*c**3,
                2*root*(3*z-1)*(2-9*z),20*root*(3*z-1)**3*(9*z-1)]
        for s,v in enumerate(vals):
            assert v.abs_upper() < bounds[s]/10
            maxima[s] = max(maxima[s],float(v.abs_upper()))
    print('diagnostic upper bounds',maxima)


def maximum_samples():
    """Bracket every maximizer independently. Floating guesses only determine the trial intervals."""
    indices = np.arange(-21000, 81001, dtype=np.int64)
    q = indices / 1000.
    internal = 49*indices**3 < -216*10**9
    root = np.maximum(q, 0)**.5 + 1.
    for _ in range(16):
        root -= (root**3-q*root-1)/(3*root**2-q)
    x = q[internal]
    lo = root[internal]
    hi = np.full_like(lo, 7**(-1/3))
    for _ in range(50):
        m = (lo+hi)/2
        u = m**3
        p = 12*(u*u-u-x*m**4)/(1+2*u)**2
        left = (p < 1) & (slope(u,p)>0)
        lo = np.where(left, m, lo)
        hi = np.where(left, hi, m)
    root[internal] = (lo+hi)/2
    scale = 2**44
    result = np.empty_like(indices)
    for j, center in enumerate(np.rint(scale*root).astype(np.int64)):
        i = int(indices[j])
        q = arb(i)/1000
        a, b = arb(int(center)-4)/scale, arb(int(center)+4)/scale
        assert a > 0
        m = a.union(b)
        u = m**3
        if 49*i**3 < -216*10**9:
            p = 12*(u*u-u-q*m**4)/(1+2*u)**2
            assert p > 0 and p < 1 and 7*u < 1
            for edge, sign in ((a,1),(b,-1)):
                y = edge**3
                z = 12*(y*y-y-q*edge**4)/(1+2*y)**2
                assert sign*slope(y,z) > 0
            value = m*(6*u*(1-2*p-p*p/3)+3*p-p*p)/(6*(1+2*u)**3*(1+p)**3)
        else:
            assert a**3-q*a < 1 and b**3-q*b > 1
            value = m**4/(1+2*u)**3
        upper = int((value*10**9).upper().ceil().unique_fmpz())
        assert value*10**9 > upper-2 and 0 < upper < 52*10**6
        result[j] = upper
    print('certified scalar samples',len(result),int(result.max()))
    return result


def midpoint_weights():
    k = np.empty(12000,dtype=np.int64)
    w = np.empty_like(k)
    mass = arb(0)
    for i in range(len(k)):
        h = arb(2*i+1)/2000
        a = 2*h.cosh()
        c = 1/a.root(3)
        q = c**2*10**10
        y = c**5*10**10
        k[i] = int(q.lower().floor().unique_fmpz())
        w[i] = int(y.upper().ceil().unique_fmpz())
        assert q < int(k[i])+2 and y > int(w[i])-2
        assert 0 <= k[i] <= 6300000000 and 0 < w[i] <= 3150000000
        mass += 1/(a*a.sqrt())
    assert mass/1000 < arb('0.4239')
    print('mass midpoint',mass/1000)
    return k,w


def integrate(indices, samples, k, w):
    result = np.empty_like(indices)
    for j, i in enumerate(indices):
        # Interpolate in q. The downward rounding of k changes M by less than 1e-9.
        bins, frac = np.divmod(i*k,10**10)
        a = samples[bins+21000]
        b = samples[bins+21001]
        m = a+((b-a)*frac+10**10-1)//10**10
        # Each summand is now rounded up at scale 10**15.
        total = int(((m*w+9999)//10000).sum())
        # Integral uses midpoint step 1/1000, factor 72. Return millionths.
        result[j] = (72*total+10**12-1)//10**12 + 2
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    curvature_bounds()
    samples = maximum_samples()
    k,w = midpoint_weights()
    negative = np.arange(-32000,-11999,50)
    kn = integrate(negative,samples,k,w)+220
    assert all(max(int(v),int(next_v))**4 * abs(int(i)) < 1000*870000**4
               for i,v,next_v in zip(negative,kn,kn[1:]))
    positive = np.arange(15000,128000,100)
    kp = integrate(positive,samples,k,w)
    assert all(int(v)*(int(i)+100)**2 < 6*10**12 for i,v in zip(positive,kp))
    print('intermediate tails',float(np.max(np.maximum(kn[:-1],kn[1:])*(-negative[:-1]/1000)**.25)/1e6),
          float(np.max(kp*((positive+100)/1000)**2)/1e6))
    t = np.r_[np.arange(-12000,-3010,10),np.arange(-3010,12010),np.arange(12010,30001,10)]
    height = integrate(t,samples,k,w)+np.where((t>=-3010)&(t<=12010),1,9)
    # At the two mesh transitions the longer adjacent interval also needs nine millionths.
    height[(t==-3010)|(t==12010)] += 8
    print('table',len(t),int(t[height.argmax()]),int(height.max()))
    np.savetxt('envelope.txt',np.column_stack([t,height]),fmt='%d')
