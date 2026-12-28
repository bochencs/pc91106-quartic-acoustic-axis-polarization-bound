"""Additional checks on PC-91106. Run with Python-FLINT and NumPy."""
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb, ctx


def all_parabolas():
    rows = [tuple(map(int, row.split())) for row in
            (Path(__file__).resolve().parent / "envelope.txt")
            .read_text().splitlines()]
    assert rows[0][0] == -12000 and rows[-1][0] == 30000
    values = [rows[0][1]]
    for (a, y), (b, z) in zip(rows, rows[1:]):
        assert 0 < b-a <= 10
        values.extend(y-((y-z)*j//(b-a)) for j in range(1,b-a+1))
        # Test the largest endpoint against the smallest positive residual allowance.
        u = Fraction(max(y,z),10**6)
        x = Fraction(max(abs(a),abs(b)),1000)
        lorentz = 32/(32+5*x*x)
        if b <= 0:
            allowed = min(lorentz, Fraction(1,2), 95/(100+18*x+14*x*x))
            assert max(u-allowed,0)**4*x < Fraction(87,100)**4
        else:
            assert a >= 0 and u < min(lorentz,190/(200+60*x+23*x*x))
    assert len(values) == 42001 and 0 < min(values) and max(values) < 1260000
    assert values.index(max(values)) == 10513 and 150*values[27000] > 10**6
    # All products below have magnitude less than 10^12.
    grid = np.arange(42001,dtype=np.int64)
    required = 800*(np.array(values,dtype=np.int64)+1)
    slack = 10**12
    best = None
    for center in range(20,42000,20):
        a, b, c = values[center-20], values[center], values[center+20]
        j = grid-center
        # The comparison uses curvature 0.2 over the entire table.
        spare = 800*(b+40) + 100*(a+c-2*b) + 20*(c-a)*j + 80*j*j - required
        index = int(spare.argmin())
        if spare[index] < slack:
            slack = int(spare[index])
            best = (center-12000,index-12000)
    assert slack >= 0
    print("Parabola and grid pairs", 2099*42001)
    print("Minimum surplus in units of 1/(800*10^6)", slack, "at (center, t) times 1000", best)


def constants():
    ctx.prec = 128
    pi = arb.pi()
    for m, goal in enumerate((7,13,33)):
        x = arb(m+1)/4
        assert x.gamma()*arb(200)**x/2 < goal
    for m, goal in enumerate((4,"1.78","1.43"),start=1):
        z = pi/(2*m)
        assert (arb(32)/5).root(2*m)*z/z.sin() < arb(goal)
    # Integrate the exterior of the local frequency window.
    h = arb(2)**(-36)
    def first_loss(s):
        return 231*s*s.sqrt()+1089*s**3/64+arb(".34")*1089*s**2
    first = arb("1.2")*(h*first_loss(h)+arb("-17.2").exp()*first_loss(arb(10))/arb("1.42"))
    second = arb("58.8")/arb(".34")**2*(h+arb("-11.6").exp()/arb("1.16"))
    high = arb("58.8")/(arb(".34")**2*arb(".4"))*(arb(34)/64)**21
    assert first < arb(".002") and second < arb(".0041") and high < arb(".0022")
    print("Local frequency losses",first,second,high)
    # Independent axial benchmark at a different detuning, with a dyadic lower sum.
    n = 2**14
    j = 2513*n//1024
    acc = sum((4*n**4 * 2**45)//(4*n**4 + i*i*max((i-j)**2,(i-j-1)**2))
              for i in range(1,32*n+1))
    floor = arb(acc)/(n*2**45)
    print("Axial lower bound at 2513/1024",floor)
    assert arb(2).sqrt()*floor > arb("3.8773")
    base = arb(2).sqrt()*pi*58/100
    compact = arb("3.877")+arb(48)/7*(arb(2)/5)**14
    middle = arb("1.296")*(1+arb("1e-12"))+base+arb(48)/7*(arb(2)/3)**28
    distant = base+arb(2)/3*(arb("1.887")+arb("1e-8")+arb(2)**(-12)/(1-arb(2).root(3)**(-1)))
    assert compact < arb("3.8771") and middle < arb("3.8771") and distant < arb("3.84")
    print("Outer upper bounds",compact,middle,distant)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    all_parabolas()
    constants()
