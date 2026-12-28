"""Check the envelope used in the outer bounds and the axial benchmark."""

from fractions import Fraction as F
from pathlib import Path


def residual_bounds():
    table = Path("envelope.txt")
    data = [tuple(map(int, line.split())) for line in table.read_text().splitlines()]
    assert data[0][0] == -12000 and data[-1][0] == 30000
    for (a, u), (b, v) in zip(data, data[1:]):
        assert a < b and a*b >= 0 and min(u, v) > 0
        k = F(max(u, v), 10**6)
        t = F(max(abs(a), abs(b)), 1000)
        lorentz = 1 / (1 + F(5, 32)*t*t)
        if b <= 0:
            negative = min(F(1, 2), 190 / (200 + 36*t + 28*t*t))
            excess = k - min(negative, lorentz)
            assert excess <= 0 or excess**4*t < F(87, 100)**4
        else:
            positive = 190 / (200 + 60*t + 23*t*t)
            assert k < min(positive, lorentz)
    # For t >= 30 each denominator after division by t^2 decreases.
    t = F(30)
    assert 6/t**2 < min(190/(200+60*t+23*t*t), 1/(1+F(5,32)*t*t))
    print(len(data)-1, "interpolation cells certified")


def benchmark():
    # Right endpoint for t^2, larger absolute endpoint for (t - 157/64)^2.
    n = 16384
    k = 157*n//64
    lower = sum((2**48 * 4*n**4) // (4*n**4 + i*i*max((i-k)**2, (i-1-k)**2))
                for i in range(1, 32*n+1))
    assert F(lower, 2**48*n) > F(27417, 10000)
    assert 2*F(27417, 10000)**2 > F(38773, 10000)**2
    # The compact tail and the annular tail.
    assert F(48, 7)*F(2, 5)**14 < F(1, 50000)
    assert F(48, 7)*F(2, 3)**28 < F(9, 100000)
    # sqrt(2) < 1.41422, pi < 355/113.
    baseline = F(2, 3)*F(87, 100)*F(355, 113)*F(141422, 100000)
    assert baseline + F(12961, 10000) < F(3877, 1000)
    assert baseline + F(2, 3)*F(194, 100) < F(3877, 1000)
    print("axial lower sum", lower, "/", 2**48*n)


if __name__ == "__main__":
    assert __debug__
    residual_bounds()
    benchmark()
