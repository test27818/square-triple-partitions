"""Verify the band counts by rational interval arithmetic. No external packages."""
from fractions import Fraction as Q


def log_bounds(a, b=1):
    x = Q(a, b)
    j = 0
    while x > 2:
        x /= 2
        j += 1
    while x < 1:
        x *= 2
        j -= 1

    def reduced_bounds(y):
        z = (y - 1) / (y + 1)
        n = 22
        middle = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(n))
        tail = 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z**2))
        return middle, middle + tail

    lo, hi = reduced_bounds(x)
    low2, high2 = reduced_bounds(Q(2))
    return (lo + min(j * low2, j * high2),
            hi + max(j * low2, j * high2))


def cost(m, k):
    z = k - 1
    low, high = log_bounds(2)
    a, b = log_bounds(m, z)
    c, d = log_bounds(m, m-z)
    return m * low - z * b - (m-z) * d, m * high - z * a - (m-z) * c


def ceil(x):
    return -((-x.numerator) // x.denominator)


def counts(h, k, shift=100, logfactor=4):
    a, b = log_bounds(h + 1)
    target_lo = h + shift + logfactor * a
    target_hi = h + shift + logfactor * b
    left, right = 2*k, 100 * (h+k)
    while left < right:
        middle = (left + right) // 2
        lower, upper = cost(middle, k)
        if lower >= target_hi:
            right = middle
        elif upper < target_lo:
            left = middle + 1
        else:
            raise ArithmeticError("increase the number of terms in log_bounds")
    m = left
    r = m + 2*(k-1)
    assert cost(m, k)[0] >= target_hi
    assert m == 2*k or cost(m-1, k)[1] < target_lo
    return m, r, max(10000, 8*h, ceil(Q(4622, 1000)*(r-1))), max(
        10000, 8*h, ceil(Q(13864, 1000)*(m-1)))


if __name__ == "__main__":
    assert log_bounds(200001, 100000)[1] < Q(15, 100)*Q(4622, 1000)
    assert log_bounds(8)[1] < Q(15, 100)*Q(13864, 1000)
    print("tight (9), h K m t(.02) t(.04)")
    for k0 in (200, 220, 317, 420):
        h0 = 265
        m = counts(h0, k0, 28, 2)[0]
        ts = [max(5000, 25*k0, 8*h0,
                  ceil((m-1)*log_bounds(200001, 100000)[1]/width))
              for width in (Q(17, 100), Q(15, 100))]
        print(h0, k0, m, *ts)
    print("h K r t (adjacent bands, ratio above 2)")
    for k0 in (200, 220, 317, 420):
        h0 = 265
        m = counts(h0, k0)[0]
        print(h0, k0, m, max(5000, 25*k0, 8*h0, ceil(Q(4622, 1000)*(m-1))))
    print("h K m r t3 t1")
    for k0 in (410, 1500, 5000):
        for h0 in (200, 500, 1000, 3000, 5000, 7000, 7500, 10000, 14500, 29000):
            print(h0, k0, *counts(h0, k0))

