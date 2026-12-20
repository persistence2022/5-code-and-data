import math

import numpy as np

from study_inputs import KNEE, damage


def response(ranges, mass):
    z = ranges / KNEE
    small, big = z * 1.01 < 1, z * .99 > 1
    active = ~(small | big)
    order = np.argsort(-z[active])
    a, w = z[active][order], mass[active][order]
    switches = 1 / a
    c3 = math.fsum(mass[big] * z[big] ** 3) + np.r_[0., np.cumsum(w * a ** 3)]
    c5 = math.fsum(mass[small] * z[small] ** 5) + np.r_[np.cumsum((w * a ** 5)[::-1])[::-1], 0.]

    def scaled(s):
        j = np.searchsorted(switches, s)
        return 1.e-7 * (c3[j] * s ** 3 + c5[j] * s ** 5)

    for s in (0.99, 1.0, 1.01):
        assert abs(scaled(s) / np.sum(mass * damage(ranges * s)) - 1) < 1.e-12
    return scaled


def first_tie(high, low):
    left, right = 0., 0.01
    assert high(1) > low(1) and high(1 - right) < low(1 + right)
    for _ in range(47):
        mid = (left + right) / 2
        if high(1 - mid) > low(1 + mid):
            left = mid
        else:
            right = mid
    return (left + right) / 2


def inverse(curve, value, left, right):
    for _ in range(47):
        mid = (left + right) / 2
        up = curve(mid) < value
        left = np.where(up, mid, left)
        right = np.where(up, right, mid)
    return (left + right) / 2


def frontier(high, low, amplitude, intervals):
    a, b = 1 - amplitude, 1 + amplitude
    assert 0 < amplitude <= .01 and high(a) < low(b)
    assert high(a) > low(a) and high(b) > low(b)
    end = (inverse(high, low(b), a, b) - a) / (b - a)
    x = np.linspace(0., end, intervals + 1)
    v = (b - inverse(low, high(a + (b - a) * x), a, b)) / (b - a)
    v[-1] = 0.
    assert np.all(np.diff(v) <= 1e-10) and 0 < v[0] < .5 and 0 < x[-1] < .5
    return x, v


def probabilities(x, v, triangular=False):
    fx, fv = (2 * x ** 2, 2 * v ** 2) if triangular else (x, v)
    dx = np.diff(fx)
    upper = np.sum(dx * fv[:-1])
    lower = np.sum(dx * fv[1:])
    return (upper + lower) / 2, np.min(fx + fv), (upper - lower) / 2, np.max(dx)

