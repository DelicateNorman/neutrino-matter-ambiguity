"""One explicit ambiguity, including direct evolution of the modified field."""

import numpy as np
from scipy.integrate import solve_ivp
from flint import arb as R, acb as C, ctx

ctx.prec = 180
v = 2.23
z = -2.2205410968246217 + 0.00850478312007366j
e = np.ones(2) / np.sqrt(2)
first = np.array([1, 0], complex)
second = np.array([0, 1], complex)
Z = np.diag([1, -1])
X = np.array([[0, 1], [1, 0]])


def isolate():
    z0 = C(R("-2.22054109682462169082"), R("0.00850478312007365901"))
    b = R(223) / 100
    w = (z0 * z0 + b * b).sqrt()
    sn, cs = (w / 2).sin_cos()
    f = cs - C(0, 1) * (z0 + b) * sn / w
    dw = z0 / w
    g = -sn * dw / 2 - C(0, 1) * (sn / w + (z0 + b) * dw * (cs / (2 * w) - sn / w**2))
    assert abs(f) < R("1e-19") and abs(g) > R("0.47")
    print("Unscaled root residual below 1e-19 and slope modulus above 0.47")


def constant(x, k):
    w = np.sqrt(k * k + v * v + 0j)
    return np.eye(2) * np.cos(w * x / 2) - 1j * np.sin(w * x / 2) / w * (k * Z + v * X)


def P(a):
    return np.outer(a, a.conj()) / np.vdot(a, a)


def factors(x):
    a = P(constant(x, z.conjugate()) @ second)
    b = P((np.eye(2) + (z - z.conjugate()) / (-2 * z) * a) @ constant(x, -z) @ second)
    return a, b


def profile(x):
    p, q = factors(x)
    d = (z - z.conjugate()) * (p + q)
    assert abs(d[0, 1].imag) < 1e-13
    return v - 2 * d[0, 1].real


def evolve(k, c, func):
    Y = np.sqrt(1 - c * c) * X + c * Z

    def rhs(x, u):
        return -0.5j * (
            k[:, None] * (u.reshape(-1, 2) @ Z) + func(x) * (u.reshape(-1, 2) @ Y)
        ).reshape(-1)

    sol = solve_ivp(
        rhs, [0, 1], np.tile(first, len(k)), method="DOP853", rtol=1e-12, atol=1e-14
    )
    assert sol.success
    return sol.y[:, -1].reshape(-1, 2)


def probabilities(k, c, func):
    col = evolve(k, c, func)
    return abs(col @ np.sqrt(np.array([1 + c, 1 - c]) / 2)) ** 2


if __name__ == "__main__":
    isolate()
    k = np.r_[np.linspace(-2, -1, 31), np.linspace(-10, 10, 101)]
    out = evolve(k, 0, profile)
    target = np.array([constant(1, t) @ first for t in k])
    p, q = np.outer(e, e), np.eye(2) - np.outer(e, e)
    for row, t in zip(target, k):
        row[:] = (
            (t - z.conjugate()) / (t - z) * p + (t + z) / (t + z.conjugate()) * q
        ) @ row
    assert abs(out - target).max() < 2e-11
    print(
        "Two complex output components agreed at", len(k), "real samples within 2e-11"
    )
    b = k[:31]
    base = probabilities(b, 0, lambda x: v)
    assert abs(probabilities(b, 0, profile) - base).max() < 1e-10
    rev = abs(probabilities(b, 0, lambda x: profile(1 - x)) - base).max()
    print("Reversal sample gap", format(rev, ".8g"))
    assert rev > 1e-7
    for c in [0.001, 0.002]:
        gap = abs(probabilities(b, c, profile) - probabilities(b, c, lambda x: v)).max()
        assert gap > 1e-6
        print("Tilt", c, "sampled maximum probability difference", format(gap, ".8g"))
    print("Reversal and two tilted controls distinguished")
