"""Independent simultaneous-pole construction in high precision."""

import mpmath as m

m.mp.dps = 65
j = m.j
v = m.mpf("2.23")
I = m.eye(2)
Z = m.diag([1, -1])
X = m.matrix([[0, 1], [1, 0]])


def H(k, u):
    return (k * Z + u * X) / 2


def U(x, k):
    return m.expm(-j * x * H(k, v))


def f(k):
    w = m.sqrt(k * k + v * v)
    return m.cos(w / 2) - j * (k + v) * m.sin(w / 2) / w


z0 = m.mpc("-2.22054109682462169082", "0.00850478312007365901")
z = m.findroot(f, z0)
p = [z, -m.conj(z)]


def sharp(M):
    return M.transpose_conj()


def jd(x, k):
    V = m.matrix(2)
    Vx = m.matrix(2)
    for i in range(2):
        e = U(x, m.conj(p[i]))[:, 1]
        V[:, i] = e
        Vx[:, i] = -j * H(m.conj(p[i]), v) * e
    A = sharp(V) * V
    B = sharp(Vx) * V + sharp(V) * Vx
    for i in range(2):
        for h in range(2):
            den = m.conj(p[h]) - p[i]
            A[i, h] /= den
            B[i, h] /= den
    Y = -V * A**-1
    Yx = (-Vx - Y * B) * A**-1
    J = Y * sharp(V)
    Jx = Yx * sharp(V) + Y * sharp(Vx)
    C = m.diag([1 / (k - t) for t in p])
    D = I + Y * C * sharp(V)
    Dx = Yx * C * sharp(V) + Y * C * sharp(Vx)
    w = v - 2 * J[0, 1]
    E = j * Dx + D * H(k, v) - H(k, w) * D
    return w, -2 * Jx[0, 1], D, m.norm(E)


print("pole", m.nstr(z, 35))
print("pole center discrepancy", m.nstr(abs(z - z0), 7))
assert abs(z - z0) < m.mpf("1e-18")
samples = [jd(m.mpf(x) / 16, m.mpc("-2.19", "0.007")) for x in range(17)]
print("max gauge error", m.nstr(max(t[3] for t in samples), 6))
print("max imaginary W", m.nstr(max(abs(t[0].imag) for t in samples), 6))
print("W(1/2)", m.nstr(samples[8][0].real, 18))
print("max sampled derivative", m.nstr(max(abs(t[1]) for t in samples), 10))
for t in samples:
    assert (
        t[3] < m.mpf("1e-56")
        and abs(t[0].imag) < m.mpf("1e-56")
        and abs(t[1]) < m.mpf(".16")
    )
for k in [-4, -2, -1, 0, 1, 3]:
    F = jd(1, k)[2]
    E = (I + X) / 2
    goal = (k - z.conjugate()) / (k - z) * E + (k + z) / (k + z.conjugate()) * (I - E)
    assert m.norm(F - goal) < m.mpf("1e-57")
assert abs(samples[8][0].real - v) > 0.001
print("endpoint D at six k: error below 1e-57")
