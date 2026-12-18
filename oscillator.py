"""Rational check from a Gaussian times polynomials at fixed areal coordinate."""

from flint import fmpq as R, fmpq_poly as F


X = F([0, 1])
s = X + R(1, 3)
f = 1 - 2 * s
c = R(1, 27)
Q = f * s**2
v = -6 * f * s**3


def dy(h):
    return -(s**2) * h.derivative()


def D(h):
    return f * dy(h)


def profiles(n, p, mag, rad):
    m = 3 * (n - 2)
    phi = p * s**m
    tau = rad * s**m
    mu = mag * s**m
    # Integrate the background equations, fixing both integration constants.
    U = R(48 * (n - 2), n) * s**6 * phi

    # In this polynomial calculation integrate in s from zero.
    def primitive(h):
        H = h.integral()
        return H - H(-R(1, 3))

    def divide(h, g):
        a, b = divmod(h, g)
        assert not b
        return a

    delta = primitive(-4 * dy(dy(phi)))
    b = s * primitive(
        divide(U, 2 * s**4)
        + 8 * divide(f * dy(dy(phi)) + (dy(f) / 2 - f * s) * dy(phi), s)
    )
    A = b + 2 * f * delta
    B = b + f * delta
    z = f * s - dy(f) / 2
    a = -(2 * s * tau - dy(tau)) / 8
    k = 2 * z * a + tau * dy(z) / 4

    def potential(J):
        V = f * (J * s**2 - 6 * s**3)
        H = (J - 2) * A * s**2 + 4 * f * B * s**2 - dy(f * B) * s
        H -= 8 * f * (1 - 10 * s + 18 * s**2) * s**3 * dy(phi)
        H += 8 * f * (1 - 8 * s + 13 * s**2) * s**2 * dy(dy(phi))
        H -= 4 * f**2 * (1 - 4 * s) * s * dy(dy(dy(phi)))
        H += f**3 * dy(dy(dy(dy(phi))))
        H -= J * (J - 2) * f * s**4 * mu / 8
        H += (
            divide(tau * V**2, 8 * f)
            + (k - 2 * D(a)) * V
            - a * D(V)
            - D(D(k)) / 2
            + D(D(D(a))) / 2
        )
        return H

    Y = potential(0)
    Z = (potential(1) - potential(-1)) / 2
    W = potential(1) - Y - Z
    assert W == (tau - mu) * f * s**4 / 8
    return W, Z, Y, 2 * Q * s**2 * B


def apply(op, poly):
    a, t = op
    d1 = poly.derivative() - X * poly / c
    d2 = d1.derivative() - X * d1 / c
    return t * poly - a * d2 - a.derivative() * d1 / 2


def solve(rhs):
    # (-c^2 d^2 + 2 c X d)P + rhs = e, with P(0) = 0.
    p = F()
    for k in range(rhs.degree(), 0, -1):
        p[k] = (-rhs[k] + c**2 * (k + 1) * (k + 2) * p[k + 2]) / (2 * c * k)
    return p, rhs[0] - 2 * c**2 * p[2]


def plan(nmax):
    op = [
        (
            X**i * (Q**2)[i],
            2 * X**3 if i == 1 else (X ** (i - 2) * v[i - 2] if i >= 2 else F()),
        )
        for i in range(nmax + 1)
    ]
    P = [X**0]
    E = [c]
    for i in range(1, nmax + 1):
        w = F()
        for j in range(1, i + 1):
            if j <= 6:
                w += apply(op[j], P[i - j])
            if j < i:
                w -= P[i - j] * E[j]
        p, e = solve(w)
        P.append(p)
        E.append(e)
    return op, P, E


def response(base, pars, kinetic=True):
    op, P, E = base
    W, Z, Y, B = profiles(*pars)
    T = []
    d = []
    for i in range(len(E)):
        w = F()
        for j in range(i + 1):
            t = W[j] * X**j
            if j >= 4:
                t -= Z[j - 4] * X ** (j - 4)
            if j >= 8:
                t += Y[j - 8] * X ** (j - 8)
            a = B[j - 6] * X ** (j - 6) if j >= 6 and kinetic else F()
            w += apply((a, t), P[i - j])
            if j:
                if j <= 6:
                    w += apply(op[j], T[i - j])
                w -= T[i - j] * E[j]
            if j < i:
                w -= P[i - j] * d[j]
        p, e = solve(w)
        T.append(p)
        d.append(e)
    assert not any(d[1::2])
    return d[::2]
