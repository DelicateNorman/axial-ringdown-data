"""Check the classical mixed-degree obstruction and the degree-eight diagnostic."""

from sympy import Matrix, symbols, factor, diff, Rational

s, m, t = symbols("s m t")
N = m / 3 + 2
f = 1 - 2 * s
V = s**2 * f
d = diff(V, s)


def D(a):
    return -V * (diff(a, s) + m * a / s)


b = 24 * (N - 2) * s**3 - 8 * (N - 2) / (N - 1) * (6 * N - 7 - 1 / N) * s**4
delta = -4 * (N - 2) * (3 * N - 5) / (N - 1) * s**3
A = b + 2 * f * delta
K = b + f * delta
z = s - 3 * s * s
a = -(m + 2) * s / 8
k = 2 * z * a - s**2 * diff(z, s) / 4
Zt = factor((-6 * s * V) * V / (4 * f) + (k - 2 * D(a)) * V + a * V * d + f * s**4 / 4)
Zp = factor(A * s**2)
r = []
for Z, g in [(Zp, K), (Zt, 0)]:
    F = Z / (V * d)
    H = factor((g / (s**2 * f**2) + diff(F, s) + m * F / s) / d)
    print("Z / s^m:", Z)
    P = factor(H.subs(s, 1 / t) / t**2)
    r.append(
        [
            factor(P.subs(t, 0)),
            factor((diff(P, t, 2) / 2 + (m - 3) * diff(P, t) / 6).subs(t, 0)),
        ]
    )
print(r)
print("det", factor(Matrix(r).det()))


assert (
    factor(
        Matrix(r).det()
        + m
        * (m + 1)
        * (m + 2) ** 2
        * (m**3 + 9 * m**2 + 19 * m + 1)
        / (1296 * (m + 3) * (m + 6))
    )
    == 0
)
assert (
    factor(
        (Zp + Zt * (-16 * m)).subs(s, Rational(1, 3)) * 27
        - (8 * (N - 2) * (3 + 1 / N) / (N - 1) + 4 * m * (m + 1) * (m + 2)) / 27
    )
    == 0
)
print("both coefficients and the peak value at zero leading shift passed")
X, P, u = symbols("X P u")
for power in (1, 2, 3, 4):
    F = (X**2 + P**2) ** power
    values = {X: 6 * u**2, P: 0}
    p = diff(F.subs(values), u) / (96 * u)
    mu = 72 * u**2 * diff(F, P, P).subs(values)
    ratio = factor(16 * 3 * (4 * power - 2) * p / mu)
    assert ratio == 2 * power - 1
    print(
        "degree",
        4 * power,
        "background",
        p,
        "magnetic",
        mu,
        "even/odd leading ratio",
        ratio,
    )
