"""Check both columns at infinity using the independently integrated metric."""

from oscillator import R, F, profiles, s, Q

d = Q.derivative()
z = Q * d
# B is 2 Q s^2 G; hence xi_s = B/(2 Q^3).
for degree in [3, 4, 5, 6, 7, 8, 10, 19, 43, 127, 256]:
    m = 3 * (degree - 2)
    table = []
    for case in [(1, 0, 0), (0, 1, 1)]:
        W, Z, Y, B = profiles(degree, *case)
        assert not W
        den = 2 * Q**3
        top = B * z**2 + den * (Z.derivative() * z - Z * z.derivative())
        bot = d * den * z**2
        # Moving two powers up includes the m=3 inverse-power coefficient.
        poly = (s**2 * top) // bot
        # Convert from t=s-1/3 to s by evaluating at t = s - 1/3.
        poly = poly(F([-R(1, 3), 1]))
        assert poly.degree() <= m
        a, b, c = [poly[i] for i in (m, m - 1, m - 2)]
        table.append((a, c + R(m - 3, 6) * b))
    (p, q), (r, u) = table
    assert p == R(2 * m * (m * m + 8 * m + 13), 3 * (m + 3) * (m + 6))
    assert q == R(m * (2 * m**3 + 15 * m**2 + 19 * m - 9), 27 * (m + 3) * (m + 6))
    assert r == R((m + 1) * (m + 2) * (m + 4), 72)
    assert u == R((m - 1) * (m + 1) * (m + 2) * (m + 6), 2592)
    assert p * u - q * r == R(
        -m * (m + 1) * (m + 2) ** 2 * (m**3 + 9 * m**2 + 19 * m + 1),
        1296 * (m + 3) * (m + 6),
    )
    print(degree, p * u - q * r)
