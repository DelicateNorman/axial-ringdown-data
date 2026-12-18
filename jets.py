"""Axial fundamental-mode response jets via a transposed Riccati recurrence."""

from flint import nmod_poly, nmod_mat


def columns(top):
    # p, magnetic, radiative amplitudes in that order
    yield 3, (1, -48, -48)
    for n in range(4, top + 1):
        yield n, (n, 0, -144 if n in (5, 7) else 0)
        yield n, (0, 1, 0)
        if n == 6 or n >= 8:
            yield n, (0, 0, 1)


def background(order, P):
    x = nmod_poly([0, 1], P)
    s = x + pow(3, -1, P)
    f = 1 - 2 * s
    Q = f * s * s
    v = -6 * s * Q

    def D(F):
        return -Q * F.derivative()

    size = 2 * order + 8
    root = [1]
    for j in range(1, size):
        root.append(root[-1] * (3 - 2 * j) * pow(j, -1, P) % P)
    H = nmod_poly(root, P)
    assert (H**2).truncate(size) == 1 + 2 * x
    S = [-x * H]
    inv = (-2 * H).inverse_series_trunc(size)
    E = [0]
    for j in range(1, order + 1):
        length = size - 2 * j
        B = D(S[-1])
        if j == 2:
            B += v
        for i in range(1, j):
            B -= S[i].mul_low(S[j - i], length + 1)
        E.append(int(B[0]))
        S.append(B.right_shift(1).mul_low(inv, length))
    # c[n] represents the Laurent polynomial x^(-2n-1)c[n].
    c = [x**0]
    for n in range(1, order + 1):
        W = Q * c[-1]
        K = x * W.derivative() - (2 * n - 1) * W
        for j in range(1, n + 1):
            length = 2 * (n - j) + 1
            K -= 2 * S[j].mul_low(c[n - j], length).left_shift(2 * j - 1)
        c.append(K.mul_low(inv, 2 * n))
    return s, Q, v, D, E, c


def jet_matrix(top, order, P):
    s, Q, v, D, E, c = background(order, P)
    f = 1 - 2 * s
    deg = 2 * order + 1
    inv = (Q * f).inverse_series_trunc(deg)
    rows = nmod_mat(
        [
            [int(r[2 * i - k]) if k <= 2 * i else 0 for k in range(deg)]
            for i, r in enumerate(c)
        ],
        P,
    )
    table = []
    for N, (p, mu, tau) in columns(top):
        m = 3 * (N - 2)
        phi = p * s**m
        M = mu * s**m
        T = tau * s**m
        b = (
            (
                24 * (N - 2)
                - 8 * (N - 2) * pow(N - 1, -1, P) * (6 * N - 7 - pow(N, -1, P)) * s
            )
            * s**3
            * phi
        )
        delta = -4 * (N - 2) * (3 * N - 5) * pow(N - 1, -1, P) * s**3 * phi
        g = b + f * delta
        A = g + f * delta
        Y = -2 * A * s**2 + 4 * f * g * s**2 + s**3 * (f * g).derivative()
        Y += 8 * f * m * (1 - 10 * s + 18 * s**2) * s**4 * phi
        Y += 8 * f * m * (m + 1) * (1 - 8 * s + 13 * s**2) * s**4 * phi
        Y += 4 * m * (m + 1) * (m + 2) * (1 - 4 * s) * f**2 * s**4 * phi
        Y += m * (m + 1) * (m + 2) * (m + 3) * f**3 * s**4 * phi
        z = s - 3 * s * s
        a = -(m + 2) * s * T * pow(8, -1, P)
        k = 2 * z * a - T * s**2 * z.derivative() * pow(4, -1, P)
        B = k - 2 * D(a)
        Y += (
            36 * f * s**6 * T * pow(8, -1, P)
            + B * v
            - a * D(v)
            + (D(D(D(a))) - D(D(k))) * pow(2, -1, P)
        )
        Z = (
            A * s**2
            + T * v * s**2 * pow(4, -1, P)
            + B * Q
            - a * D(Q)
            + f * s**4 * M * pow(4, -1, P)
        )
        W = f * s**4 * (T - M) * pow(8, -1, P)
        xi = g.mul_low(inv, deg).integral()
        terms = [W, -Z + xi * D(Q), Y - xi * D(v)]
        table.extend([[int(t[j]) for j in range(deg)] for t in terms])
    mat = rows * nmod_mat(table, P).transpose()
    output = nmod_mat(
        [
            [
                sum(int(mat[i - 2 * k, 3 * j + k]) for k in range(min(2, i // 2) + 1))
                % P
                for j in range(mat.ncols() // 3)
            ]
            for i in range(order + 1)
        ],
        P,
    )
    return E, output


def minors(A, top, P):
    """All dimension-matched minors by a block Schur recursion."""

    def rec(T, left, right):
        if left == right:
            return [int(nmod_mat(T, P).det())]
        mid = (left + right) // 2
        k = len(list(columns(mid))) - (len(list(columns(left - 1))) if left > 5 else 0)
        a = [r[:k] for r in T[:k]]
        b = [r[k:] for r in T[:k]]
        c = [r[:k] for r in T[k:]]
        d = [r[k:] for r in T[k:]]
        u = rec(a, left, mid)
        if not u[-1]:
            raise ValueError(
                "zero leading block; try another prime or compute the individual determinant"
            )
        sch = nmod_mat(d, P) - nmod_mat(c, P) * nmod_mat(a, P).solve(nmod_mat(b, P))
        return u + [(u[-1] * v) % P for v in rec(sch.tolist(), mid + 1, right)]

    return rec(A.tolist(), 5, top)
