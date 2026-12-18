"""Independent modular check from hypervirial identities and energy differentiation."""

import numpy as np
from flint import nmod_poly, nmod_mat
from oscillator import profiles
from jets import columns


def weights(order, P):
    if (2 * order + 10) * P**2 >= 2**62:
        raise ValueError("dot product too long")
    dim = 2 * order + 1
    x = nmod_poly([0, 1], P)
    s = x + pow(3, -1, P)
    Q = (1 - 2 * s) * s**2
    v = -6 * s * Q
    c = int(Q[0])
    inv = Q.inverse_series_trunc(dim + 4)
    coef = np.array([int(inv[i]) for i in range(dim)], dtype=np.int64)
    T = np.zeros((order + 1, dim), dtype=np.int64)
    T[0, 0] = 1
    J = [c]
    A = [pow(c, -1, P)]
    E = [0]
    den = [pow(2 * (i + 1), -1, P) for i in range(dim)]
    terms = []
    a = v.coeffs()
    b = (Q**2).coeffs()
    for k in range(dim):
        row = {}
        for deg, value in enumerate(a):
            row[k - 1 + deg] = (2 * k + deg) * int(value)
        for deg, value in enumerate(b):
            j = k - 3 + deg
            row[j] = row.get(j, 0) - k * (2 * k - 2 + deg) * (k - 2 + deg) * int(
                value
            ) * pow(4, -1, P)
        terms.append([(j, y % P) for j, y in row.items() if y % P and j < dim])
        assert all(j >= 0 for j, _ in terms[-1])
    for n in range(1, order + 1):
        row = [0] * (2 * n + 2)
        rhs = (np.array([0] + E[:0:-1], dtype=np.int64) @ T[:n, : 2 * n]) % P
        old = T[n - 2].tolist() if n > 1 else None
        for k in range(2 * n - 1, -1, -1):
            v0 = sum(y * old[j] for j, y in terms[k]) if old is not None else 0
            row[k + 1] = (
                (2 * k * int(rhs[k - 1]) - (4 * k + 6) * row[k + 2] - v0) * den[k] % P
            )
        T[n, : 2 * n + 1] = row[:-1]
        # with E_n temporarily zero, solve for coefficient of 1 / <1/Q>
        an = int(T[n, : 2 * n + 1] @ coef[: 2 * n + 1]) % P
        # use (g d_g - 2) E = 2 J - 2/27
        older = sum(A[j] * J[n - j] for j in range(1, n)) if n > 1 else 0
        j0 = -(c * an + older) * c % P
        e = c if n == 1 else 2 * j0 * pow(n - 1, -1, P) % P
        T[n, 1] = (int(T[n, 1]) - 3 * e * pow(2, -1, P)) % P
        T[n, 2] = (int(T[n, 2]) + e * pow(2, -1, P)) % P
        A.append(int(T[n, : 2 * n + 1] @ coef[: 2 * n + 1]) % P)
        E.append(e)
        J.append((j0 - e * pow(2, -1, P)) % P)
        assert ((n - 2) * e - 2 * J[n]) % P == 0
    return Q, v, inv, T, J, E


def matrix(top, order, P):
    Q, v, inv, T, J, E = weights(order, P)
    dim = 2 * order + 1

    def reduce(f):
        return nmod_poly([int(z.p) * pow(int(z.q), -1, P) % P for z in f.coeffs()], P)

    def D(f):
        return -Q * f.derivative()

    array = []
    for n, z in columns(top):
        W, Z, Y, B = map(reduce, profiles(n, *z))
        L = B.mul_low(inv**2, dim + 2) * pow(2, -1, P)
        for w in (
            W,
            -Z - 2 * L * (int(Q[0]) - Q),
            Y - 2 * L * v + D(D(L)) * pow(2, -1, P),
            2 * L,
        ):
            t = w.mul_low(inv, dim)
            array.append([int(t[j]) for j in range(dim)])
    a = (np.array(array, dtype=np.int64) @ T.T) % P
    Z = nmod_poly(J, P)
    H = nmod_poly(E, P)
    data = []
    for i in range(0, len(a), 4):
        u, v, w, z = [nmod_poly(row.tolist(), P) for row in a[i : i + 4]]
        R = Z * (u + (v + H * z).left_shift(2) + w.left_shift(4))
        data.append([int(R[j]) for j in range(order + 1)])
    return E, nmod_mat(data, P).transpose()
