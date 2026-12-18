"""Independent rational oscillator and exact rejection checks."""

from pathlib import Path
from flint import fmpq_mat
from oscillator import F, R, X, c, plan, response
from jets import jet_matrix, columns
from verify import certificate, validate


def gr():
    # Dolan-Ottewill Table 1 (gravitational row), L = i t / g.
    t = F([1, 0, R(-1, 8), 0, R(-1, 128), 0, R(-1, 1024)])
    ti = F([1, 0, R(1, 8), 0, R(3, 128), 0, R(5, 1024)])
    assert (t * ti).truncate(8) == 1
    b = [
        R(-1, 2),
        R(281, 216),
        R(-1591, 7776),
        R(-710185, 1259712),
        R(92347783, 362797056),
        R(7827932509, 39182082048),
        R(481407154423, 8463329722368),
    ]
    W = t + sum(a * X ** (i + 1) * ti**i for i, a in enumerate(b))
    assert c * (1 - W * W).truncate(8) == F([0] + plan(12)[2][::2])
    print("Dolan-Ottewill coefficients through g^7 matched")


def direct():
    P = 1000003
    K = 16
    pars = list(columns(K))
    size = len(pars)
    base = plan(2 * size - 2)
    E, A = jet_matrix(K, size - 1, P)

    def mod(q):
        return int(q.p) * pow(int(q.q), -1, P) % P

    assert E[1:] == list(map(mod, base[-1][::2][: size - 1]))
    data = []
    for j, (n, col) in enumerate(pars):
        v = response(base, (n, *col))
        assert all(mod(z) == int(A[i, j]) for i, z in enumerate(v))
        if col[0]:
            bad = response(plan(8), (n, *col), kinetic=False)
            assert bad[:3] == v[:3] and bad[3] != v[3]
        data.append(v)
    print(
        size * size,
        "rational oscillator entries agreed after reduction; 14 missing kinetic terms caught",
    )
    for k in range(3, K + 1):
        d = len(list(columns(k)))
        rank = fmpq_mat([row[:d] for row in data[:d]]).rank()
        assert rank == ({3: 0, 4: 2}.get(k, d))
        if k <= 5:
            print("degree", k, "rank", rank, "of", d)
    print("exact ranks checked to", K)


def reject():
    text = certificate(8, "both")
    test = b"".join(Path("minors.csv").read_bytes().splitlines(keepends=True)[:5])
    validate(text, test)
    rows = test.splitlines(keepends=True)
    bad = [
        test[:-1],
        b"".join(rows[::-1]),
        test + rows[1],
        test.replace(b"117070", b"0"),
        test.replace(b"1000003", b"1000033"),
        test.replace(b"8,13", b"8,12"),
    ]
    for blob in bad:
        try:
            validate(text, blob)
        except ValueError:
            continue
        raise RuntimeError("mutant accepted")
    print("rejected", len(bad), "bad prefix certificates")


if __name__ == "__main__":
    gr()
    reject()
    direct()
