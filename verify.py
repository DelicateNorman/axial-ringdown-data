"""Regenerate the certificate of nonzero modular determinants, or check its exact bytes."""

from pathlib import Path
from flint import nmod_mat
from jets import jet_matrix, columns, minors
from moments import matrix
import argparse


def compute(top, P, method):
    # Moduli fixed; no use of primality assumptions from the supplied file.
    assert all(P % k for k in range(2, 1 + int(P**0.5)))
    length = 3 * top - 11
    assert length == len(list(columns(top))) and 2 * length + 16 < P
    if method in ("both", "jets"):
        e, a = jet_matrix(top, length - 1, P)
        print(P, "Riccati matrix", a.nrows(), a.ncols(), flush=True)
    if method in ("moments", "both"):
        u, b = matrix(top, length - 1, P)
        print(P, "moment matrix", b.nrows(), b.ncols(), flush=True)
        if method == "both":
            assert u == e and a == b
            print(P, length * length, "entries matched", flush=True)
        else:
            a = b
    ds = minors(a, top, P)
    assert len(ds) == top - 4 and all(ds)
    rows = a.tolist()
    tests = 0
    for n in sorted({5, 6, 7, 8, 11, 16, 32, 64, 128, 256, top}):
        if n <= top:
            k = len(list(columns(n)))
            V = nmod_mat([r[:k] for r in rows[:k]], P)
            assert int(V.det()) == ds[n - 5] and V.rank() == k
            tests += 1
    print(
        P,
        len(ds),
        "nonzero prefix determinants;",
        tests,
        "direct det/rank checks; last",
        ds[-1],
        flush=True,
    )
    return ds


def certificate(top, method):
    P = 1000003
    vals = compute(top, P, method)
    return "degree,dimension,prime,determinant\n" + "".join(
        f"{i},{len(list(columns(i)))},{P},{x}\n" for i, x in enumerate(vals, 5)
    )


def validate(expected, observed):
    if expected.encode() != observed:
        raise ValueError("certificate mismatch")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable Python assertions")
    arg = argparse.ArgumentParser()
    arg.add_argument(
        "--top", type=int, default=256, choices=range(7, 257), metavar="7..256"
    )
    arg.add_argument("--method", choices=("both", "moments", "jets"), default="both")
    args = arg.parse_args()
    text = certificate(args.top, args.method)
    actual = Path("minors.csv").read_bytes()
    if args.top != 256:
        actual = b"".join(actual.splitlines(keepends=True)[: args.top - 3])
    validate(text, actual)
    print("certificate matched")
