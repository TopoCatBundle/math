"""Exact modular Jacobian certificates for cyclic lengths and an integer interval.

Run: python family_certificate.py         (requires NumPy)
     python family_certificate.py --case interval 16 61
     python family_certificate.py --case cyclic 16 91
All indices and the SHA-256 encoding used below are zero-based.
"""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np


PRIME = 251
BLOCK = 32
HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "family_certificate.json"


def coordinates(kind, size):
    freqs = list(range(size)) if kind == "cyclic" else list(range(-size, size + 1))
    rows = [()]
    for degree in (1, 2, 3):
        for indices in itertools.combinations_with_replacement(freqs, degree):
            total = sum(indices)
            if (total % size if kind == "cyclic" else total) == 0:
                rows.append(indices)
    return freqs, rows


def build(kind, k, size):
    freqs, rows = coordinates(kind, size)
    n = len(freqs)
    # Explicit points, independent of NumPy versions. Every free weight is one.
    state = 20261202
    points = np.empty((k, n), dtype=np.int64)
    for j in range(k):
        for f in range(n):
            state = (1664525 * state + 1013904223) % 2**32
            points[j, f] = 1 + state % (PRIME - 1)
    matrix = np.zeros((len(rows), k * (n + 1)), dtype=np.int32)
    templates = np.arange(k) * (n + 1)
    for i, row in enumerate(rows):
        cols = [f - freqs[0] for f in row]
        value = np.ones(k, dtype=np.int64)
        for f in cols:
            value = value * points[:, f] % PRIME
        matrix[i, templates] = value
        for pos, f in enumerate(cols):  # repeated frequencies contribute repeatedly
            derivative = np.ones(k, dtype=np.int64)
            for other, g in enumerate(cols):
                if other != pos:
                    derivative = derivative * points[:, g] % PRIME
            matrix[i, templates + 1 + f] += derivative
    if kind == "interval":
        # Remove the frequency +1 column in each component to fix its phase.
        matrix = np.delete(matrix, templates + 1 + (1 - freqs[0]), axis=1)
    return np.ascontiguousarray(matrix % PRIME)


def eliminate(matrix):
    """Block LU over F_251. Return the row order of a minor, and its determinant."""
    m, n = matrix.shape
    order = np.arange(m)
    det = 1
    for start in range(0, n, BLOCK):
        stop = min(start + BLOCK, n)
        for c in range(start, stop):
            candidates = np.flatnonzero(matrix[c:, c])
            if not len(candidates):
                raise ArithmeticError(f"no pivot in column {c} of {n}")
            pivot_row = c + int(candidates[0])
            if pivot_row != c:
                matrix[[c, pivot_row], start:] = matrix[[pivot_row, c], start:]
                order[[c, pivot_row]] = order[[pivot_row, c]]
            pivot = int(matrix[c, c])
            det = det * pivot % PRIME
            factors = matrix[c + 1:, c] * pow(pivot, -1, PRIME) % PRIME
            matrix[c + 1:, c] = factors
            panel = matrix[c + 1:, c + 1:stop]
            panel[:] = (panel - factors[:, None] * matrix[c, c + 1:stop]) % PRIME
        if stop == n:
            continue
        # The panel already stores L. Forward substitution gives the top rows of U.
        for i in range(start + 1, stop):
            row = matrix[i, stop:]
            row[:] = (row - matrix[i, start:i] @ matrix[start:i, stop:]) % PRIME
        # Binary64 multiplies/sums are exact here: every intermediate integer is
        # at most BLOCK*(PRIME-1)^2=2,000,000 in absolute value (<2^31 and 2^53).
        products = matrix[stop:, start:stop].astype(np.float64) @ matrix[start:stop, stop:].astype(np.float64)
        tail = matrix[stop:, stop:]
        tail[:] = (tail - products.astype(np.int32)) % PRIME
    return order[:n], det


def run_case(kind, k, size):
    matrix = build(kind, k, size)
    indices, det = eliminate(matrix)
    encoded = ",".join(str(int(i)) for i in indices).encode("ascii")
    return dict(kind=kind, K=k, size=size, rows=matrix.shape[0],
                columns=matrix.shape[1], determinant=det,
                ordered_rows_sha256=hashlib.sha256(encoded).hexdigest())


def self_check():
    # Independent scalar elimination on a rectangular matrix exercising three panels.
    rng = np.random.default_rng(413)
    matrix = rng.integers(0, PRIME, size=(74, 69), dtype=np.int32)
    matrix[:4, :2] = 0
    order, expected = eliminate(matrix.copy())
    square = matrix[order].tolist()
    det = 1
    for i, row in enumerate(square):
        pivot = row[i]
        assert pivot
        det = det * pivot % PRIME
        inverse = pow(pivot, -1, PRIME)
        for lower in square[i+1:]:
            factor = lower[i] * inverse % PRIME
            for j in range(i + 1, len(row)):
                lower[j] = (lower[j] - factor * row[j]) % PRIME
    assert det == expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=3, metavar=("KIND", "K", "SIZE"))
    parser.add_argument("--record", action="store_true",
                        help="write the computed manifest in place of comparing it")
    args = parser.parse_args()
    self_check()
    if args.case:
        kind, k, size = args.case
        if kind not in {"cyclic", "interval"}:
            parser.error("kind must be cyclic or interval")
        print(json.dumps(run_case(kind, int(k), int(size))))
        return
    cases = [("interval", 16, 61)]
    cases += [("cyclic", min(16, (p + 5) // 6), p) for p in range(25, 123)]
    results = []
    for case in cases:
        entry = run_case(*case)
        print(entry["kind"], entry["K"], entry["size"], entry["determinant"], flush=True)
        results.append(entry)
    if args.record:
        MANIFEST.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    elif results != json.loads(MANIFEST.read_text(encoding="utf-8")):
        raise SystemExit("manifest mismatch")
    else:
        print(f"verified all {len(results)} certificates")


if __name__ == "__main__":
    main()
