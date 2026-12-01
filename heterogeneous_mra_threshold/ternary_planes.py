"""Exact local certificates for multiplicative translates of affine ternary lines.

Python 3.8+ using only the standard library. Run: python ternary_planes.py
"""

import hashlib
from itertools import combinations
import sys


P = 251
EXPECTED_HASH = "9af8e25510e316fcacf8c1c14434aac46c39649fec16478cd3b2345618fae396"


def add(a, b):
    result = 0
    for k in (1, 3, 9, 27, 81):
        result += ((a // k + b // k) % 3) * k
    return result


def field_log(degree):
    # Primitive polynomials: X^2+X+2, X^3+2X+1, X^5+2X+1.
    size = 3**degree
    leading_place = size // 3
    c0, c1 = (2, 1) if degree == 2 else (1, 2)
    powers = []
    x = 1
    for _ in range(size-1):
        powers.append(x)
        top = x // leading_place
        reduction = (-top*c0) % 3 + 3*((-top*c1) % 3)
        x = add(3*(x % leading_place), reduction)
    assert x == 1 and set(powers) == set(range(1, size))
    return {x: i for i, x in enumerate(powers)}


def orbit_label(line, logs):
    order = len(logs)
    exponents = [logs[x] for x in line]
    key, base = min((tuple(sorted((v-a) % order for v in exponents)), a)
                    for a in exponents)
    return key, [(v-base) % order for v in exponents]


def column_rank(matrix):
    m, n = len(matrix), len(matrix[0])
    det = 1
    order = list(range(m))
    for j in range(n):
        pivot = next((k for k in range(j, m) if matrix[k][j]), None)
        if pivot is None:
            return None
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            order[j], order[pivot] = order[pivot], order[j]
        row = matrix[j]
        det = det * row[j] % P
        inv = pow(row[j], P-2, P)
        for k in range(j+1, m):
            target = matrix[k]
            coeff = target[j] * inv % P
            if coeff:
                for i in range(j, n):
                    target[i] = (target[i] - coeff * row[i]) % P
    # The determinant uses pivot rows in acceptance order.
    return order[:n], det


def local_case(alpha, subspace, logs, seed):
    points = [add(alpha, a) for a in subspace]
    points = sorted(x for x in points if x)
    lines, rows = [], []
    for triple in combinations(points, 3):
        if add(add(triple[0], triple[1]), triple[2]) == 0:
            lines.append(triple)
        else:
            rows.append(triple)
    columns = [(i, x) for i, line in enumerate(lines) for x in points if x not in line]
    index = {row: k for k, row in enumerate(rows)}
    matrix = [[0]*len(columns) for _ in rows]
    scalars = {}
    assignments = []
    for line in lines:
        tag, labels = orbit_label(line, logs)
        entry = {}
        for x, label in zip(line, labels):
            key = tag, label
            if key not in scalars:
                seed = (48271 * seed) % 2147483647
                scalars[key] = 1 + seed % (P-1)
            entry[x] = scalars[key]
        assignments.append(entry)
    for column, (i, x) in enumerate(columns):
        for u, v in combinations(lines[i], 2):
            row = index[tuple(sorted((u, v, x)))]
            matrix[row][column] = assignments[i][u] * assignments[i][v] % P
    return len(rows), len(columns), column_rank(matrix)


def main():
    digest = hashlib.sha256()
    counts = {}
    largest_seed = 0
    for degree in (2, 3, 5):
        size = 3**degree
        logs = field_log(degree)
        # For degree 5 one parameter of degree >3 represents the rational
        # identities. For the small degrees enumerate every beta outside F3.
        if degree == 5:
            betas = [3]
        else:
            betas = range(3, size)
        for beta in betas:
            subspace = {add(a, b) for a in (0, 1, 2) for b in (0, beta, add(beta, beta))}
            for alpha in [0, *(a for a in range(size) if a not in subspace)]:
                for seed in range(1, 101):
                    m, n, certificate = local_case(alpha, subspace, logs, seed)
                    if certificate is not None:
                        break
                else:
                    raise ValueError(f"No certificate for {degree=}, {beta=}, {alpha=}")
                selected_rows, determinant = certificate
                record = f"{degree}|{beta}|{alpha}|{m}|{n}|{seed}|{determinant}|{','.join(map(str, selected_rows))}\n"
                digest.update(record.encode("ascii"))
                if "--details" in sys.argv:
                    print(record, end="")
                counts[(degree, m, n)] = counts.get((degree, m, n), 0) + 1
                largest_seed = max(largest_seed, seed)
    print(f"full column ranks: {counts}")
    print(f"largest seed used: {largest_seed}")
    print(f"SHA-256 of all pivot certificates: {digest.hexdigest()}")
    if digest.hexdigest() != EXPECTED_HASH:
        raise ValueError("The independently reconstructed certificate digest has changed.")


if __name__ == "__main__":
    main()
