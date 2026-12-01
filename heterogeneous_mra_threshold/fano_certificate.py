"""Integer determinant of the single Fano-plane block used for every dimension."""
from itertools import combinations


def fano_matrix():
    points = range(1, 8)  # three-bit nonzero vectors; addition is XOR
    triples = list(combinations(points, 3))
    lines = [t for t in triples if t[0] ^ t[1] == t[2]]
    rows = [t for t in triples if t not in lines]
    flags = [(line, s) for line in lines for s in points if s not in line]
    matrix = [[int(s in t and len(set(t).intersection(line)) == 2)
               for line, s in flags] for t in rows]
    assert len(lines) == 7 and len(rows) == len(flags) == 28
    assert all(sum(row) == 3 for row in matrix)
    assert all(sum(col) == 3 for col in zip(*matrix))
    return matrix


def determinant(matrix):
    """Bareiss elimination, with checked exact integer division."""
    matrix = [row[:] for row in matrix]
    sign = previous = 1
    for i in range(len(matrix) - 1):
        r = next((r for r in range(i, len(matrix)) if matrix[r][i]), None)
        if r is None:
            return 0
        if r != i:
            sign = -sign
            matrix[i], matrix[r] = matrix[r], matrix[i]
        pivot = matrix[i][i]
        for r in range(i + 1, len(matrix)):
            for c in range(i + 1, len(matrix)):
                numerator = pivot * matrix[r][c] - matrix[r][i] * matrix[i][c]
                matrix[r][c], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    return sign * matrix[-1][-1]


if __name__ == "__main__":
    value = determinant(fano_matrix())
    assert value == -768
    print(f"Fano 28 x 28: integer determinant = {value}; mod 251 = {value % 251}")
