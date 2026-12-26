"""Small cases by explicit permutations and a full tensor contraction."""

import json
from itertools import permutations, product
from math import factorial, prod
from flint import fmpq as Q, fmpq_mat
from capture import check, capture, need


def brute(N, s):
    G = fmpq_mat([[1 / (x + y) for y in s] for x in s]).inv()

    def amp(I):
        def term(idx):
            return prod(
                1 / (Q((j + 1) * (N - j), 2 * N) + sum(s[k] for k in idx[j:]))
                for j in range(N)
            )

        return sum(term(j) for j in permutations(I))

    T = {I: amp(I) for I in product(range(len(s)), repeat=N)}
    return Q(factorial(N), N**N) * sum(
        x * y * prod(G[i, j] for i, j in zip(I, J))
        for I, x in T.items()
        for J, y in T.items()
    )


for N in (1, 2, 3, 4):
    for rates in [[Q(1, 2)], [Q(1, 3), Q(4, 7)], [Q(1, 2), Q(1), Q(3, 2)]]:
        need(capture(N, rates) == brute(N, rates))
print("12 exact tensor checks")
rows = json.load(open("examples.json"))
bad = [
    [],
    None,
    [0, 3, [1], 1, 3],
    [2, 4, [0], 0, 1],
    [3, 0, [1, 2], 0, 1],
    [1, 1, [1, 1], 0, 1],
    [2.0, 2, [1], 0, 1],
    [3, 2, [True], 0, 1],
    [8, 4, [], 0, 1],
]
for n, d, r, l, h in rows:
    bad.extend([[n, d, r, 0, l], [n, d, r, h, 10**6]])
for row in bad:
    try:
        check(row)
    except ValueError:
        continue
    raise ArithmeticError(row)
print(len(bad), "false or malformed rows rejected")
