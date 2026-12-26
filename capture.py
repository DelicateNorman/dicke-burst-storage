from flint import fmpq as Q, fmpq_mat
from math import factorial
from functools import lru_cache


@lru_cache(None)
def multi(n, d):
    if d == 1:
        return [(n,)]
    return [(i,) + r for i in range(n + 1) for r in multi(n - i, d - 1)]


def capture(N, rates):
    d = len(rates)
    gram = fmpq_mat([[1 / (r + s) for r in rates] for s in rates]).inv()

    def rem(a, i):
        return a[:i] + (a[i] - 1,) + a[i + 1 :]

    @lru_cache(None)
    def coeff(a):
        n = sum(a)
        if n == 0:
            return Q(1)
        den = sum(i * x for i, x in zip(a, rates)) + Q((N + 1 - n) * n, 2 * N)
        return sum(x * coeff(rem(a, i)) for i, x in enumerate(a) if x) / den

    P = {a: coeff(a) for a in multi(N, d)}
    for k in range(N):
        if k == 0:
            P = {((), a): x for a, x in P.items()}
        B = {}
        for a in multi(k + 1, d):
            i = next(i for i, x in enumerate(a) if x)
            prev = rem(a, i) if k else ()
            for b in multi(N - k - 1, d):
                v = 0
                for j in range(d):
                    idx = b[:j] + (b[j] + 1,) + b[j + 1 :]
                    v += gram[i, j] * P[(prev, idx)]
                B[(a, b)] = v
        P = B
    score = 0
    for a in multi(N, d):
        c = factorial(N)
        for j in a:
            c //= factorial(j)
        score += c * coeff(a) * P[(a, (0,) * d)]
    return Q(factorial(N), N**N) * score


def need(test):
    if not test:
        raise ValueError("invalid model or enclosure")


def check(row):
    need(type(row) == list and len(row) == 5)
    n, den, num, l, h = row
    need(all(type(x) == int for x in [n, den, l, h]))
    need(type(num) == list and all(type(k) == int and 0 < k <= 10**5 for k in num))
    need(
        1 <= n <= 64
        and 1 <= den <= 10**5
        and 1 <= len(num) <= 3
        and len(set(num)) == len(num)
    )
    need(n <= 24 or len(num) < 3)
    need(0 <= l < h <= 10**6)
    P = capture(n, [Q(k, den) for k in num])
    need(l < 10**6 * P < h)
    return P


if __name__ == "__main__":
    import json, sys
    from pathlib import Path

    data = json.loads(
        Path(sys.argv[1] if len(sys.argv) > 1 else "examples.json").read_text()
    )
    need(type(data) == list and 0 < len(data) <= 30)
    for row in data:
        check(row)
        print("verified", row)
