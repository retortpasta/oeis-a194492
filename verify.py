"""Exact connected-support certificate for OEIS A194492. Python 3.9+."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial

K = 6
MOVES = {(a, b) for a in (-2, -1, 1, 2) for b in (-2, -1, 1, 2)
         if abs(a) + abs(b) == 3}


def normalize(cells):
    u, v = map(min, zip(*cells))
    return tuple(sorted((x-u, y-v) for x, y in cells))


def expand(shapes):
    larger = set()
    for s in shapes:
        for x, y in s:
            for dx, dy in MOVES:
                z = (x + dx, y + dy)
                if z not in s:
                    larger.add(normalize(s + (z,)))
    return larger


def graph(s):
    return tuple(sum(1 << j for j, (u, v) in enumerate(s)
                     if (u-x, v-y) in MOVES) for x, y in s)


@lru_cache(None)
def support_weight(g):
    """Mobius inversion of coefficients of z I'(z)/I(z) on induced subgraphs."""
    out = [0] * (K+1)
    poly = [[1] + [0]*K]
    for mask in range(1, 1 << len(g)):
        bit = mask & -mask
        rest = mask ^ bit
        skip = poly[rest]
        take = poly[rest & ~g[bit.bit_length()-1]]
        p = [1] + [skip[i] + take[i-1] for i in range(1, K+1)]
        poly.append(p)
        b = [0]
        sign = (-1)**(len(g)-bin(mask).count("1"))
        for i in range(1, K+1):
            b.append(i*p[i] - sum(b[j]*p[i-j] for j in range(1, i)))
            out[i] += sign*b[i]
    return tuple(out)


def certificate():
    shapes = {((0, 0),)}
    rows = [Counter() for _ in range(K+1)]
    for m in range(1, K+1):
        print(f"support size {m}, translation classes {len(shapes)}")
        for s in shapes:
            d = max(x+y for x, y in s)
            assert d <= 3*(m-1)
            weights = support_weight(graph(s))
            assert not any(weights[:m])
            for i in range(m, K+1):
                rows[i][d] += weights[i]
        if m < K:
            shapes = expand(shapes)
    return rows


def counts(n, rows, polynomial=False):
    a, b = [1], [0]
    for i in range(1, K+1):
        b.append(sum(w*(n-d)*(n-d+1)//2 for d, w in rows[i].items()
                     if polynomial or n >= d))
        total = sum(b[j]*a[i-j] for j in range(1, i+1))
        assert total % i == 0
        a.append(total//i)
    return a


def brute(n):
    cells = [(x, y) for x in range(n) for y in range(n-x)]
    return [sum(all((x-u, y-v) not in MOVES
                    for (x, y), (u, v) in combinations(s, 2))
                for s in combinations(cells, k)) for k in range(K+1)]


# Coefficients in descending order, scaled by 2^k k!.
NUM = {
    2: [1, 2, -17, 62, -64],
    3: [1, 3, -51, 133, 866, -5944, 10464],
    4: [1, 4, -102, 160, 4713, -26612, -34564, 669648, -1597824],
    5: [1, 5, -170, 90, 14265, -68939, -458560, 4600940, -2393296,
        -91938176, 278112000],
    6: [1, 6, -255, -130, 33175, -133334, -2096789, 17441050,
        41006684, -860602312, 1473817504, 15117081600, -56275107840],
}


def main():
    rows = certificate()
    for n in range(1, 7):
        assert counts(n, rows) == brute(n)
    for k, coefficients in NUM.items():
        assert len(coefficients) == 2*k+1
        assert rows[k][3*k-3] == k*(-2)**(k-1)
        first = 3*k-4
        for n in range(first, first+2*k+1):
            num = sum(c*n**(2*k-i) for i, c in enumerate(coefficients))
            value = counts(n, rows)[k]
            assert num == value*(2**k)*factorial(k), (n, k, num, value)
        jump = counts(first-1, rows, True)[k] - counts(first-1, rows)[k]
        assert jump == (-2)**(k-1)
        print(f"k={k}, first n={first}, previous polynomial excess={jump}")
    print("All checks passed.")


if __name__ == "__main__":
    main()
