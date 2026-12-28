#!/usr/bin/env python3
"""Exact finite checks for the sphere-packing pair-correlation counterexample.

Only standard-library integer and rational arithmetic is used. The arguments
for all dimensions, frequencies, configurations and windows are analytic.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


N = 10**9
A_MAX = 1 + F(1, N * N)
B = F(291, 250)
C = F(233, 200)
BASE = F(1159, 1000)


def geometry():
    """Centroid radii, spherical code bounds and polynomial overhead."""
    assert 1 < A_MAX < B < C
    assert A_MAX**2 - 1 <= F(3, N**2)
    assert 3 * (N + 2) < N**2 and 1 + 2 * A_MAX < 4
    caps = [1 - B**2 / (2 * A_MAX**2 - F(j - 1, j)) for j in (1, 2, 3)]
    assert caps[2] < -F(1, 100)
    assert 102 - F(102 * 101, 100) < 0
    assert comb(N + 102, 101) <= (N + 102)**101

    # Columns: numerator of beta, inner product, Rayleigh lower bound,
    # eigenvalue margin. Check both endpoints lost to the degree floor.
    rows = [(283, "0.322562", "0.322800", "0.000238"),
            (24, "0.096746", "0.097400", "0.000654")]
    length = 10000
    q = 10000
    num = den = 1
    for j, (p, bound, ray, margin) in enumerate(rows):
        beta = F(p, q)
        assert 0 < caps[j] < F(bound) < F(ray) < 1
        assert F(ray) - F(bound) == F(margin) > F(1, 10000)
        assert beta * N > length + 2
        lower_squared = (4 * (1 - F(1, length))**2
                         * (beta - F(length, N))
                         * (1 + beta - F(length + 2, N))
                         / (1 + 2 * beta)**2)
        assert lower_squared > F(ray)**2
        num *= (q + p)**(q + p)
        den *= q**q * p**p
    # Compare exp(q times the entropy sum) without evaluating a logarithm.
    assert num * 1000**q < den * 1158**q
    assert 2 * 4 * 10**8 * (N + 102)**101 < 2**4096
    assert N > 4096 * 1158 and 1159**1158 > 2 * 1158**1158
    assert 1 / (1 - F(101, N + 102)) < F(1159, 1158)
    assert BASE == F(1159, 1158) * F(1158, 1000)
    assert N >= 32 and F(1, 8**32) + F(1, 2**31) + B**(-32) < F(1, 2)
    assert N >= 512 and 4 * (BASE / B)**512 < 1
    print("Geometry, entropy and intensity inequalities passed.")


def fourier():
    """Scalar margins for low and high frequencies and the window bound."""
    lo = sum(F(1, factorial(k)) for k in range(7))
    hi = lo + F(8, 7 * factorial(7))  # geometric tail from 1/7!
    assert F("2.718") < lo < hi < 3
    assert 1 - 1 / lo > F(3, 5)
    assert A_MAX / B <= F(N - 4, N - 2)
    assert B**2 > A_MAX**2 * (1 + F(4, N))
    assert A_MAX**2 < 2 and F(N, N - 1) < 2
    assert F(3, 5) * (1 - F(1, 64)) - F(2, 64) > F(1, 2)
    assert F(3, 2)**3 < 4 and 2 * N < N**2 and 3**3 * 2 * 2 < 200
    r = F(1999, 2000)
    assert 2 * C**2 < F("2.718") * r**2
    assert 2 * r**2000 < 1
    assert 4000 * N**2 < 2**80 and N >= 80 * 2000
    assert r * (1 + F(1, N))**2 < 1
    assert F(2 * 3**2, N) < F(1, 4)
    print("Fourier and window inequalities passed.")


def deletion():
    """Enumerate all three-way labels of the ten unordered pairs."""
    def size(mask):
        return bin(mask).count("1")

    pairs = list(combinations(range(5), 2))
    count = 0
    for labels in product(range(3), repeat=len(pairs)):
        near = [0] * 5
        deleted = 0
        for (i, j), state in zip(pairs, labels):
            if state == 1:
                near[i] |= 1 << j
                near[j] |= 1 << i
            elif state == 2:
                deleted |= (1 << i) | (1 << j)
        gap_count = 2 * labels.count(2)
        original = sum(map(size, near))
        kept = sum(size(row & ~deleted) for i, row in enumerate(near)
                   if not (deleted & (1 << i)))
        assert size(deleted) <= gap_count
        assert 0 <= original - kept <= 2 * gap_count * max(map(size, near))
        count += 1
    assert count == 3**10
    print(f"{count:,} pair labelings passed the ordered deletion checks.")


def centroids():
    """Test the additive one-coordinate identity after clearing denominators."""
    count = 0
    for j in (1, 2, 3):
        for y, *anchors in product(range(-2, 3), repeat=j + 1):
            left = (j * y - sum(anchors))**2
            spread = sum((u - v)**2 for u, v in combinations(anchors, 2))
            assert left == j * sum((y - u)**2 for u in anchors) - spread
            count += 1
    assert count == 775
    print(f"{count} centroid identities passed.")


def coefficients(d, radius):
    """Coefficients of t^(2j) in the spherical transform, through j = 9."""
    out = [F(1)]
    for j in range(1, 10):
        term = -radius**2 * out[-1] / (2 * j * (d + 2 * j - 2))
        out.append(term)
    return out


def wronskian():
    """Finite power-series tests of the differential and transform identities."""
    count = 0
    for n in (25, 26, 63, 64):
        a = 1 + F(1, n**2)
        # The last pair has the ball radius smaller than the shell radius.
        for shell, ball in ((F(1), B), (a, C), (a, 1 + F(1, 2 * n**2))):
            x = coefficients(n, shell)
            y = coefficients(n + 2, ball)
            assert -x[1] == shell**2 / (2 * n)
            assert 2 * x[1]**2 - 4 * x[2] == shell**4 / (n**2 * (n + 2))
            mass = ball**n
            for j in range(10):
                delta = int(j == 0)
                value = delta + (mass - 1) * x[j] - mass * y[j]
                assert value == delta - x[j] + mass * (x[j] - y[j])
                if j == 0:
                    assert value == 0
                    continue
                # t^(n+2j-1) in the derivative of t^(n+1) (X'Y - XY').
                lhs = (n + 2 * j) * sum(2 * (2 * i - j) * x[i] * y[j - i]
                                        for i in range(j + 1))
                rhs = sum(((ball**2 - shell**2) * x[i] + 4 * (i + 1) * x[i + 1])
                          * y[j - 1 - i] for i in range(j))
                assert lhs == rhs
                count += 1
    assert count == 108
    print(f"{count} nonconstant Wronskian coefficients passed.")


def ordered_marks():
    """Enumerate weighted samples on four sites, allowing repeated marks."""
    sites = range(4)
    pairs = list(combinations(sites, 2))
    weights = (1, 3, 4, 2)
    total = sum(weights)
    count = 0
    for mask in range(1 << len(pairs)):
        closed = [{i} for i in sites]
        for h, (i, j) in enumerate(pairs):
            if mask & (1 << h):
                closed[i].add(j)
                closed[j].add(i)
        for k in range(2, 6):
            observed = [[0] * 4 for _ in sites]
            for seq in product(sites, repeat=k):
                weight = 1
                live = []
                for index, i in enumerate(seq):
                    weight *= weights[i]
                    if all(index == t or u not in closed[i]
                           for t, u in enumerate(seq)):
                        live.append(i)
                for i, j in combinations(live, 2):
                    observed[i][j] += weight
                    observed[j][i] += weight
            for i, j in product(sites, repeat=2):
                free = total - sum(weights[t] for t in closed[i] | closed[j])
                expected = (0 if i in closed[j] else
                            k * (k - 1) * weights[i] * weights[j] * free**(k - 2))
                assert observed[i][j] == expected
                count += 1
    assert count == 4096
    print(f"{count:,} ordered two-mark coefficients passed.")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    geometry()
    fourier()
    deletion()
    centroids()
    wronskian()
    ordered_marks()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
