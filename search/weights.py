#!/usr/bin/env python3
"""Reproduce weights.txt using Python 3.9+ and no external packages.

We solve the same bounded linear system as in the original search.
The free variables below give a direct enumeration in place of a solver.
j in Aj, Bj, Cj is the least variation weight for A and C, and the
middle variation weight for B. See README.md for the three types.
"""
from collections import Counter
from itertools import combinations_with_replacement


def possibilities(limit=9):
    variables = [("B", j) for j in range(1, 6)] + [("C", j) for j in range(-1, 5)]
    for n in range(1, limit+1):
        for chosen in combinations_with_replacement(variables, n):
            if ("C", -1) not in chosen and ("C", 0) not in chosen:
                continue
            multiplicity = Counter(chosen)
            B = Counter({j: multiplicity["B", j] for j in range(1, 6)})
            C = Counter({j: multiplicity["C", j] for j in range(-1, 5)})
            # The equations in weights -2 and -1.
            B[-1] = B[5]
            B[0] = 1 + B[4] + 2 * (C[4] - C[-1])
            if B[0] < 0 or n + B[-1] + B[0] > limit:
                continue

            def partial(j):
                orbit = 5 if j == 0 else int(abs(j) == 1)
                return 2*B[j] + B[j-1] + B[j+1] + 2*(C[j]+C[j-1]) - orbit

            # The equations in weights 0 and 1 determine A0-A4 and A1-A3.
            d0, d1 = partial(4)-partial(0), partial(3)-partial(1)
            if d0 % 4 or d1 % 4:
                continue
            A = Counter({0: max(0, d0//4), 4: max(0, -d0//4),
                         1: max(0, d1//4), 3: max(0, -d1//4)})
            free = limit - sum(A.values()) - sum(B.values()) - sum(C.values())
            for a04 in range(free//2 + 1):
                for a13 in range((free-2*a04)//2 + 1):
                    for a2 in range(free - 2*(a04+a13) + 1):
                        X = A + Counter({0: a04, 1: a13, 2: a2, 3: a13, 4: a04})
                        if C[-1] + C[0] == 1 and X[0] == 0:
                            continue
                        dims = {j: partial(j)+4*X[j] for j in range(-2, 7)}
                        if min(dims.values()) < 0:
                            continue
                        assert all(dims[j] == dims[4-j] for j in dims)
                        yield " ".join(k+str(j) for k, counts in zip("ABC", (X, B, C))
                                       for j in sorted(counts.elements()))


if __name__ == "__main__":
    for line in sorted(possibilities(), key=lambda s: (len(s.split()), s)):
        print(line)
