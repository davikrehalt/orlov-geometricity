"""Verify the order-eleven orbit and intersection calculation, Lemma 4.2.
Run with Python 3, no additional packages.
"""
from itertools import combinations_with_replacement, product

def direction(a):
    return min(a % 11, -a % 11)

def orbit(weights):
    return {tuple(sorted(direction(t * a) for a in weights))
            for t in range(1, 11)}

choices = [
    ((1, 2), (0, 1, 2), 4),
    ((1, 3), (0, 1, 2, 3), 5),
    ((1, 2, 3), (0, 1, 2), 5),
    ((1, 2, 4), (0, 1, 2), 5),
    ((1, 1, 2), (0, 1), 9),
    *[((1, 1, b), (0, 1), b) for b in range(3, 6)],
]

all_weights = {w for n in (2, 3)
               for w in combinations_with_replacement(range(1, 6), n)
               if len(set(w)) > 1}
checked = set()
for weights, vertices, j in choices:
    new_orbit = orbit(weights)
    assert not checked.intersection(new_orbit)
    checked |= new_orbit
    assert j not in vertices
    m = len(vertices)
    def pair(b, c):
        return -2 if b == c else weights.count(direction(b-c))
    for b, c in product(range(m), repeat=2):
        expected = -2 if b == c else int((b-c)%m == 1) + int((c-b)%m == 1)
        assert pair(vertices[b], vertices[c]) == expected
    assert sum(pair(b, j) for b in vertices) == 1
assert checked == all_weights
print("Verified", len(checked), "multisets in", len(choices), "orbits.")

