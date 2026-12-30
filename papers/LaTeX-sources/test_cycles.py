from itertools import product

def pairings(remaining):
    if not remaining:
        yield {}
        return
    i, *rest = remaining
    for j in rest:
        for partial in pairings([x for x in rest if x != j]):
            yield partial | {i: j, j: i}

def test(tau, deltas):
    size = len(tau)
    sigma = [(tau[i] - 1) % size for i in range(size)]
    remaining = set(tau)
    while remaining:
        node = min(remaining)
        cycle = []
        heights = [0]
        while node in remaining:
            remaining.remove(node)
            cycle.append(node)
            heights.append(heights[-1] + deltas[node])
            node = sigma[node]
        assert node == cycle[0]
        if heights[-1] <= 0:
            start = heights.index(max(heights))
            assert start < len(cycle)
            current = cycle[start]
            degree = 0
            for _ in range(3 * size):
                degree += deltas[current]
                assert degree <= 0
                current = sigma[current]
            return
    raise AssertionError('No nonpositive cycle')

count = 0
for size in range(2, 11, 2):
    for pairing in pairings(range(size)):
        pairs = [(i,j) for i,j in pairing.items() if i < j]
        for shifts in product((-3,-1,1,3), repeat=len(pairs)):
            deltas = [0] * size
            for (i,j), shift in zip(pairs, shifts):
                deltas[i], deltas[j] = shift, -shift
            test(pairing, deltas)
            count += 1
print(count, "graded pairings checked")
