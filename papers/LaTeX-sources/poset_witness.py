"""Find an explicit obstruction to a Serre return on every supplied poset.

Usage with the printed list: python3 poset_witness.py
Usage with new compiler output: python3 poset_witness.py file.txt [file2.txt]
Use - as a filename for standard input. Pass --list to print all witnesses.
Requires Python 3.9 or later. No add-on packages are used.
"""
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from math import gcd, isqrt, lcm


def require(test, msg="check failed"):
    if not test:
        raise ValueError(msg)


def components(vertices, edges):
    graph = {x: set() for x in vertices}
    for x, y in edges:
        graph[x].add(y)
        graph[y].add(x)
    remaining = set(vertices)
    result = []
    while remaining:
        stack = [remaining.pop()]
        part = set(stack)
        while stack:
            adjacent = graph[stack.pop()] & remaining
            stack.extend(adjacent)
            remaining -= adjacent
            part.update(adjacent)
        result.append(tuple(sorted(part)))
    return tuple(sorted(result))


def parse(line):
    n, b, *down = [int(v) for v in line.split()]
    require(len(down) == n and 4 <= n <= 12 and b > 0)
    vertices = set(range(n))
    order = set()
    for y, preds in enumerate(down):
        require(0 <= preds < 2**y and (y == 0 or down[y-1] <= preds))
        for x in range(y):
            if preds & (1 << x):
                require(down[x] & preds == down[x], "not transitive")
                order.add((x, y))
    require(len(components(vertices, order)) == 1, "disconnected")
    return vertices, order


def find_witness(vertices, order):
    for v in sorted(vertices):
        lower = {x for x, y in order if y == v}
        upper = {y for x, y in order if x == v}
        support = lower | upper
        other = vertices - support - {v}
        g_edges = {(x, y) for x, y in order
                   if v not in (x, y) and not (x in lower and y in upper)}
        h_edges = {(x, y) for x, y in order
                   if {x, y} <= lower or {x, y} <= upper}
        for z in other:
            h_edges.update((x, y) for x in lower for y in upper
                           if (x, z) in order and (z, y) in order)
        g_parts = components(vertices - {v}, g_edges)
        h_parts = components(support, h_edges)
        require(all(any(set(h) <= set(g) for g in g_parts) for h in h_parts))
        require(all(support & set(g) for g in g_parts))
        if len(h_parts) > len(g_parts):
            return ("link", len(g_parts), len(h_parts)), (v, g_parts, h_parts)
    for tag, relation in (("block", order), ("dual", {(y,x) for x,y in order})):
        result = find_block(vertices, relation)
        if result is not None:
            b, d = result
            return (tag, len(b), len(d)), (b, d)
    raise ValueError("no obstruction found")


def find_block(vertices, relation):
    # b is a lower ideal with an extremum. d is one connected
    # component of the part outside b lying above any point of b.
    # Test the rectangle and exhibit a path avoiding all its arrows.
    for size in range(1, len(vertices)):
        for b in combinations(sorted(vertices), size):
            if any(x not in b and y in b for x, y in relation):
                continue
            if not any(all(x == y or (x,y) in relation for y in b) or
                       all(x == y or (y,x) in relation for y in b) for x in b):
                continue
            upper = {y for x, y in relation if x in b and y not in b}
            restricted = {(x,y) for x,y in relation if x in upper and y in upper}
            for d in components(upper, restricted):
                rect = set(product(b, d))
                if not rect <= relation:
                    continue
                outside = relation - rect
                # Direct verification of the three conditions.
                require(not any(x in d and y not in d for x,y in relation))
                require(not any((x,z) in relation and (z,y) in relation
                                for x,y in rect for z in vertices-set(b)-set(d)))
                if any(b[0] in comp and d[0] in comp
                       for comp in components(vertices, outside)):
                    return b, d
    return None


def check_constants():
    prime = 1000003
    require(all(prime % x for x in range(2, isqrt(prime)+1)))
    # phi(r)^2 >= r/2, so r <= 288 suffices up to rank twelve.
    for n in range(4, 13):
        orders = [r for r in range(1, 2*n*n+1)
                  if sum(gcd(j, r) == 1 for j in range(1, r+1)) <= n]
        require(lcm(*orders) == (120,120,2520,2520,5040,5040,
                                  55440,55440,720720)[n-4])


def verify(stream, show):
    stats = Counter()
    for line_number, line in enumerate(stream, 1):
        try:
            vertices, order = parse(line)
            key, proof = find_witness(vertices, order)
        except ValueError as exc:
            raise ValueError(f"line {line_number}: {line!r}") from exc
        stats[(len(vertices),) + key] += 1
        if show:
            print(line_number, key, proof)
    return stats


if __name__ == "__main__":
    check_constants()
    show = "--list" in sys.argv[1:]
    files = [v for v in sys.argv[1:] if v != "--list"]
    if not files:
        files = [Path(__file__).with_name("poset_candidates.txt")]
    totals = Counter()
    for f in files:
        if f == "-":
            totals.update(verify(sys.stdin, show))
        else:
            with open(f, encoding="ascii") as stream:
                totals.update(verify(stream, show))
    print("n  test  G_or_B  H_or_D  count")
    for key, count in sorted(totals.items()):
        print(*key, count)
    print("verified", sum(totals.values()), "rows")
