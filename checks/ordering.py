"""Check the rotation and orthogonal-swap graph in Proposition prop:weakmark.

Vertices are linear orders of the eight labelled spheres. This checks the
combinatorial step only, assuming the Hom table in Lemma lem:mckay.
"""
from itertools import permutations
from math import factorial


A, B = 0, 1
arms = ((2, 3), (4, 5), (6, 7))
canonical = tuple(range(8))
edges = {(A, B)}
for c, d in arms:
    edges.update(((A, c), (B, c), (c, d)))


def neighbours(order):
    yield order[1:] + order[:1]
    yield order[-1:] + order[:-1]
    for i, (x, y) in enumerate(zip(order, order[1:])):
        if (min(x, y), max(x, y)) not in edges:
            yield order[:i] + (y, x) + order[i + 2:]


def cyclic_signs(order):
    # Start just after A. Each bit says whether C comes before B.
    i = order.index(A)
    tail = order[i + 1:] + order[:i]
    return tuple(tail.index(c) < tail.index(B) for c, _ in arms)


def check():
    unseen = set(permutations(canonical))
    sizes = {}
    while unseen:
        start = unseen.pop()
        signs = cyclic_signs(start)
        assert signs not in sizes, "two components with the same cyclic orders"
        todo = [start]
        size = 0
        while todo:
            order = todo.pop()
            assert cyclic_signs(order) == signs
            size += 1
            for other in neighbours(order):
                if other in unseen:
                    unseen.remove(other)
                    todo.append(other)
        k = sum(signs)
        assert size == factorial(8) * factorial(k) * factorial(3-k) // factorial(4)
        sizes[signs] = size
    assert len(sizes) == 8 and sizes[cyclic_signs(canonical)] == 10080
    print("40320 orders: 8 components, 10080 orders in the marked component")


if __name__ == "__main__":
    check()
