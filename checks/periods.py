"""Enumerate finite period data and marking changes in mirror §24."""
from itertools import combinations, permutations


class Group:
    """C_a x C_b, encoded as i+a*j for (i,j)."""
    def __init__(self, a, b):
        assert b % a == 0
        self.all = range(a*b)
        self.add = [[(i % a + j % a) % a + a * ((i // a + j // a) % b)
                     for i in self.all] for j in self.all]
        self.neg = [row.index(0) for row in self.add]
        self.double = [self.add[i][i] for i in self.all]

    def total(self, *args):
        x = 0
        for y in args:
            x = self.add[x][y]
        return x

    def spans(self, values):
        seen, stack = {0}, [0]
        while stack:
            x = stack.pop()
            for y in values:
                z = self.add[x][y]
                if z not in seen:
                    seen.add(z)
                    stack.append(z)
        return len(seen) == len(self.all)

    def cubic(self, p):
        excluded = {self.total(*t) for t in combinations(p, 3)}
        s = self.total(*p)
        for lam in set(self.all) - excluded:
            if self.double[lam] != s and self.spans((*p, lam)):
                yield lam

    def quadric(self):
        # In x_0+B write x_i = x_0+y_i, 2x_0 = t, y_0=0.
        for t in self.all[1:]:
            for ys in combinations(self.all[1:], 5):
                if any(self.total(t, i, j) == 0 for i, j in combinations((0, *ys), 2)):
                    continue
                if self.spans((*ys, t)):
                    return True
        return False


def finite():
    count = 0
    for n in range(1, 17):
        for a in range(1, n + 1):
            if n % (a * a):
                continue
            b = n // a
            g = Group(a, b)
            solutions = sum(1 for sub in combinations(g.all[1:], 5)
                            for _ in g.cubic((0, *sub)))
            assert bool(solutions) == (n >= 12 or (a, b) == (3, 3))
            assert g.quadric() == (n >= 10 or (a, b) == (2, 4))
            count += 1
    print("realizability up to order 16:", count, "groups")
    for b in range(12, 121):
        assert (1 if b in (12, 15) else 0) in Group(1, b).cubic(range(6))
    for a in range(2, 13):
        for b in range(6, 25):
            if b % a == 0:
                assert 1 in Group(a, b).cubic(range(0, a * 6, a))
    for a, lam in [(3, 1), (4, 12), (5, 10)]:
        assert lam in Group(a, a).cubic(range(6))


def orbit(marks, changes):
    stack = [min(marks)]
    seen = set(stack)
    while stack:
        for state in changes(stack.pop()):
            if state not in seen:
                stack.append(state)
                seen.add(state)
    assert seen == marks
    return len(seen)


def cubic_orbit(g, expected):

    def normalize(p, l):
        u = g.neg[p[-1]]
        return tuple(g.add[i][u] for i in p), g.total(l, u, u, u)

    def changes(mark):
        p, l = mark
        # A plane quadratic transformation and adjacent transpositions.
        t = g.add[l][g.neg[g.total(*p[:3])]]
        yield normalize(tuple(g.add[t][i] for i in p[:3]) + p[3:], g.add[l][t])
        for i in range(5):
            yield normalize(p[:i] + (p[i+1], p[i]) + p[i+2:], l)

    marks = {normalize(p, l) for ps in combinations(g.all, 6) if 0 in ps
             for l in g.cubic(ps) for p in permutations(ps)}
    assert orbit(marks, changes) == expected
    print("order", len(g.all), "cubic markings:", len(marks), "one orbit")


def minimal_quadric():
    g = Group(2, 4)

    def normalize(xs):
        return min(tuple(g.add[t][i] for i in xs) for t in g.all if g.double[t] == 0)

    def changes(x):
        yield normalize((x[0], g.neg[x[1]], g.neg[x[2]], *x[3:]))
        for i in range(1, 5):
            yield normalize(x[:i] + (x[i+1], x[i]) + x[i+2:])

    marks = {normalize(xs) for xs in permutations(g.all, 6)
             if g.double[xs[0]] and not any(g.add[i][j] == 0 for i, j in combinations(xs, 2))}
    assert orbit(marks, changes) == 240
    print("C2 x C4 quadric markings:", len(marks), "one orbit")


def cyclic_twelve(forget_J):
    # Represent x_i in C24, with the common image B=2*C24. Shifting all
    # by 12 gives the same map D6 -> B. Keep order and signs initially.
    def normalize(xs):
        return xs if xs[0] < 12 else tuple((i+12) % 24 for i in xs)

    def changes(x):
        if forget_J:
            yield normalize(tuple((-i) % 24 for i in x))
        yield normalize(((-x[0]) % 24, *x[1:]))
        yield normalize((x[0], (-x[1]) % 24, (-x[2]) % 24, *x[3:]))
        for i in range(1, 5):
            yield normalize(x[:i] + (x[i+1], x[i]) + x[i+2:])

    def extend(xs, choices):
        if len(xs) == 6:
            yield xs
            return
        for j in choices:
            yield from extend(xs+(j,), choices - {j, (-j) % 24})

    for parity in (0, 1):
        S = set(range(parity, 24, 2))
        remaining = {x for i in S if 0 < i < 12 for x in extend((i,), S-{i, 24-i})}
        n = len(remaining)
        count = 0
        while remaining:
            count += 1
            stack = [remaining.pop()]
            while stack:
                for target in changes(stack.pop()):
                    if target in remaining:
                        stack.append(target)
                        remaining.remove(target)
        print("C12 quadric, forget J marking", forget_J, "parity", parity, n, "markings,", count, "orbits")
        assert count == (15, 3 if forget_J else 6)[parity]


if __name__ == "__main__":
    finite()
    cubic_orbit(Group(3, 3), 1920)
    cubic_orbit(Group(1, 12), 17280)
    minimal_quadric()
    cyclic_twelve(False)
    cyclic_twelve(True)
