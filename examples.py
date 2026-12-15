"""Exact squared-volume checks for Appendix C, using determinants of Gram matrices."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod


def det(a):
    n = len(a)
    return sum((-1)**sum(u > v for i, u in enumerate(p) for v in p[i+1:]) *
               prod(a[i][j] for i, j in enumerate(p)) for p in permutations(range(n)))


def inverse(a):
    def minor(i, j):
        return [r[:j]+r[j+1:] for l, r in enumerate(a) if l != i]
    n = len(a)
    return [[F((-1)**(i+j)*det(minor(j, i)), det(a)) for j in range(n)] for i in range(n)]


def volumes(g, t):
    # Work in primal edge coordinates. Incorporate the common scale only
    # at the end, by multiplying squared facet volumes by det(g).
    n = len(t)
    h = inverse(g)
    h = [[h[i][j]/(t[i]*t[j]) for j in range(n)] for i in range(n)]
    basis = [[F(i == j) for j in range(n)] for i in range(n)]
    zero = [F(0)]*n
    def inner(x, y):
        return sum(x[i]*h[i][j]*y[j] for i in range(n) for j in range(n))
    def sq(pts):
        diff = [[a-b for a, b in zip(p, pts[0])] for p in pts[1:]]
        return det([[inner(x, y) for y in diff] for x in diff])*det(g)/factorial(n-1)**2
    normal = [sum(row) for row in inverse(h)]
    foot = [x/sum(normal) for x in normal]
    assert min(foot) > 0
    assert all(inner(foot, p) == inner(foot, foot) for p in basis)
    sides = [basis[:i]+basis[i+1:] for i in range(n)]
    return sq(basis), [sq([zero]+p) for p in sides], [sq([foot]+p) for p in sides]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert volumes(identity(3), [1, F(1,2), F(1,2)]) == (6, [4,1,1], [F(8,3), F(1,6), F(1,6)])
    g = identity(4)
    for i, j, s in [(0,1,1), (0,2,-1), (3,1,-1), (3,2,1)]:
        g[i][j] = g[j][i] = F(s,4)
    assert det(g) == F(3,4)
    for m in (g, identity(4)):
        assert volumes(m, [1]*4) == (F(1,9), [F(1,36)]*4, [F(1,144)]*4)
    b, sides, pieces = volumes(g, [2,1,1,1])
    ratios = [1,F(5,4),F(3,4),1]
    assert all(b*p == (r*s)**2 for p,r,s in zip(pieces, ratios, sides))
    print("Appendix C passed. Baseline volumes match. Halving edge 1 separates the examples.")


if __name__ == "__main__":
    main()
