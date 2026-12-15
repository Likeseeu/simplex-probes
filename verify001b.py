"""Independent exact checks for appendix 001-B. Python >= 3.9, standard library.
Run without -O. In the program edge labels start at 0. No data or network access.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, isqrt, comb
from collections import Counter


def rank(rows):
    """Integer row operations preserving rational rank."""
    pivots = {}
    for row in rows:
        a = list(row)
        for j in range(len(a)):
            if not a[j]:
                continue
            if j not in pivots:
                pivots[j] = a
                break
            b = pivots[j]
            a = [b[j]*x-a[j]*y for x,y in zip(a,b)]
            g = gcd(*a)
            if g > 1:
                a = [x//g for x in a]
    return len(pivots)


def kernel(A):
    """Basis of the right kernel. Exact, integer-scaled rows of the basis matrix."""
    a = [list(v) for v in A]
    n = len(a[0])
    pivots = []
    for j in range(n):
        k = len(pivots)
        first = next((i for i in range(k,len(a)) if a[i][j]),None)
        if first is None:
            continue
        a[k],a[first] = a[first],a[k]
        pivots.append(j)
        for i,b in enumerate(a):
            if i != k and b[j]:
                r = [a[k][j]*x-b[j]*y for x,y in zip(b,a[k])]
                g = gcd(*r) or 1
                a[i] = [x//g for x in r]
    free = sorted(set(range(n))-set(pivots))
    scale = 1
    for i,j in enumerate(pivots):
        scale *= a[i][j]
    Z = [[scale*int(i==j) for j in free] for i in range(n)]
    for i,j in enumerate(pivots):
        Z[j] = [-(scale//a[i][j])*a[i][s] for s in free]
    assert all(sum(x*y for x,y in zip(t,v)) == 0 for t in A for v in zip(*Z))
    return Z


def rank_gap(A):
    Z = kernel(A)
    pairs = list(combinations_with_replacement(range(len(Z[0])),2))
    return len(pairs)-rank([[z[i]*z[j] for i,j in pairs] for z in Z])


def direct_gap(A):
    """Independent check with the original symmetric zero-diagonal unknowns."""
    n = len(A[0])
    pairs = list(combinations(range(n),2))
    return len(pairs)-rank(([t[j] if i==k else t[i] if j==k else 0
                             for i,j in pairs] for t in A for k in range(n)))


def rows(n,groups,p=2,q=1):
    # A test vector is multiplied by q to keep integer entries. Length ratio = q/p.
    return [[p if i in S else q for i in range(n)] for S in groups]


def triples(n):
    if n==3:
        return []
    if n==4:
        return [(0,1,2)]
    if n==5:
        return [(2,3,4),(1,3,4)]
    if n==6:
        return [(0,1,j) for j in (2,3,4)]
    d = (isqrt(8*n+1)-1)//2
    N = d*(d+1)//2
    groups = [(i,j,d+h) for h,(i,j) in enumerate(combinations(range(d),2))]
    if n == N:
        return groups[1:]
    return groups+[(0,1,j) for j in range(N,n-1)]


def optional(n,k):
    if k==1 or (k==2 and n<=7):
        return [(i,) for i in range(n-2)]
    if k==2:
        return [(0,1),(0,2),(3,4),(3,5)]+[(i,) for i in range(7,n)]
    if n==6:
        return [(0,4,5),(1,3,5),(2,3,4)]
    return [()]+triples(n)


def sweep(n,choices,m):
    counts = Counter()
    for groups in combinations_with_replacement(choices,m):
        A = rows(n,groups)
        # Cache by edge permutation equivalence. Rounds are unordered.
        code = tuple(sorted(zip(*A)))
        if code not in cache:
            gap = rank_gap(A)
            assert gap == direct_gap(A)
            cache[code] = gap
        gap = cache[code]
        counts[gap] += 1
        if n == 6:
            assert (gap==0) == (len(set(code))==6 and not
                                ((1,1,1) in code and (2,2,2) in code))
    print(f'n={n}: total={sum(counts.values())}, successful={counts[0]}, '
          f'gap histogram={sorted(counts.items())}')
    return counts


def determinant_check():
    # Entries are powers of s. Expand all seven determinants as integer polynomials.
    codes = list(product((0,1), repeat=3))[:-1]
    for missing in codes:
        rows_used = [x for x in codes if x != missing]
        exponents = [[x[i]+x[j] for i,j in combinations_with_replacement(range(3),2)]
                     for x in rows_used]
        coeff = [0]*13
        for perm in permutations(range(6)):
            inversions = sum(perm[i]>perm[j] for i,j in combinations(range(6),2))
            coeff[sum(exponents[i][perm[i]] for i in range(6))] += (-1)**inversions
        a,b = (9,3) if not any(missing) else (8,2)
        expected = [0]*13
        for i,j in product(range(a+1),range(b+1)):
            expected[i+j] += (-1)**(a-i)*comb(a,i)*comb(b,j)
        assert coeff == expected or coeff == [-v for v in expected]
    print('All seven polynomial determinant identities passed.')


cache = {}
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    determinant_check()
    for n,k,m,expected in [(6,6,3,1560),(6,3,3,840),(7,2,4,0)]:
        choices = [c for s in range(k+1) for c in combinations(range(n),s)]
        cnt = sweep(n,choices,m)
        assert cnt[0] == expected
    count = 0
    for n in range(3,41):
        d = (isqrt(8*n+1)-1)//2
        for p,q in [(2,1),(3,1),(1,2),(10,9)]:
            for k in (1,2,3,4):
                if k==4:
                    groups = [()]+triples(n)
                    assert all(len(s)==3 for s in groups[1:])
                    target = n-d+int(n==6)
                else:
                    groups = optional(n,k)
                    assert max(map(len,groups))<=k
                    target = n-2 if k==1 else n-2-int(n>=8) if k==2 else n-d
                assert len(groups)==target
                A = rows(n,groups,p,q)
                assert rank_gap(A)==0
                if n<=12:
                    assert direct_gap(A)==0
                count += 1
    print(f'{count} exact checks passed across n=3..40; n<=12 also checked directly.')
