"""Reproduce the conditioning table and check the geometric identities.
Python 3.9+ and NumPy. No network, input data or third-party project code.
"""
from itertools import combinations, product
from fractions import Fraction
from math import asin, degrees, factorial, sqrt
import numpy as np


def design(masks, rho=0.5):
    return np.where(np.array(masks, dtype=int), 1.0/rho, 1.0)


def operator(A, d):
    n, m = A.shape
    pairs = list(combinations(range(n), 2))
    mat = np.zeros((n, m, len(pairs)))
    for k,(i,j) in enumerate(pairs):
        mat[i,:,k] = d[j]*A[j]/(d[i]*A[i])
        mat[j,:,k] = d[i]*A[i]/(d[j]*A[j])
    return mat.reshape(n*m, -1)


def scores(M):
    sigma = np.linalg.svd(M, compute_uv=False)[-1]
    local = np.linalg.norm(np.linalg.pinv(M), axis=1).max()
    return sigma, local


def angle_bound(n, u):
    if u >= 1/sqrt(2-2/n):
        return np.pi/2
    return asin(u/sqrt(1-(1-2/n)*u*u))


def geometry(V, A):
    # All edge vectors are columns. Do not use the dual formula for the volumes.
    n = len(V)
    def volume(X):
        W = X[:,1:]-X[:,[0]]
        return np.prod(np.linalg.svd(W,compute_uv=False))/factorial(n-1)
    def sides(X):
        for i in range(n):
            F = X.copy()
            F[:,i] = 0
            yield F
    d = np.array([volume(F) for F in sides(V)])
    residuals = []
    for t in A.T:
        U = V/t
        a = np.linalg.solve(U.T,np.ones(n))
        H = a/(a@a)
        assert np.min(np.linalg.solve(U,H)) > 0
        B = volume(U)
        col = []
        for i,F in enumerate(sides(U)):
            S = volume(F)
            F[:,i] = H
            P = volume(F)
            col.append(B*P/S**2-1)
        residuals.append(col)
    return d,np.array(residuals).T.ravel()


def above(M, a):
    """Test sigma_min > a/10**7 by exact positive-definiteness pivots."""
    data = (2*M).astype(int)
    assert np.array_equal(data,2*M)
    B = [[Fraction(10**14*int(x)-4*a*a*int(i==j))
          for j,x in enumerate(row)] for i,row in enumerate(data.T@data)]
    while B:
        if B[0][0] <= 0:
            return False
        B = [[row[j]-row[0]*B[0][j]/B[0][0] for j in range(1,len(B))]
             for row in B[1:]]
    return True


def experiment():
    codes = [x for x in product((0,1),repeat=3) if 0 < sum(x) < 3]
    designs = {'balanced': codes}
    for weight in (1,2):
        missing = next(x for x in codes if sum(x)==weight)
        for const in [0,1]:
            designs[f'drop{weight}+{const*111:03d}'] = [
                (const,)*3 if x==missing else x for x in codes]
    print('Design, sigma_min, local constant, angle bound (deg) at 0.001 per entry')
    for (key, masks), a in zip(designs.items(),[733717,1186840,1997279,1444984,2325832]):
        A = design(masks)
        M = operator(A,np.ones(6))
        assert above(M,a) and not above(M,a+1)
        sigma,L = scores(M)
        print(f'{key:15s} {sigma:.8f} {L:.8f} '
              f'{degrees(angle_bound(6,sqrt(18)*0.001/sigma)):.8f}')
    rng = np.random.default_rng(20261215)
    count = 0
    for masks in designs.values():
        for rho in [0.5, 1/3, 0.9, 2.0]:
            A = design(masks,rho)
            for _ in range(10):
                V = np.eye(6)+rng.normal(size=(6,6))*0.002
                V = V*rng.uniform(0.7,1.3,6)
                d,y = geometry(V,A)
                M = operator(A,d)
                G = np.linalg.inv(V.T@V)
                a = np.sqrt(G.diagonal())
                h = (G/np.outer(a,a))[np.triu_indices(6,1)]
                np.testing.assert_allclose(y,M@h,rtol=1e-8,atol=5e-13)
                sigma,L = scores(M)
                u = np.linalg.norm(y)/sigma
                cos = (V.T@V)/np.outer(np.linalg.norm(V,axis=0),np.linalg.norm(V,axis=0))
                max_cos = np.max(abs(cos[np.triu_indices(6,1)]))
                assert np.linalg.norm(h) <= u+1e-11
                assert asin(max_cos) <= angle_bound(6,u)+1e-11
                count += 1
    print(count, 'direct geometric checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    experiment()
