"""Exact first-order costs for user-specified six-edge side volumes.
SciPy proposes rational witnesses. Every bound is verified over the rationals.
Example: python weighted.py 1 2 4 8 16 32
"""
from itertools import combinations
from fractions import Fraction as F
import sys
import numpy as np
from scipy.optimize import linprog

V=range(6)
E=list(combinations(V,2))
triples=list(combinations(V,3))

def cost(d,groups):
    if len(d)!=6 or min(d)<=0:raise ValueError("Supply six positive volume ratios")
    M=[]
    for g in groups:
        t=[d[j]*(1+(j in g)) for j in V]
        M.extend([[t[v]/t[u] if i==u else t[u]/t[v] if i==v else F(0)
                   for u,v in E] for i in V])
    m=len(M)
    A=np.asarray(M,dtype=float)
    both=np.vstack((A,-A))
    values=[]
    def exact_dot(x,y):
        return sum(a*b for a,b in zip(x,y) if a and b)
    for k,target in enumerate(np.eye(15)):
        opt=linprog(-target,A_ub=both,b_ub=np.ones(2*m),bounds=(None,None))
        if not opt.success:raise ArithmeticError('No verified solution. '+opt.message)
        z=-opt.ineqlin.marginals
        for limit in (1000,100000,10000000,1000000000):
            x=[F(float(a)).limit_denominator(limit) for a in opt.x]
            dual=[F(float(a)).limit_denominator(limit) for a in z[:m]-z[m:]]
            if (all(abs(exact_dot(row,x))<=1 for row in M)
                and all(exact_dot(col,dual)==int(i==k) for i,col in enumerate(zip(*M)))
                and x[k]==sum(map(abs,dual))):
                values.append(x[k])
                break
        else: raise ArithmeticError('Rational reconstruction failed. No certificate for this input.')
    return max(values)

def evaluate(d):
    v=[cost(d,[(i,) for i in range(k)]+triples) for k in (5,6)]
    ratio=max(min(d[i],d[j])/max(d[i],d[j]) for i,j in E)
    assert v[1]<=F(11,10)*ratio and v[0]>=v[1]
    print('d =',' '.join(map(str,d)), '  25 rounds:', v[0], '  26 rounds:', v[1])
    return v

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    if sys.argv[1:]:
        evaluate(list(map(F,sys.argv[1:])))
    else:
        assert evaluate([F(1)]*6)==[F(11,10)]*2
        assert evaluate([F(1)]*5+[F(101,100)])[0]>F(11,10)
        assert evaluate([F(2**j) for j in V])[1]==F(11,20)
