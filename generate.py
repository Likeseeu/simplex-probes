"""Generate candidate certificates with SciPy. Verification is separate and exact."""
from itertools import combinations
from fractions import Fraction as F
import json
import numpy as np
from scipy.optimize import linprog
from verify import profiles, orbits, matrix

def rational(v):
    return [str(F(float(y)).limit_denominator(1000000)) for y in v]

def make(A):
    A = np.array(A,dtype=float)
    both = np.vstack([A,-A])
    for unit in np.eye(15):
        sol = linprog(-unit,A_ub=both,b_ub=np.ones(36),bounds=(None,None),method='highs')
        if not sol.success:
            raise ValueError(sol.message)
        z = -sol.ineqlin.marginals
        yield [rational(sol.x),rational(z[:18]-z[18:])]

if __name__ == '__main__':
    data = {}
    for d in profiles:
        for key,T in orbits(d).items():
            data[key] = list(make(matrix(T,d)))
    with open('certificates.json','w') as f:
        json.dump(data,f,sort_keys=True,separators=(',',':'))
    print('Generated',len(data),'candidate orbits. Run python verify.py.')
