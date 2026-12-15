"""Check the printed degree endpoints against exact rational cosine bounds."""
from verify import profiles, orbits, valid_designs, label, key_of, check_lp, matrix, check_bounds
from fractions import Fraction as F
import json

# Printed endpoints expressed in units of 10^-4 degree.
table = [
 ('111111','12/34/135',3,360,8496,8689,10179),
 ('111112','12/34/135',10,60,5388,5498,5658),
 ('222221','12/36/134',10,120,6943,7140,8561),
 ('111122','12/34/135',22,24,6212,6391,7123),
 ('111222','12/34/145',30,36,5765,5948,7775)]

def atan_interval(x):
    y=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(10))
    return y, y+x**21/21

# Machin identity, with alternating Taylor enclosures.
a,b=atan_interval(F(1,5))
c,d=atan_interval(F(1,239))
pi_low,pi_high=16*a-4*d,16*b-4*c
assert 3<pi_low<pi_high<4

def sin_interval(num):
    x=pi_low*num/1800000
    y=pi_high*num/1800000
    assert 0<x<y<F(1,10)
    return x-x**3/6+x**5/120-x**7/5040, y-y**3/6+y**5/120

def main():
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    cert=json.load(open('certificates.json'))
    assert [row[0] for row in table]==profiles
    for prof,name,count,ties,low,high,rival in table:
        plans=orbits(prof)
        assert len(plans)==count
        key=next(k for k,T in plans.items() if label(T)==name)
        assert sum(key_of(T,prof)==key for T in valid_designs())==ties
        for k,T in plans.items():
            l,u,s=check_bounds(check_lp(matrix(T,prof),cert[k]))
            if k==key:
                assert sin_interval(low)[1]<l<=u<sin_interval(high)[0]
            else:
                assert l>sin_interval(rival)[1]
        assert sin_interval(rival)[1]<F(1,40)
        assert high<rival
    print('All five rows, tie counts and outward degree bounds verified exactly.')

if __name__=='__main__': main()
