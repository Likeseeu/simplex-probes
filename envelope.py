"""Sharp angle envelope and extremizers. NumPy needed only for matrix checks."""
from math import sqrt, asin, degrees
GOLD = (sqrt(5)-1)/2

def energy(n,r):
    """Minimum squared off-diagonal energy at absolute inverse correlation r."""
    assert n >= 3 and 0 <= r <= 1
    if r <= GOLD:
        return r*r
    k = 2*(n-3)/(n-2)
    return r*r-(r*(1+r)-1)**2/((1+r)**2-k)

def envelope(n,u):
    """Return absolute cosine bound. Energy is u**2. One denotes a supremum."""
    assert n>=3 and u>=0
    if u<=GOLD: return u
    if u*u>=n/(2*(n-1)): return 1.
    left,right=GOLD,1.
    for _ in range(70):
        mid=(left+right)/2
        if energy(n,mid) < u*u: left=mid
        else: right=mid
    return right

def extreme(n,r):
    import numpy as np
    assert n>=3 and 0<=r<1
    m=n-2
    k=2*(m-1)/m
    x=0 if r<=GOLD else (r*(1+r)-1)/((1+r)**2-k)
    lam=1-k*x
    v=np.ones(m)/sqrt(m)
    W=np.eye(m) if m==1 else (1+(1-lam)/(m-1))*np.eye(m)-((1-lam)/(m-1))*np.ones((m,m))
    C=np.eye(n)
    C[2:,2:]=W
    C[0,1]=C[1,0]=r-(1+r)*x
    C[0,2:]=C[2:,0]=sqrt(lam*x)*v
    C[1,2:]=C[2:,1]=-sqrt(lam*x)*v
    return C

def test():
    import numpy as np
    rng=np.random.default_rng(20261215)
    exact=random=0
    for n in range(3,31):
        for r in [0,.1,.4,GOLD-1e-6,GOLD,GOLD+1e-6,.7,.8,.9,.99,.9999]:
            C=extreme(n,r)
            assert np.linalg.eigvalsh(C)[0]>0
            P=np.linalg.inv(C)
            assert abs(abs(P[0,1])/sqrt(P[0,0]*P[1,1])-r)<3e-10
            assert abs(np.sum(np.triu(C,1)**2)-energy(n,r))<2e-12
            assert abs(envelope(n,sqrt(energy(n,r)))-r)<1e-9
            exact+=1
        for _ in range(100):
            H=rng.standard_normal((n,n))
            H=np.triu(H,1)
            H=H*rng.uniform(.01,.99)/np.linalg.norm(H)
            C=np.eye(n)+H+H.T
            if np.linalg.eigvalsh(C)[0]<=0: continue
            P=np.linalg.inv(C)
            q=np.sqrt(P.diagonal())
            r=np.max(np.abs(np.triu(P/np.outer(q,q),1)))
            assert energy(n,r)<=np.sum(H**2)+1e-11
            random+=1
    print(exact,'extremizers and',random,'positive-definite random cases passed.')
    for u in [.25,.5,GOLD,.7,.75]:
        old=min(1.,u/sqrt(1-(1-2/6)*u*u))
        print('n=6  u=%.6f  old=%.6f  sharp=%.6f degrees' %
              (u,degrees(asin(old)),degrees(asin(envelope(6,u)))))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    test()
