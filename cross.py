"""Cross-check the lower certificate covering argument with no design symmetry pruning."""
from fractions import Fraction as F
import json
from pathlib import Path
from itertools import permutations,combinations

def mask(row,a):
    # Reconstruct the matrix, including both triangles, as exact fractions.
    X=[[F(0)]*6 for _ in range(6)]
    for (i,j),v in zip(combinations(range(6),2),row[1:]):
        X[i][j]=X[j][i]=F(v,row[0])
    assert max(abs(x) for r in X for x in r)>=a
    failed=[]
    # Number each choice by its own six-bit mask, then compress to 42 bits.
    labels=[s for s in range(64) if s.bit_count()<=3]
    for g in labels:
        t=[1+((g>>i)&1) for i in range(6)]
        if any(abs(sum(x*y for x,y in zip(r,t)))>t[i] for i,r in enumerate(X)):
            failed.append([i for i in range(6) if g>>i&1])
    index={s:i for i,s in enumerate(labels)}
    return {sum(1<<index[sum(1<<p[j] for j in g)] for g in failed)
            for p in permutations(range(6))}

def alternative(rows,a,cap):
 clauses=sorted(set.union(*(mask(row,a) for row in rows)),key=lambda c:(c.bit_count(),c))
 kills=[0]*42
 for j,c in enumerate(clauses):
  for i in range(42):
   if c>>i&1:kills[i]|=1<<j
 count=0
 def solve(active,allowed,left):
  nonlocal count
  count+=1
  assert active
  if left==0:return
  cand=allowed
  more=active
  used=0
  b=0
  # Only inspect up to 32 unsatisfied clauses. Any one is safe to branch on.
  for _ in range(32):
   if not more:break
   ix=more&-more
   more-=ix
   opt=allowed & clauses[ix.bit_length()-1]
   if not opt:return
   if not opt&used:
    b+=1
    if b>left:return
    used|=opt
   if opt.bit_count()<cand.bit_count():cand=opt
  while cand:
   bit=cand&-cand
   cand-=bit
   allowed-=bit
   solve(active & ~kills[bit.bit_length()-1],allowed,left-1)
 solve((1<<len(clauses))-1,(1<<42)-1,cap)
 return count
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 for b in json.loads(Path('frontier.json').read_text()):
  print(b['stop'],alternative(b['witnesses'],F(b['value']),b['stop']),flush=True)
