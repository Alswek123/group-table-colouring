"""Base of the four translates lemma, and the failure of a uniform five-shift claim."""
from itertools import product,combinations
from collections import Counter
A=list(product(range(3),repeat=4))
def ok(x,y):
    a,b,c,d=[u-v for u,v in zip(x,y)]
    return (a*d-b*c)%3!=0
bits=[sum(1<<j for j,y in enumerate(A) if ok(x,y)) for x in A]
counts=Counter((bits[0]&bits[i]&bits[j]&bits[k]).bit_count() for i,j,k in combinations(range(1,81),3))
print('four distinct shifts, translated to contain zero:',sum(counts.values()),'minimum choices:',min(counts))
assert min(counts)>0 and sum(counts.values())==82160
five=[(0,0,0,0),(0,0,0,1),(0,0,0,2),(0,0,1,0),(0,0,2,0)]
assert not any(all(ok(x,y) for y in five) for x in A)
print('five shifts with no common avoiding matrix:',five)
