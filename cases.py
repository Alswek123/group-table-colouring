"""End-to-end regression tests on tables only. No factor series supplied."""
from itertools import product
from math import gcd
import random
from collections import Counter
from solve import solve
from verify import check


def table(elements, mul):
    idx = {x:i for i,x in enumerate(elements)}
    return [[idx[mul(x,y)] for y in elements] for x in elements]


def cyclic_action(m, q, a):
    assert pow(a,q,m) == 1 % m
    return table(list(product(range(m), range(q))),
                 lambda x,y: ((x[0] + pow(a,x[1],m)*y[0]) % m, (x[1]+y[1]) % q))


def heisenberg(q):
    def mul(x,y):
        i,j,k,s = x
        a,b,c,t = y
        for _ in range(s):
            a,b,c = -b,a,c-a*b
        return ((i+a)%3,(j+b)%3,(k+c+i*b)%3,(s+t)%q)
    return table(list(product(range(3),range(3),range(3),range(q))),mul)


def vector_case(sign, q):
    # V=F_5^2 acted on by a cyclic 3-group. The outer cyclic group acts
    # either by negation on V or by swapping coordinates and inverting C_3.
    def mul(x,y):
        a,b,i,s = x
        c,d,j,t = y
        if s % 2:
            if sign == -1:
                c,d,j=d,c,-j
            else:
                c,d=-c,-d
        for _ in range(i):
            c,d=-d,c-d
        return (a+c)%5,(b+d)%5,(i+j)%3,(s+t)%q
    return table(list(product(range(5),range(5),range(3),range(q))),mul)


def relabel(M,rng):
    n=len(M)
    p=list(range(n))
    rng.shuffle(p)
    inverse=[p.index(i) for i in range(n)]
    return [[inverse[M[x][y]] for y in p] for x in p]


def reject(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("bad input accepted")


def main():
    rng=random.Random(151)
    tests=Counter()
    def attempt(name,M):
        U=relabel(M,rng)
        ans=solve(U)
        assert check(U,ans)==len(M)
        tests[name]+=1
        return U,ans

    for n in range(2,130,2):
        attempt('cyclic',[[(i+j)%n for j in range(n)] for i in range(n)])
    for q in (2,4,8,16,32):
        for m in range(3,160//q+1,2):
            for a in range(2,m):
                if gcd(a,m)==1 and pow(a,q,m)==1:
                    attempt('cyclic action',cyclic_action(m,q,a))
    for q in (4,8):
        attempt('Heisenberg rotation',heisenberg(q))
    for q in (2,4):
        for sign in (1,-1):
            attempt('irreducible vector layer',vector_case(sign,q))
    for m,q,a in [(7,6,2),(7,6,3),(13,6,3),(13,12,2),(19,6,8),(9,18,4),(27,6,10)]:
        attempt('odd order inner action',cyclic_action(m,q,a))
    for exp in (2,3,4):
        attempt('inversion of elementary abelian',
                table(list(product(*([range(3)]*exp),range(2))),
                      lambda x,y: tuple((a+(-1)**x[-1]*b)%3 for a,b in zip(x[:-1],y[:-1]))
                                  + ((x[-1]+y[-1])%2,)))
    U,C=attempt('mutation control',cyclic_action(3,2,2))
    C[0][0]=C[0][1]
    reject(lambda:check(U,C))
    reject(lambda:solve([[i^j for j in range(4)] for i in range(4)]))
    reject(lambda:solve([[0,1],[0,1]]))
    reject(lambda:solve([[0,1,2],[1,2,0],[2,0,1]]))
    reject(lambda:solve([[0,1,2,3,4],[1,0,3,4,2],[2,3,4,0,1],[3,4,1,2,0],[4,2,0,1,3]]))
    for key,num in sorted(tests.items()):
        print(key,num)
    print(sum(tests.values()),'relabelled inputs checked, including repeated isomorphism types.')
    print('One invalid colouring and four invalid or out-of-scope inputs rejected.')


if __name__ == '__main__':
    main()
