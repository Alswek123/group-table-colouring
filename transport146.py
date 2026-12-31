"""Transport across all 2-adic sectors in paper.md section 7. Uses check146.py."""
from check146 import Group,Step,Line,ordinary,colouring,digit
from itertools import product,combinations
from collections import defaultdict,Counter

def test(h,name,gamma,*digits):
    assert h>=2 and h&(h-1)==0
    one=G=Group([[0]],[0]);steps=[]
    for p,kw in digits:
        S=Step(G,p,**kw);steps.append(S);G=S.next
    m=G.n;n=m*2*h
    gam=[list(G.D)]
    for _ in range(2*h):gam.append([gamma(x) for x in gam[-1]])
    assert gam[h]==G.A and gam[2*h]==gam[0]
    assert all(gamma(G.M[x][y])==G.M[gamma(x)][gamma(y)] for x,y in product(G.D,repeat=2))
    def act(k,x):return gam[k%(2*h)][x]
    group=defaultdict(list)
    for a in range(h):
        delta,b=divmod(a,h//2);i=2*(b+delta)%h;j=(i+2*a)%h;eps=(i+2*a)//h%2
        s=(2*i+2*a)%(2*h)
        group[j].append((a,i,eps,s))
    blocks=[];R=defaultdict(list);C=defaultdict(list);W=defaultdict(list)
    for j,items in group.items():
        assert len(items)==2
        for val,(a,i,e,s) in enumerate(items):
            lines=[Line(one,[0],[0],0)]
            last=1
            for S in steps:
                scale=m//S.next.n
                def fold(k):
                    return next(u for u in range(3) if act(e*h-i,(3*k.Y+u)*scale)//scale%3==val)
                lines=ordinary(S,lines,fold,lastCarry=last)
                if S.q==3:last=3
                elif last>1:last*=S.q
            for k in lines:
                z=len(blocks);blocks.append((k,a,i,e))
                R[i,k.X].append(z);C[s,k.Z].append(z);W[j,act(e*h-i,k.Y)].append(z)
    def twobits(pairs):
        g={l:[] for l in range(len(blocks))}
        for p,q in pairs:g[p].append(q);g[q].append(p)
        return colouring(g)
    assert max(map(len,C.values()))<=2 and max(map(len,W.values()))<=3
    r=twobits(list(R.values())+[L[:2] for L in W.values() if len(L)==3])
    c=twobits([L for L in C.values() if len(L)==2]+[(p,q) for L in W.values() for p,q in combinations(L,2)
              if r[p]^blocks[p][3]==r[q]^blocks[q][3]])
    grid=[[-1]*n for _ in range(n)]
    def mark(x,y,col):
        assert grid[x][y]==-1
        grid[x][y]=col
    def symbol(x,y):
        u,v=divmod(x,m);s,w=divmod(y,m)
        return ((u+s)%(2*h))*m+G.M[v][act(u,w)]
    for l,(k,a,i,e) in enumerate(blocks):
        o=c[l]^r[l];adj={};bins=defaultdict(list)
        for u,x,B in product(range(2*h),G.D,range(2)):
            shift=(u-i)%h
            fn=k.H if B==1 and shift==h-1 else k.F
            y=act(shift-u,fn[act(-shift,x)])
            row=m*u+x;col=m*((u+2*a+B)%(2*h))+y
            if x==k.X and u==i+(B^o)*h:
                mark(row,col,n+(B^c[l]))
            else:
                adj[row,col]=[]
                for t,z in enumerate((row,col,symbol(row,col))):bins[t,z].append((row,col))
        for L in bins.values():
            assert len(L)<=2
            for p,q in combinations(L,2):adj[p].append(q);adj[q].append(p)
        for (x,y),z in colouring(adj).items():mark(x,y,2*l+z)
    assert sorted(Counter(c for L in grid for c in L).values())==[n//2]*2+[n-1]*n
    proj=set()
    for x,y in product(range(n),repeat=2):
        assert 0<=grid[x][y]<n+2
        for i,v in enumerate((x,y,symbol(x,y))):proj.add((i,v,grid[x][y]))
    assert len(proj)==3*n*n
    if name is not None: print(name,'h',h,'order',n,'colours',n+2,'OK')
    return grid

if __name__=='__main__':
    for h in (2,4,8,16):
        test(h,'cyclic',lambda x:x)
        test(h,'inversion',lambda x:-x%3,digit(3))
        test(h,'odd-factor action',lambda x:2*x%5,digit(5,pow(2,h,5)))
    for h in (2,4):
        test(h,'cyclic 9',lambda x:(-(x//3)%3)*3+((-x-int(x//3>0))%3),digit(3),digit(3,f=lambda i,j:(i+j)//3))
        test(h,'C7:C3',lambda x:x//7*7+(-x%7),digit(3),digit(7,T=lambda i:pow(2,i,7)))
        sign=1 if h==4 else -1
        test(h,'Heisenberg rotation',
            lambda x:9*(-(x//3)%3)+3*(x//9)+(x-(x//9)*(x//3))%3,
            digit(3,sign,r=2),digit(3,f=lambda i,j:((i//3)*(j%3))%3))
    test(2,'5^2:3 mixed',lambda x:25*(x//25)+5*((2*(x//5))%5)+(2*x)%5,
        digit(3),digit(5,-1,r=2,T=lambda i:[1,((0,-1),(1,-1)),((-1,1),(-1,0))][i]))
