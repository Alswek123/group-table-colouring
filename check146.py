"""Finite tests of paper.md, including non-split digits, both signs, and vector actions.
No third-party libraries. Prefix and digit values are indexed from zero.
A line: F/H on one prefix label and a mark. Return cycles are calculated from scratch.
"""
from itertools import product,combinations
from functools import lru_cache
from collections import defaultdict,Counter
from math import prod

def perm(seq,n):
    return sorted(seq)==list(range(n))

def cyc(P):
    assert perm(P,len(P))
    unseen=set(range(len(P)))
    odd=[]
    while unseen:
        x=next(iter(unseen));c=[]
        while x in unseen:
            unseen.remove(x);c.append(x);x=P[x]
        assert x==c[0]
        if len(c)%2:odd.append(c)
    return odd

class Space:
    def __init__(self,p,r):
        self.p=p;self.r=r;self.q=p**r;self.I=tuple(range(self.q))
        self.zero=(0,)*self.q
        self.v=list(product(range(p),repeat=r))
        self.add=[[self.enc([(a+b)%p for a,b in zip(x,y)]) for y in self.v] for x in self.v]
        self.neg=[self.enc([(-a)%p for a in x]) for x in self.v]
    def enc(self,t):
        z=0
        for y in t:z=self.p*z+y
        return z
    def a(self,*U):
        z=0
        for u in U:z=self.add[z][u]
        return z
    def sub(self,x,y):return self.add[x][self.neg[y]]
    def linear(self,mat):
        if isinstance(mat,int):
            return tuple(self.enc([(a*mat)%self.p for a in x]) for x in self.v)
        return tuple(self.enc([sum(a*b for a,b in zip(row,x))%self.p for row in mat]) for x in self.v)
    def power(self,M,k):
        a=self.I
        for _ in range(k):a=tuple(M[x] for x in a)
        return a
    def gl(self):
        for entries in product(range(self.p),repeat=self.r**2):
            m=self.linear([entries[i:i+self.r] for i in range(0,len(entries),self.r)])
            if len(set(m))==self.q:yield m
    @lru_cache(None)
    def choice(self,T,A):
        for c in self.gl():
            if len({self.a(x,T[A[c[x]]]) for x in self.I})<self.q:continue
            for b in (self.I if self.p==3 else (0,)):
                odd=cyc([self.a(c[x],b) for x in self.I])
                if len(odd)==1 and 0 in odd[0]:return c,b
        raise AssertionError('C')
    @lru_cache(None)
    def slopes(self,T,C):
        if self.q==3:return self.zero
        for M in self.gl():
            if all(self.sub(M[x],x) and self.a(x,T[M[x]]) and self.sub(M[x],C[x]) for x in self.I[1:]):return M
        raise AssertionError('M')

class Group:
    def __init__(self,M,alpha):
        self.M=M;self.A=alpha;self.n=len(M);self.D=range(self.n)
        assert all(M[0][x]==M[x][0]==x and alpha[alpha[x]]==x and perm(M[x],self.n) for x in self.D)
        assert all(alpha[M[x][y]]==M[alpha[x]][alpha[y]] for x in self.D for y in self.D)
        if self.n<=130:
            assert all(M[M[x][y]][z]==M[x][M[y][z]] for x in self.D for y in self.D for z in self.D)
class Step:
    def __init__(self,G,p,A=1,r=1,T=None,f=None,g=None):
        self.old=G
        self.V=V=Space(p,r);self.q=q=V.q
        self.A=A=V.linear(A)
        self.T=B=[V.linear(T(x)) if T else V.I for x in G.D]
        self.f=f or (lambda x,y:0);self.g=g or (lambda x:0)
        self.next=Group([[q*G.M[x][y]+V.a(w,B[x][u],self.f(x,y)) for y in G.D for u in V.I]
                         for x in G.D for w in V.I],
                        [q*G.A[x]+V.a(A[w],self.g(x)) for x in G.D for w in V.I])
    def both(self,k,x,w,u,C,b=0):
        V=self.V
        return (V.I,V.sub(u[x],w[x])), (tuple(self.A[C[z]] for z in V.I),
            self.A[V.a(V.neg[C[w[x]]],b,u[k.P[x]],V.neg[self.g(k.H[x])])])

class Line:
    def __init__(self,G,F,H,X):
        self.F=F;self.H=H;self.X=X;self.Y=F[X];self.Z=G.M[X][self.Y]
        for U in (F,H):
            assert perm(U,G.n) and perm([G.M[x][U[x]] for x in G.D],G.n)
        inv=[0]*G.n
        for i,j in enumerate(F):inv[j]=i
        self.P=[inv[G.A[H[x]]] for x in G.D]
        odd=cyc(self.P)
        assert len(odd)==1 and X in odd[0]
        self.c=odd[0]
def check(D,lines,mode='strict'):
    assert len(lines)==D.n and perm([k.Z for k in lines],D.n)
    for x in D.D:
        assert perm([k.F[x] for k in lines],D.n)
        assert perm([k.H[x] for k in lines],D.n)
    if mode=='strict':
        assert max(Counter(k.X for k in lines).values())<=2
        assert max(Counter(k.Y for k in lines).values())<=2
    else:assert [k.X for k in lines]==list(D.D)
    return lines

def complete(S,instructions,mode='strict'):
    """instructions carry old Line, mark digit, prescribed pairs of affine maps by old row."""
    q=S.q;V=S.V;D=S.old
    for x in D.D:
        for j in range(2):
            bins=defaultdict(list)
            for k,W,table in instructions:
                bins[(k.F,k.H)[j][x]].append(table.setdefault(x,[None,None]))
            for group in bins.values():
                assert len(group)==q
                used=[pair[j][1] for pair in group if pair[j]!=None]
                assert len(set(used))==len(used)
                left=iter(sorted(set(V.I)-set(used)))
                for pair in group:
                    if pair[j]==None:
                        slope=next((given[j][0] for given in group if given[j]!=None),V.I)
                        pair[j]=(slope,next(left))
    out=[]
    for k,W,table in instructions:
        vals=[[],[]]
        for x in D.D:
            for j in range(2):
                linear,b=table[x][j]
                vals[j].extend(q*(k.F,k.H)[j][x]+V.a(linear[w],b) for w in V.I)
        out.append(Line(S.next,*vals,k.X*q+W))
    return check(S.next,out,mode)

def ordinary(S,lines,a=None,first=False,lastCarry=1):
    V=S.V;G=S.old;items=[]
    for k in lines:
        v=0 if first else k.P.index(k.X)
        C,b=V.choice(S.T[v],S.A)
        if first:assert b==0 and (V.q>3 or C==S.A)
        coeff=[C if x==v else S.A for x in G.D]
        for t in V.I:
            w=[t]*G.n;u=[0]*G.n
            for x in (G.D if first else [k.X]):
                if S.q==3:u[x]=(a(k) if callable(a) else a) if lastCarry==1 else (k.X//(lastCarry//3))%3
                else:
                    M=V.slopes(S.T[x],coeff[k.P.index(x)])
                    u[x]=V.a(M[t],a if first else 0)
            table={x:S.both(k,x,w,u,coeff[x],b if x==v else 0) for x in G.D}
            items.append((k,t,table))
    return complete(S,items,'prefix' if a!=None else 'strict')

def base3(G,a):
    n=G.n;out=[]
    def add(x,d):
        b=1;t=0
        while b<n:t+=b*((x//b+d//b)%3);b*=3
        return t
    for j in G.D:
        d=0;b=n//3;carry=a
        while b:
            y=(j//b)%3
            d+=(carry-y)%3*b
            carry=y;b//=3
        def nxt(x):
            b=n//3
            while b:
                if x//b%3<2:return x+b
                x-=2*b;b//=3
            return 0
        out.append(Line(G,[add(x,d) for x in G.D],[add(nxt(x),d) for x in G.D],j))
    return check(G,out,'prefix')

def last(S,tri,common):
    D=S.old;V=S.V;assert V.q==3
    labels=[(a,k) for a,L in enumerate(tri) for k in L]
    old=defaultdict(list);w={};u={};items=[]
    for a,k in labels:
        old[k.F[0]].append(k)
        assert k.X==labels[a*D.n+k.X][1].X
    for a,k in labels:
        xs=[w[l] for l in w if l.X==k.X];ys=[u[l] for l in u if l.Y==k.Y]
        assert len(xs)<3 and len(ys)<3
        for z in V.I:
            y=(a-S.f(k.X,k.Y)-z)%3
            if (xs and z==xs[0]) or (ys and y==ys[0]):continue
            w[k]=z;u[k]=y;break
        assert k in w
    if common:
        ws={k:[0]*D.n for a,k in labels};us={k:[0]*D.n for a,k in labels}
        for L in old.values():
            assert len({k.X for k in L})==3
            for x in D.D:
                p=next((k for k in L if k.X==x),None)
                if p:ws[p][x]=w[p]
                R=iter(sorted(set(V.I)-({w[p]} if p else set())))
                for k in L:
                    if k!=p:ws[k][x]=next(R)
                    us[k][x]=u[p] if p else 0
    else:
        for x in D.D:
            active=[k for a,k in labels if x in k.c]
            assert len({k.F[x] for k in active})==len({k.H[x] for k in active})==len(active)
    for a,k in labels:
        if common:W=ws[k];U=us[k];exc=0
        else:
            W=[0]*D.n;U=[0]*D.n;W[k.X]=w[k];U[k.X]=u[k];exc=k.X
        tab={x:S.both(k,x,W,U,S.A,int(S.A==V.I and x==exc)) for x in k.c}
        items.append((k,w[k],tab))
    return complete(S,items)

def sole(S):
    D=S.old;V=S.V;items=[];q=V.q
    if D.A[1]==1:
        for d in range(3):
            k=Line(D,[(x+d)%3 for x in D.D],[(x+d+1)%3 for x in D.D],0)
            x2=(2-d)%3
            C,b=V.choice(S.T[x2],S.A);assert not b
            for t in V.I:
                r=(t%V.p)%2
                l=Line(D,k.F,k.H,(r-d)%3)
                w=[0]*3;u=[0]*3
                for x in D.D:
                    if x==x2:w[x]=C.index(t);continue
                    u[x]=V.sub(x,t)
                    w[x]=V.sub(t,V.a(S.T[x][u[x]],S.f(x,l.F[x])))
                table={x:S.both(l,x,w,u,C if x==x2 else S.A) for x in D.D}
                items.append((l,w[l.X],table))
    else:
        h=(q-1)//2;I=set(V.I)
        C=[V.choice(S.T[i],S.A)[0] for i in D.D]
        M=[V.slopes(S.T[i],C[i]) for i in D.D]
        L=[[M[i][next(w for w in V.I if V.a(w,S.T[i][M[i][w]])==t)] for t in V.I] for i in D.D]
        S0={L[0].index(j) for j in range(h)}
        S1={L[1].index(j) for j in range(h,2*h)}
        P={L[2][j] for j in S0}
        for b in V.I:
            Q={V.a(L[0][j],b) for j in S1}
            if Q!=P:break
        S2={L[1].index(j) for j in I-(P|Q)}
        S2.update(sorted(I-S2)[:h-len(S2)])
        assert len(S2)==h
        choices=[S0,S1,S2]
        for i,r in product(range(3),range(2)):
            k=Line(D,[(x+r-i)%3 for x in D.D],[(x-i-r)%3 for x in D.D],i)
            for t in (I-choices[(i+r)%3] if r else choices[i]):
                u=V.a(L[i][t],b if r and i==0 else 0)
                w=V.sub(t,V.a(S.T[i][u],S.f(i,r)))
                items.append((k,w,{i:S.both(k,i,{i:w},{i:u},C[i])}))
    return complete(S,items)

def colouring(adjacency):
    phase={}
    for v in adjacency:
        if v in phase:continue
        phase[v]=0;todo=[v]
        while todo:
            k=todo.pop()
            for j in adjacency[k]:
                if j not in phase:phase[j]=1-phase[k];todo.append(j)
                assert phase[j]!=phase[k]
    return phase

def paint(G,lines):
    m=G.n;n=m*2
    def value(row,col):
        s,x=divmod(row,m);r,y=divmod(col,m)
        return m*(s^r)+G.M[x][G.A[y] if s else y]
    grid=[[-1]*n for _ in range(n)]
    def mark(cell,c):
        i,j=cell;assert grid[i][j]==-1;grid[i][j]=c
    def graph(cells):
        bins=defaultdict(list);adj={v:[] for v in cells}
        for i,j in adj:
            for r,z in enumerate((i,j,value(i,j))):bins[r,z].append((i,j))
        for group in bins.values():
            assert len(group)<=2
            for u,v in combinations(group,2):adj[u].append(v);adj[v].append(u)
        return colouring(adj)
    if lines==None:
        assert m==3
        grid=[list(map(int,r)) for r in ('012345 235014 143207 624150 507463 351726' if G.A[1]==1 else
                                       '012345 235014 746201 507163 624530 351472').split()]
    else:
        extra=[]
        for b,k in enumerate(lines):
            cells=[]
            for s,x,i in product(range(2),G.D,range(2)):
                y=(k.F,k.H)[i][x]
                v=(s*m+x,(s^i)*m+(G.A[y] if s else y))
                if i==0 and x==k.X:
                    if s==0:extra.append(v)
                else:cells.append(v)
            for v,c in graph(cells).items():mark(v,2*b+c)
        for (i,j),c in graph(extra).items():mark((i,j),n+c);mark((i+m,G.A[j]+m),n+1-c)
    assert sorted(Counter(c for r in grid for c in r).values())==[m,m]+[n-1]*n
    seen=set()
    for i,j in product(range(n),repeat=2):
        c=grid[i][j];assert 0<=c<n+2
        for r,k in enumerate((i,j,value(i,j))):
            assert (r,k,c) not in seen
            seen.add((r,k,c))
    assert len(seen)==3*n*n
    return grid

def run(name,*digits):
    D=Group([[0]],[0]);steps=[]
    for p,kw in digits:
        step=Step(D,p,**kw);steps.append(step);D=step.next
    lines=[Line(Group([[0]],[0]),[0],[0],0)]
    last3=max([i for i,S in enumerate(steps) if S.q==3],default=-1)
    begin=0;how='ordinary'
    if last3==0:
        if len(steps)==1:lines=None;how='six';begin=1
        else:lines=sole(steps[1]);how='sole+' if steps[1].old.A[1]==1 else 'sole-';begin=2
    if last3>=1:
        s=0
        while s<last3 and steps[s].q==3 and steps[s].V.I==steps[s].A:s+=1
        how='common' if s==last3 else 'separate @'+str(s+1)
        tri=[]
        for a in range(3):
            B=base3(steps[s].old,a)
            carry=3 if s else 1
            for j in range(s,last3):
                S=steps[j]
                B=ordinary(S,B,a,first=(j==s),lastCarry=carry)
                if S.q==3:carry=3
                elif carry>1:carry*=S.q
            tri.append(B)
        lines=last(steps[last3],tri,s==last3);begin=last3+1
    for S in steps[begin:]:lines=ordinary(S,lines)
    grid=paint(D,lines)
    if name is not None: print('%-28s %12s order %4d, %4d colours, OK'%(name,how,2*D.n,2*D.n+2))
    return grid

def digit(p,a=1,**kwargs):return p,dict(A=a,**kwargs)
if __name__=='__main__':
    run('C2')
    for sign in [1,-1]:
        a=digit(3,sign);s='+' if sign>0 else '-'
        run('six '+s,a)
        run('C9 '+s,a,digit(3,sign,f=lambda i,j:(i+j)//3,g=lambda i:int(sign<0 and i!=0)*2))
        run('C3 x C5 '+s,a,digit(5,-1))
        run('C5 x C3 '+s,digit(5,1),a)
        run('3 then 5 then 3 '+s,a,digit(5,-1),a)
        run('C3^3 '+s,digit(3),a,digit(3,-1))
        run('3,3,7 '+s,a,digit(3),digit(7,-1))
        run('3,3,vector 3 '+s,a,digit(3),digit(3,((1,1),(0,2)),r=2))
        if sign==1:
            run('C7:C3',a,digit(7,-1,T=lambda i:pow(2,i,7)))
            run('C7:C3 x C3',a,digit(7,-1,T=lambda i:pow(2,i,7)),a)
            run('cyclic 27',a,digit(3,f=lambda i,j:(i+j)//3),
                digit(3,f=lambda i,j:((i//3+3*(i%3))+(j//3+3*(j%3)))//9))
        # order-three linear action on F5^2, conjugate to its inverse under the coordinate swap
        Tm=[1,((0,-1),(1,-1)),((-1,1),(-1,0))]
        A=1 if sign==1 else ((0,1),(1,0))
        run('5^2:3 vector '+s,a,digit(5,A,r=2,T=lambda i:Tm[i]))
        run('Heisenberg 27 '+s,a,digit(3,1),digit(3,sign,f=lambda i,j:(i//3)*(j%3)%3))
    run('F3^2 plus',digit(3,1,r=2))
    run('F3^2 mixed',digit(3,((1,1),(0,2)),r=2))
    run('F3^2 shear split',digit(3),digit(3,1,r=2,T=lambda i:((1,i),(0,1))),digit(3))
    run('F3^2 shear tail',digit(3),digit(3,-1),digit(3,1,r=2,T=lambda i:((1,i//3),(0,1))))
    run('5,3,3,3',digit(5,-1),digit(3),digit(3,-1),digit(3))
