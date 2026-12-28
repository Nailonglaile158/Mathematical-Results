"""Exact search from ordinary consecutive windows, no residue classes or formula in search."""
from collections import defaultdict, deque, Counter
from itertools import product
from functools import lru_cache
from math import comb
from time import perf_counter
if not __debug__:raise SystemExit('run without -O')
def maxband(a,w):
    return max(sum(a[j:j+w]) for j in range(len(a)-w+1))

@lru_cache(None)
def flow(d,e):
    """Integer augmentations, one capacity-1 middle edge for every cell."""
    n=len(d); S=2*n; T=S+1
    res=[[0]*(T+1) for _ in range(T+1)]
    for i in range(n):
        res[S][i]=d[i]
        res[n+i][T]=e[i]
        for j in range(n):res[i][n+j]=1
    ans=0
    while True:
        par=[None]*(T+1);par[S]=S
        Q=deque([S])
        while Q and par[T] is None:
            x=Q.popleft()
            for y,v in enumerate(res[x]):
                if v and par[y] is None:par[y]=x;Q.append(y)
        if par[T] is None:
            cut=sum(d[i] for i in range(n) if par[i] is None)
            cut+=sum(e[j] for j in range(n) if par[n+j] is not None)
            cut+=sum(par[i] is not None and par[n+j] is None for i in range(n) for j in range(n))
            assert cut==ans
            return ans
        y=T
        while y!=S:
            x=par[y];res[x][y]-=1;res[y][x]+=1;y=x
        ans+=1

def all_words(b):
    # A sorted signature stores the cheapest ordering for each width independently.
    costs={}
    for a in product(range(b+1),repeat=b):
        D=tuple(sorted(a))
        if D not in costs:costs[D]=[b*b+1]*(b+1)
        F=costs[D]
        for w in range(1,b+1):
            v=maxband(a,w)
            if v<F[w]:F[w]=v
    assert len(costs)==comb(2*b,b)
    return costs

def solve(b,w,costs):
    buckets=defaultdict(list)
    for d,F in costs.items():buckets[sum(d)].append((F[w],d))
    for a in buckets.values():a.sort(key=lambda x:(x[0],sum(t*t for t in x[1])))
    for r in range(b*w+1):
        fails=0
        axis=max(k for k,a in buckets.items() if a[0][0]<=r)
        found=False
        for k in range(axis,-1,-1):
            A=[d for cost,d in buckets[k] if cost<=r]
            for i,d in enumerate(A):
                for j in range(i,len(A)):
                    if flow(d,A[j])==k:
                        found=True;break
                    fails+=1
                if found:break
            if found:break
        assert found
        yield r,axis,k,fails

def direct(b):
    C=[[b*b+1]*(b*b+1) for _ in range(b+1)]
    for mask in range(1<<(b*b)):
        rows=[0]*b;cols=[0]*b
        for p in range(b*b):
            if mask>>p&1:
                i,j=divmod(p,b);rows[i]+=1;cols[j]+=1
        k=sum(rows)
        for w in range(1,b+1):
            C[w][k]=min(C[w][k],max(maxband(rows,w),maxband(cols,w)))
    return C

def main():
    total=Counter()
    for b in range(1,8):
        words=all_words(b)
        table=direct(b) if b<=4 else None
        print('size',b,'words',(b+1)**b,'signatures',len(words),flush=True)
        total['words']+=(b+1)**b
        if table:total['matrices']+=1<<(b*b)
        for w in range(1,b+1):
            for r,axis,k,fails in solve(b,w,words):
                print('capacity',b,w,r,axis,k,fails)
                total['capacity']+=1
                total['rejected_pairs']+=fails
                if k<axis:total['strict']+=1
                if table:
                    assert k==max(i for i,v in enumerate(table[w]) if v<=r)
                    total['direct_match']+=1
    print('total',dict(total),'unique flows',flow.cache_info().currsize)
if __name__=='__main__':main()
