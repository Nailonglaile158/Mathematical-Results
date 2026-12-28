"""A2. Python standard library. Sparse cell evolution and incoming-edge diagnostics.
Nonempty supports have no artificial boundary. No imports from paper or previous reports.
"""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache

R,L,U,D=(1,0),(-1,0),(0,1),(0,-1)
OFF={R:(0,0),L:(1,1),U:(0,1),D:(1,0)}
def cell(u,v,d):
    dx,dy=OFF[d]
    return u+v+dx,u-v+dy
def vertex(x,y,t):
    i,j=(x-t)%2,(y-t)%2
    a,b=x-i,y-j
    return ((a+b)//2,(a-b)//2),(1-i-j,j-i)
def rays(S,t):
    return [vertex(x,y,t) for x,y in S]
def tick(S,t):
    # A point moves across the diagonal when it has no orthogonal partner in its block,
    # except that a head-on pair changes diagonal, not ends.
    Z=set()
    for x,y in S:
        i=1-2*((x-t)%2);j=1-2*((y-t)%2)
        if (x+i,y) in S or (x,y+j) in S:Z.add((x,y))
        elif (x+i,y+j) in S:Z.add((x+i,y))
        else:Z.add((x+i,y+j))
    assert len(Z)==len(S)
    return Z
def free(E):
    # Pairwise exact test for common integer times on linear continuations, including now.
    for (a,d),(b,f) in combinations(E,2):
        delta=None
        for i in range(2):
            k=d[i]-f[i];v=b[i]-a[i]
            if not k:
                if v:break
            elif v%k or v//k<0 or (delta is not None and delta!=v//k):break
            else:delta=v//k
        else:return False
    return True
def trace(S,p):
    orig=S;ev=[]
    for t in range(256):
        if t and t%2==0 and S==orig:return t,ev
        E=rays(S,t+p)
        if free(E):return 0,ev
        for q,n in Counter(a for a,d in E).items():
            if n>1:ev.append((t,q,n))
        S=tick(S,t+p)
    raise AssertionError('unresolved')
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def four(events):
    (t,o,_),(t1,p,_),(t2,q,_),(t3,z,_)=events
    a,b=t1-t,t2-t
    assert 0<a<=b and t3-t==a+b and all(n==2 for _,_,n in events)
    x,y=minus(p,o),minus(q,o)
    if x[0]*y[0]+x[1]*y[1]==0:
        if z==o:
            assert a==b
            return 'perp-return'
        label='perp-far'
    else:
        assert x[0]*y[0]+x[1]*y[1]==-a*b
        label='opposite'
    assert minus(z,o)==(x[0]+y[0],x[1]+y[1])
    return label
def closed():
    for w,h,p in [(6,6,0),(7,6,1),(8,5,0)]:
        n=Counter();types=Counter()
        for m in range(1,5):
            for pts in combinations(product(range(w),range(h)),m):
                S=set(pts);period,ev=trace(S,p)
                xs,ys=map(set,zip(*pts));a=max(xs)-min(xs);b=max(ys)-min(ys)
                rect=m==4 and len(xs)==len(ys)==2 and a%2 and b%2 and (min(xs)+min(ys))%2
                assert period==(a+b if rect else 0)
                if period:
                    assert len(ev)==4 and ev[0][0]==ev[1][0] and ev[2][0]==ev[3][0]==ev[0][0]+period//2
                else:
                    assert len(ev)<=[0,0,1,2,4][m]
                    if len(ev)==4:types[four(ev)]+=1
                n[m,'periodic' if period else 'finite']+=1
        print('T1',w,h,p,'total',sum(n.values()),'periodic',n[4,'periodic'],'4 encounters',dict(types))
    for s in (1,2,3):
        # exactly four events for a=b=s
        S={cell(0,0,U),cell(0,0,D),cell(s,-s,U),cell(-s,-s,U)}
        print('sharp',s,trace(S,0))
@lru_cache(None)
def orb(s,t):
    # At 0 the SW and NE corners receive perpendicular pairs.
    if t==0:return {cell(0,0,L),cell(0,0,D),cell(s,s,R),cell(s,s,U)}
    return tick(orb(s,t-1),t-1)
def probe(s,y,tau):
    S=orb(s,tau)|{cell(0,y,R)}
    last=-1
    for d in range(2*s+1):
        t=tau+d
        E=rays(S,t)
        hits=Counter(a for a,v in E)
        if max(hits.values())>=2:last=d
        if free(E):
            assert last>=0
            return 'scatter',last
        if d==2*s:
            if S==orb(s,tau)|{cell(d,y,R)}:return 'pass',None
            if S==orb(s,tau)|{cell(-d,y,L)}:return 'reflect',None
            raise AssertionError((s,y,tau,S))
        S=tick(S,t)
    raise AssertionError()
def theory(s,y,t):
    if y in (0,s):
        a=((t-y)%(2*s))//2
        return ('scatter',2*s-a) if a else ('reflect',None)
    if t==y:return 'scatter',s-y
    if t==2*s-y:return 'scatter',y
    return 'pass',None
def single():
    C=Counter();data={}
    for s in range(1,33):
        for y in range(s+1):
            for t in range(y%2,2*s,2):
                v=probe(s,y,t)
                assert v==theory(s,y,t),(s,y,t,v,theory(s,y,t))
                C[v[0]]+=1;data[s,y,t]=v[0]
        if s in (1,2,12,24,32):print('T2 cumulative',s,sum(C.values()),dict(C))
    return data
def fixed(data):
    total=0
    for s in range(1,13):
        for m in range(1<<(s-1)):
            J=[0]+[i for i in range(1,s) if (m>>(i-1))&1]
            n=Counter()
            for t in range(2*s):
                Y=list(range(t%2,s+1,2))
                fold=lambda v:min(v,2*s-v)
                bad={fold((t+2*j)%(2*s)) for j in J}
                good={y for y in Y if 0<y<s and y not in bad}
                values=Counter()
                for y in Y:
                    seq={data[s,y,(t+2*j)%(2*s)] for j in J}
                    k='scatter' if 'scatter' in seq else seq.pop()
                    assert (k=='pass')==(y in good)
                    values[k]+=1;total+=1
                assert values['reflect']==(len(J)==1 and t in (0,s))
                n.update(values)
            r=len(J)
            assert n['pass']==(s-r)*(s-r-1) and n['reflect']==2*(r==1)
    print('T3 fixed-phase regrouped and then summed, s<=12',total)
if __name__=='__main__':
    closed();fixed(single())
