"""Independent check, Python standard library. No imported CA or data files.
States are Laurent polynomials in horizontal position, finite tuples (origin, coefficients).
Each nonzero coefficient represents a finite subset of the vertical rows.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import ceil
Z=(0,())
def norm(p,a):
    a=list(a)
    while a and not a[-1]: a.pop()
    if not a:return Z
    i=next(j for j,x in enumerate(a) if x)
    return p+i,tuple(a[i:])
def w(a):return len(a[1])
def end(a):
    assert w(a)
    return -a[0],a[0]+w(a)-1
def add(a,b):
    if not w(a):return b
    if not w(b):return a
    i,j=min(a[0],b[0]),max(end(a)[1],end(b)[1])
    out=[0]*(j-i+1)
    for p,line in (a,b):
        for k,value in enumerate(line,p-i):out[k]^=value
    return norm(i,out)
def rule(name):
    # For R21 use reconstructed edge contributions, not a per-site truth table.
    def site(l,c,r):
        if name=='R21':
            west,east=l^c,r^c
            return west^east^(east&((c<<1)^(c>>1)))
        if name=='wave':return l^r
        if name=='nonlinear':return (l|r)^c^(l&c&(r<<1))
        if name=='collapse':
            # On each outside column retain just the start of each run of ones.
            return (l&~(l<<1))^(r&~(r<<1))^c
        if name=='delta':return (l^r)^((l^r)<<1)
        if name=='one':return l
        if name=='isolated':return l^(r&~((r<<1)|(r>>1)))
        raise ValueError(name)
    @lru_cache(maxsize=4096)
    def F(x):
        p,s=x
        a=(0,0)+s+(0,0)
        return norm(p-1,(site(*t) for t in zip(a,a[1:],a[2:])))
    return F
def trajectory(a,b,F,H):
    X=[a,b]
    for i in range(H):
        X.append(add(X[-2],F(X[-1])))
    return X
def measure(X):
    # Determine the longest unit-displacement suffix separately on each side.
    # No invocation of the one-step proof or S in the T calculation.
    t=len(X)-1
    for sign in [0,1]:
        j=len(X)-1
        while j>1 and w(X[j-1]) and w(X[j]) and end(X[j])[sign]-end(X[j-1])[sign]==1:
            j-=1
        t=min(t,j)
    s=next((i for i in range(1,len(X)) if w(X[i]) and
            (not w(X[i-1]) or any(u>=v for u,v in zip(end(X[i]),end(X[i-1]))))),None)
    return t,s
def predicted_counts(m,h):
    # Count by positions of the older outermost letters. G counts gaps T=S-1.
    q=2**h
    def interval(k):return q-1 if k==1 else (q-1)**2*q**(k-2)
    def core(d):
        if d<=0:return 0,0
        waiting=q**d-1
        gap=0
        for a in range(3,d+1):
            mult=(d-a+1)*q**(a-2)
            waiting+=mult*(q-1)**2*(q**(a-2)-1)
            for u in range(1,a-1):
                for v in range(u,a-1):
                    # older endpoints are free nonzero except that at a contact
                    # a no-gap endpoint must be the unique exact matching word.
                    touch=(u==1)+(v==a-2)
                    gap+=mult*interval(v-u+1)*((q-1)**2-(q-1)**(2-touch))
        def term(t):
            if t==1:return q*q*(q-1)*(q-2)
            return (q-1)**2*(q*q-4)*q**(2*t-2)
        assert gap==sum((d-t-1)*term(t) for t in range(1,d-1))
        return waiting,gap
    C=Counter()
    C[1,1]=q**(2*m)-1-core(m)[0]
    for s in range(2,2+(m+1)//2):
        d=m-2*(s-2)
        count,gap=core(d)
        C[s-1,s]=gap
        C[s,s]=count-core(d-2)[0]-gap
    return +C
def exhaust(m,h,name):
    F=rule(name)
    states=[norm(0,p) for p in product(range(2**h),repeat=m)]
    c=Counter()
    eq=Counter()
    seen=set()
    for a in states:
        for b in states:
            if a==b==Z:continue
            X=trajectory(a,b,F,ceil(m/2)+5)
            t,s=measure(X)
            n=ceil(w(a)/2)
            assert t<=s<=t+1 and s<=n+1
            assert (t==n+1)==(s==n+1)==(X[n]==Z)
            if t==n+1:eq[w(a)]+=1
            if s>=2:
                U,V=X[s-2:s]
                assert w(a)==w(U)+2*(s-2)
                gap=False
                if V!=Z:
                    for j in [0,1]:
                        assert end(U)[j]>end(V)[j]
                        if end(U)[j]==end(V)[j]+1 and U[1][-j]!=F(V)[1][-j]:gap=True
                assert gap==(s==t+1)
            seen.add((w(a),t,s))
            c[t,s]+=1
    if name!='delta':
        assert c==predicted_counts(m,h)
        assert eq[0]==2**(m*h)-1
        for d in range(1,m+1):assert eq[d]==(m-d+1)*(2**h-1)**(2-d%2)
        expected={(d,s,s) for d in range(m+1) for s in range(1,2+(d+1)//2)}
        if h>=2:expected.update((d,t,t+1) for d in range(3,m+1) for t in range(1,(d+1)//2))
        assert seen==expected
    print(name,m,h,'joint',sorted(c.items()),'maxima by W',sorted(eq.items()))
def probe():
    A=norm(0,[1])
    for name,B in [('R21',norm(0,[3])),('delta',norm(0,[3])),('one',A),('isolated',norm(0,[3]))]:
        F=rule(name)
        U=F(B)
        X=trajectory(U,B,F,5)
        assert X[2]==Z
        print(name,'A,F(A),X2',B,U,X[2],'bound',1+ceil(w(U)/2),'T>=3')
    # Actual radius 2: cancel each vote when the next site farther in
    # the same direction is also one.
    def far(X):
        Y={p-1 for p in X if p+1 in X}^{p+1 for p in X if p-1 in X}
        return {p-1 for p in X}^{p+1 for p in X}^Y
    assert far({0})=={-1,1}
    print('radius 2: empty, adjacent pair, result',[],[0,1],sorted(far({0,1})))
    assert far({0,1})=={0,1}
    F=rule('R21')
    for a,b in [(norm(0,[1,0,2]),norm(1,[1])),(norm(0,[1,0,1,0,1]),norm(1,[1,0,1])),
                (norm(0,[1]),norm(1,[1])),(norm(0,[3,0,3]),norm(1,[3]))]:
        X=trajectory(a,b,F,9)
        print('R21',X[:3],'widths',list(map(w,X[:7])),'T,S',measure(X))
    for W in range(1,31):
        for F in map(rule,['R21','delta','nonlinear']):
            n=ceil(W/2)
            for s in range(2,n+2):
                width=W-2*(s-2)
                U=norm(0,[1]*width)
                for gap in [False,True]:
                    if gap and s==n+1:continue
                    V=norm(1,[1]) if gap else Z
                    if gap:
                        z=F(V)[1][0]
                        U=norm(0,[2 if z==1 else 1]+[1]*(width-1))
                    for i in range(s-2):U,V=add(V,F(U)),U
                    assert w(U)==W and measure(trajectory(U,V,F,n+5))==(s-int(gap),s)
    print('all constructed pairs tested, W=1..30, for three rules')
if __name__=='__main__':
    for width in range(1,19):
        for height in range(1,8):
            assert sum(predicted_counts(width,height).values())==2**(2*width*height)-1
    probe()
    for key in ['R21','wave','nonlinear','collapse','delta']:exhaust(4,2,key)
    for m,h in [(3,3),(7,1),(5,2)]:exhaust(m,h,'R21')
