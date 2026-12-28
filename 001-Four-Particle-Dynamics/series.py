"""Retain all previous particles at every launch. No independent-shot reset."""
from collections import Counter
from check import cell,orb,free,tick,rays,R,L

def run(s,b,y,tau,J):
    t=(tau-b)%(2*s)
    S=orb(s,t%(2*s))
    out=[]
    for n,(i,j) in enumerate(zip(J,J[1:]+[0]),1):
        G=2*(b+1+(j-i-b-1)%s)
        assert G>2*b and (t+b-tau)%(2*s)==2*i and (y-b-t)%2==0
        add=cell(-b,y,R)
        assert add not in S
        S=S|{add}
        for k in range(G):
            S=tick(S,t)
            t+=1
        # Compare the entire evolved state with both possible intact outcomes.
        core=orb(s,t%(2*s))|{cell(u+d[0]*(t-start),y,d) for u,d,start in out}
        assert len(core)==4+n-1
        if S==core|{cell(G-b,y,R)}:out.append((-b,R,t-G))
        elif S==core|{cell(b-G,y,L)}:out.append((b,L,t-G))
        else:
            assert free(rays(S,t))
            return 'scatter',n
    assert len(set(d for u,d,start in out))==1
    return ('pass' if out[0][1]==R else 'reflect'),len(J)

def tests():
    for rule in ('paper','short'):
        C=Counter();plans=0;cut=0
        for s in range(1,7):
            b=2*s if rule=='paper' else max(1,2*s-2)
            for m in range(1<<(s-1)):
                A=[i for i in range(1,s) if m>>(i-1)&1]
                for J in ([0]+A,[0,0]+A[::-1]+[0]):
                    r=len(set(J));counts=Counter();plans+=1
                    for y in range(s+1):
                        for tau in range(y%2,2*s,2):
                            key,n=run(s,b,y,tau,J)
                            counts[key]+=1
                            cut+=n<len(J)
                    assert counts['pass']==(s-r)*(s-r-1)
                    assert counts['reflect']==2*(r==1)
                    C.update(counts)
        print(rule,'s<=6 plans',plans,'runs',sum(C.values()),dict(C),'early stops',cut)
    C=Counter()
    for s in range(1,9):
        for m in range(1<<(s-1)):
            A=[i for i in range(1,s) if m>>(i-1)&1]
            for b,J in [(2*s,[0]+A+[0]),(2*s+1,[0]+A[::-1]+[0])]:
                r=len(set(J));counts=Counter()
                for y in range(s+1):
                    for tau in range(y%2,2*s,2):
                        key,n=run(s,b,y,tau,J)
                        counts[key]+=1
                assert counts['pass']==(s-r)*(s-r-1)
                assert counts['reflect']==2*(r==1)
                C.update(counts)
    print('P77 offset orders and distances s<=8 runs',sum(C.values()),dict(C))
    print('stopping example',run(2,4,1,1,[0,1]))
    S=orb(1,0)|{cell(-2,0,R)}
    for t in range(4):S=tick(S,t)
    S=S|{cell(-2,0,R)}
    src=[d for p,d in rays(S,4) if p==(-2,0)]
    assert set(src)=={R,L}
    print('gap=2L at s=1 L=2 t=4 source directions',sorted(src))
if __name__=='__main__': tests()
