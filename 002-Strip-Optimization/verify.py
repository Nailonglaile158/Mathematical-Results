"""Independent capacity calculation, explicit constructor, and comparison against raw_search.log."""
from pathlib import Path
from collections import Counter
from random import Random
from itertools import product
if not __debug__:raise SystemExit('run without -O')
def ceildiv(x,y):return -((-x)//y)
def inverse(b,w,k):
    q,s=divmod(b,w);h=(q+1)*s
    return max(ceildiv(k,q+1),ceildiv(k-s*b,q),ceildiv((2*q+1)*k-h*h,2*q*(q+1)))
def proof(b,w,r):
    q,s=divmod(b,w);h=(q+1)*s;l=b-h;D=2*q+1
    a=(q+1)*s*s;c=b*w-q*(w-s)**2
    assert c-a==D*s*(w-s) and 0<=a<=c<=b*w
    if r<=a:
        X,Z,Y=(q+1)*r,0,0
    elif r<c:
        j,delta=divmod(q*(r-a),D)
        X,Z,Y=h*h-delta,q*(r-a-j),0
    else:
        X,Z,Y=h*h,h*l,q*(r-c)
    k=X+2*Z+Y
    t=k-q*r
    assert k==min((q+1)*r,q*r+b*s,(2*q*(q+1)*r+h*h)//D)
    assert 0<=X<=h*h and 0<=Z<=h*l and 0<=Y<=l*l
    assert X+Z==(q+1)*t and Y+Z==q*(r-t)
    assert D*k+Y-X==2*q*(q+1)*r
    # Verify all 16 cuts of the aggregated transportation network.
    for I,J in product(range(4),repeat=2):
        cap=(0,X+Z,Y+Z,k)
        n=(0,h,l,b)
        assert k<=k-cap[I]+n[I]*(b-n[J])+cap[J]
    return k,((X,Z),(Z,Y))
def place(b,w,r):
    k,M=proof(b,w,r)
    q,s=divmod(b,w)
    # Group equal offsets consecutively so that the balanced extras repeat identically.
    groups=[[x+j*w for x in range(s) for j in range(q+1)],
            [x+j*w for x in range(s,w) for j in range(q)]]
    assert sorted(groups[0]+groups[1])==list(range(b))
    rp=[0,0];cp=[0,0];E=set()
    for i,j in product(range(2),repeat=2):
        R,C=groups[i],groups[j]
        rp[i]+=M[i][j]
        if M[i][j]:
            start=rp[i]-M[i][j]
            for pos,row in enumerate(R):
                n=(rp[i]+len(R)-1-pos)//len(R)-(start+len(R)-1-pos)//len(R)
                for _ in range(n):
                    x=(row,C[cp[j]%len(C)])
                    assert x not in E
                    E.add(x);cp[j]+=1
    assert len(E)==k
    for axis in range(2):
        a=Counter(p[axis] for p in E)
        assert all(sum(a[z] for z in range(j,j+w))==r for j in range(b-w+1))
    return E
def test_original(b,w,k):
    q,s=divmod(b,w);h=(q+1)*s;l=b-h;r=inverse(b,w,k)
    if b*r>=k*w:return False
    t=k-q*r;T=(q+1)*t;U=k-T
    z=max(0,T-h*h,U-l*l)
    assert 0<s<w and 0<t<=r and T*l>U*h and U<l*b and T<=h*b
    assert U-T<=l*l and T-U<=h*h and z<=min(T,U,h*l)
    assert U==q*(r-t)
    return True
def main():
    rows=0
    for line in Path(__file__).with_name('raw_search.log').read_text().splitlines():
        if line.startswith('capacity '):
            b,w,r,axis,k,failed=map(int,line.split()[1:])
            assert proof(b,w,r)[0]==k and axis==min((b//w+1)*r,b//w*r+b*(b%w))
            rows+=1
    assert rows==490
    print('raw search match',rows)
    tests=Counter()
    for b in range(1,46):
        for w in range(1,b+1):
            prev=-1
            for r in range(b*w+1):
                k,_=proof(b,w,r)
                tests['r']+=1
                if b<=18:
                    place(b,w,r);tests['made']+=1
                assert k>prev
                for n in range(prev+1,k+1):
                    assert inverse(b,w,n)==r
                    tests['k']+=1
                    if test_original(b,w,n):tests['old branch']+=1
                prev=k
            assert prev==b*b
    print('b<=45 incl. zero, matrices b<=18',dict(tests))
    rng=Random(31989)
    for _ in range(10000):
        b=rng.randrange(1,10**30)
        w=rng.choice([1,b,max(1,b-1),rng.randint(1,b)])
        q,s=divmod(b,w);a=(q+1)*s*s;c=b*w-q*(w-s)**2
        for r in {0,1,b*w,b*w-1,a-1,a,a+1,c-1,c,c+1,rng.randint(0,b*w)}:
            if 0<=r<=b*w:
                k=proof(b,w,r)[0]
                assert inverse(b,w,k)==r
                if k<b*b:assert inverse(b,w,k+1)==r+1
                tests['large']+=1
    print('large arithmetic checks',tests['large'])
    for b,w,r in [(1,1,0),(3,2,2),(3,2,3),(3,2,4),(3,2,5),(4,3,4),(5,2,5),(5,4,2),(7,3,6),(8,3,13),(6,3,11)]:
        E=place(b,w,r)
        print('b w r',b,w,r,'K blocks',proof(b,w,r),'matrix','/'.join(''.join(str(int((i,j) in E)) for j in range(b)) for i in range(b)))
if __name__=='__main__':main()
