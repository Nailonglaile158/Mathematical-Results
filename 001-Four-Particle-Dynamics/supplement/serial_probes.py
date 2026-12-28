"""Direct infinite-plane check of Theorem 3, using Python 3.9+.
No table or code from the other checks is imported. Run without -O.
For each offset set, append the first offset to exercise a repeat.
Keep all old particles. Stop issuing inputs after the first disruption.
"""
from itertools import combinations
from collections import Counter
from pathlib import Path
import csv, io, sys

# Cells are (x,y). Use disjoint local masks, row-major from lower left.
RULE = (0,8,4,3,2,5,9,7,1,6,10,11,12,13,14,15)
CELLS = tuple(tuple((i%2,i//2) for i in range(4) if out>>i&1) for out in RULE)

def step(state,t):
    blocks={}
    for x,y in state:
        dx,dy=(x-t)%2,(y-t)%2
        k=(x-dx,y-dy)
        blocks[k]=blocks.get(k,0) | (1<<(dx+2*dy))
    return {(x+i,y+j) for (x,y),m in blocks.items() for i,j in CELLS[m]}

def flight(state,t):
    # At or after t a first encounter would be a simultaneous meeting
    # of two unturned, freely propagated block centers, at integer time.
    rays=[]
    for x,y in state:
        i,j=(x-t)%2,(y-t)%2
        rays.append((x-i,y-j,1-2*i,1-2*j))
    for (x,y,a,b),(u,v,c,d) in combinations(rays,2):
        if x==u and y==v:return False
        if a==c and b==d:continue
        n=(u-x)//(a-c) if a!=c else (v-y)//(b-d)
        if n>=0 and x+n*a==u+n*c and y+n*b==v+n*d:return False
    return True

def classify(s,L,row,tau,offsets,orbit):
    t0=(tau-L)%(2*s)
    t=t0
    state=orbit[t]
    old=[]
    outcome=None
    previous=0
    for i,j in enumerate(offsets):
        if i:
            gap=2*L+2*(1+(j-previous-L-1)%s)
            assert gap>2*L and gap%2==0
            for _ in range(gap-2*L-1):
                state=step(state,t)
                t+=1
        assert (t-t0)%(2*s)==2*j and (t+L-row)%2==0
        previous=j
        # Cell for a rightward input at block coordinates (-L,row).
        start=(-L+row,-L-row)
        assert start not in state
        state=state|{start}
        launch=t
        for _ in range(2*L+1):
            state=step(state,t)
            t+=1
        assert len(state)==5+i
        # An intact orbit must coexist with all previously scattered
        # probes and the new one, each at an exact free-flight location.
        def emitted(time,direction):
            u=-L+(t-time)
            if direction=='P':return (u+row,u-row)
            return (-u+row+1,-u-row+1)
        core=orbit[t%(2*s)]|{emitted(a,b) for a,b in old}
        assert len(core)==4+i
        if state==core|{emitted(launch,'R')}:kind='R'
        elif state==core|{emitted(launch,'P')}:kind='P'
        else:
            assert flight(state,t), (s,L,row,tau,offsets,i,t,state)
            return 'D'
        assert outcome in (None,kind)
        outcome=kind
        old.append((launch,kind))
    return outcome

def generate():
    buf=io.StringIO(newline='')
    add=csv.writer(buf,lineterminator='\n').writerow
    add('side launch_distance order offset_sets incidences reflected transmitted disrupted'.split())
    total=Counter()
    for s in range(1,9):
        # Incoming edges at the lower left and upper right of the square.
        initial={(1,1),(1,0),(2*s,0),(2*s,1)}
        orbit=[initial]
        for t in range(2*s):orbit.append(step(orbit[-1],t))
        assert orbit[-1]==initial
        for L,reverse in [(2*s,False),(2*s+1,True)]:
            counts=Counter()
            for mask in range(1<<(s-1)):
                chosen=sorted([i for i in range(1,s) if mask>>(i-1)&1],reverse=reverse)
                offsets=[0]+chosen+[0]
                r=1+len(chosen)
                got=Counter(classify(s,L,y,tau,offsets,orbit)
                            for y in range(s+1) for tau in range(y%2,2*s,2))
                passes=(s-r)*(s-r-1)
                reflects=2 if r==1 else 0
                assert got['P']==passes and got['R']==reflects
                assert got['D']==s*(s+1)-passes-reflects
                counts.update(got)
            total.update(counts)
            add([s,L,'descending' if reverse else 'ascending',1<<(s-1),
                 sum(counts.values()),counts['R'],counts['P'],counts['D']])
    print('Direct serial probes',sum(total.values()),dict(total))
    return buf.getvalue().encode()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    data=generate()
    assert data==(Path(__file__).resolve().parent/'tables/serial_probes.csv').read_bytes()
    print('MATCH serial_probes.csv')
