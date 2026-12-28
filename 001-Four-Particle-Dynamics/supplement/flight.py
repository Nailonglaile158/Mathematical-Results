"""Test §3 on the plane, separately using the archived cell map and direct flight.
No observations are added to the H1 experiment. No output is a population estimate.
"""
import csv,io,math,sys,subprocess,tempfile,os
from pathlib import Path
from itertools import combinations
from collections import Counter
from square import vertex,cell,edge,free,root
from source.run import update,RULES

def original(c):
    # Use the archived cell update. The wrap check is stronger than required.
    old={};events=[];t=0
    while True:
        assert t<120 and all(max(abs(i),abs(j))<125 for i,j in c)
        current=(t%2,tuple(sorted(c)))
        if current in old:
            assert old[current]==0
            return t,events
        old[current]=t
        blocks=Counter(vertex(x,y,t) for x,y in c)
        obs=[(t,u,v,k) for (u,v),k in sorted(blocks.items()) if k>1]
        if not obs and free(tuple(edge(x,y,t)for x,y in c)):return 0,events
        events+=obs
        c,q=update(c,t%2,RULES['main']);t+=1
        assert q==t%2

def sharp():
    # Opposite departures at the origin. The two later partners arrive from below.
    # The two different distances permit a simultaneous pair or two distinct times.
    for a in range(1,13):
        for b in range(1,13):
            points=[(0,0,0,1),(0,0,0,-1),(a,-a,0,1),(-b,-b,0,1)]
            c={cell(*x)for x in points}
            assert set(points)=={edge(*p,0) for p in c}
            p,v=original(c)
            assert p==0 and v==sorted([(0,0,0,2),(a,a,0,2),(b,-b,0,2),(a+b,a-b,0,2)]),(a,b,v)
    print('Sharp family, archived cell map: 144 examples.')
def compare(prog,w=6):
    total=0
    with subprocess.Popen([prog,str(w),'dump'],stdout=subprocess.PIPE,text=True)as job:
        for n in range(1,5):
            for tup in combinations(range(w*w),n):
                items=list(map(int,job.stdout.readline().split()))
                assert tuple(items[:n])==tup
                p,v=original({(i%w,i//w) for i in tup})
                assert items[n:]==[p]+[q for x in v for q in x],(n,tup,p,v,items)
                total+=1
        assert not job.stdout.read() and job.wait()==0
    assert total==sum(math.comb(w*w,i)for i in range(1,5))==66711
    print('Event times, positions, multiplicities, periods agree on all',total,'supports.')
def counts(prog,dest):
    txt='width,particles,total,finite_0,finite_1,finite_2,finite_3,finite_4,periodic,period_count\n'
    for w in (6,8,10,12):txt+=subprocess.check_output([prog,str(w)],text=True)
    rows=list(csv.DictReader(io.StringIO(txt)));assert len(rows)==16
    for x in rows:
        w,k=int(x['width']),int(x['particles'])
        vals=[int(x['finite_'+str(v)])for v in range(5)]
        assert sum(vals)+int(x['periodic'])==int(x['total'])==math.comb(w*w,k)
        n=w//2
        assert int(x['periodic'])==(math.comb(n*n,2)if k==4 else 0)
        assert not any(vals[[0,1,2,3,5][k]:])
        if k==4:
            by=Counter()
            for i in range(n):
                for j in range(n):
                    m=(n-i)*(n-j-1)+(n-j)*(n-i-1)
                    if m:by[2*(i+j+1)]+=m
            assert dict(tuple(map(int,v.split('/'))) for v in x['period_count'].split())==by
        if w==12 and k==4:assert vals==[11370523,4785779,940456,70476,11012]
    dest.mkdir(parents=True,exist_ok=True)
    p=dest/'flight.csv'
    ref=root/'tables'/'flight.csv'
    if ref.is_file():assert ref.read_bytes()==txt.encode()
    p.write_bytes(txt.encode())
    print('All closed-form counts and predicted periods agree with the flight code.')
def run():
    sharp()
    with tempfile.TemporaryDirectory()as d:
        exe=str(Path(d)/'flight')
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(root/'flight.cpp'),'-o',exe],check=True)
        counts(exe,Path(sys.argv[1])if len(sys.argv)>1 else Path('computed'))
        compare(exe)
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    run()
