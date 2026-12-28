"""Check each even spacing residue against the single-incidence table in Section 3.
This is an exhaustive arithmetic check using the outcomes of square.py, not
independent evidence for the single-probe analysis or for any long run.
"""
from pathlib import Path
from collections import Counter
from math import gcd
import csv,sys,io
ROOT=Path(__file__).resolve().parent
def sets(source,output):
    # A finite schedule includes the first offset zero. It is enough to
    # enumerate the other offsets as a set for this survival question.
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow('side distinct_offsets offset_sets_checked incident_choices pass_all reflect_all broken_by_end'.split())
    total=n=0
    for s in range(1,13):
        f=Counter();results={}
        for mask in range(1,1<<s,2):
            shifts=[2*j for j in range(s) if mask>>j&1]
            r=len(shifts)
            alive=Counter()
            for y in range(s+1):
                for tau in range(y%2,2*s,2):
                    observations={source[s,y,(tau+j)%(2*s)] for j in shifts}
                    if 'break' not in observations:
                        outcome,=observations
                        alive[outcome]+=1
                    n+=1
            f[r]+=1;total+=1
            a,b=alive['pass'],alive['reflect']
            c=s*(s+1)-a-b
            assert (a,b)==((s-r)*(s-r-1),2*int(r==1))
            if r in results:assert results[r]==(a,b,c)
            results[r]=(a,b,c)
        assert sum(f.values())==2**(s-1)
        for r in sorted(results):
            w.writerow([s,r,f[r],s*(s+1),*results[r]])
    assert total==4095
    print('All',total,'sets containing offset zero,',n,'incidence and set combinations.')
    ref=ROOT/'tables/offsets.csv'
    if ref.exists():assert ref.read_bytes()==buf.getvalue().encode()
    (output/'offsets.csv').write_bytes(buf.getvalue().encode())
def test(output):
    with (ROOT/'tables/scattering.csv').open()as f:
        source={(int(x['side']),int(x['y']),int(x['tau'])):x['result']for x in csv.DictReader(f)}
    assert len(source)==728
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow('side spacing_mod_2s cycle incident_choices pass_forever reflect_forever break_eventually max_probes_to_break'.split())
    n=rows=0;total=Counter()
    for s in range(1,13):
        for residue in range(0,2*s,2):
            step=6*s+residue
            # Any even T in this residue class works if the probes are well separated.
            g=gcd(s,step//2);d=s//g
            cnt=Counter();last=[]
            for y in range(s+1):
                for tau in range(y%2,2*s,2):
                    seq=[]
                    x=tau
                    while x not in seq:
                        seq.append(x)
                        x=(x+step)%(2*s)
                    assert x==tau and len(seq)==d
                    v=[source[s,y,a] for a in seq]
                    if 'break' in v:
                        outcome='break';last.append(v.index('break')+1)
                    else:
                        assert len(set(v))==1
                        outcome=v[0]
                    if y in (0,s):expect='reflect' if d==1 and y==tau else 'break'
                    else:expect='break' if 0 in ((tau-y)%(2*g),(tau+y)%(2*g)) else 'pass'
                    assert outcome==expect
                    cnt[outcome]+=1;n+=1
            assert cnt['pass']==(s-d)*(s-d-1)
            assert cnt['reflect']==2*int(d==1)
            assert max(last,default=0)<=d
            assert cnt['break']+cnt['pass']+cnt['reflect']==s*(s+1)
            total.update(cnt);rows+=1
            w.writerow([s,residue,d,s*(s+1),cnt['pass'],cnt['reflect'],cnt['break'],max(last,default=0)])
    print(rows,'(side, spacing) classes;',n,'incidence and spacing combinations',total)
    p=output/'trains.csv'
    ref=ROOT/'tables/trains.csv'
    if ref.exists():assert ref.read_bytes()==buf.getvalue().encode()
    p.parent.mkdir(exist_ok=True,parents=True)
    p.write_bytes(buf.getvalue().encode())
    sets(source,output)
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    test(Path(sys.argv[1])if len(sys.argv)>1 else Path('computed'))
