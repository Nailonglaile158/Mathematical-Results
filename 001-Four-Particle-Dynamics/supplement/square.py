"""Classify and check the four-site mechanism. All finite computations use
the original block rule on configurations too small to wrap. The geometric
proof, not enumeration, gives the statements for unbounded sizes and time."""
from pathlib import Path
from source.run import RULES,update,PORT,READ,window,measure
from itertools import combinations,product
from collections import defaultdict,Counter
import csv,io
R=RULES['main']
root=Path(__file__).resolve().parent
def vertex(x,y,t):
    a,b=x-(x-t)%2,y-(y-t)%2
    return (a+b)//2,(a-b)//2
def edge(x,y,t):
    u,v=vertex(x,y,t)
    j,k=vertex(x,y,t-1)
    return u,v,u-j,v-k
def cell(u,v,a,b):
    assert abs(a)+abs(b)==1
    return u+v+int(a+b<0),u-v+int(a-b<0)
def steps(s,n):
    for t in range(n+1):
        assert all(max(abs(x),abs(y))<126 for x,y in s)
        e={edge(x,y,t)for x,y in s}
        assert len(e)==len(s) and all((u+v-t)%2==0 for u,v,a,b in e)
        assert {cell(*z) for z in e}==s
        yield t,s,e
        if t<n:s=update(s,t%2,R)[0]
def blocks():
    for p in (0,1):
        for mask in range(16):
            pts={(p+i%2,p+i//2) for i in range(4) if mask&(1<<i)}
            D={(a,b)for x,y in pts for u,v,a,b in [edge(x,y,p)]}
            if len(D)==1:out=D
            elif len(D)==2 and all((-a,-b)in D for a,b in D):out={(b,a)for a,b in D}
            else:out={(-a,-b)for a,b in D}
            y=update(pts,p,R)[0]
            assert {(a,b)for x,w in y for u,v,a,b in [edge(x,w,p+1)]}==out
def square(d):
    return {cell(*e)for e in ((0,0,-1,0),(0,0,0,-1),(d,d,1,0),(d,d,0,1))}
def free(e):
    # Two rays could next meet only if the relative velocity in a nonzero
    # coordinate takes their difference to 0 at a common nonnegative integer time.
    for a,b in combinations(e,2):
        eligible=None
        for i in (0,1):
            n=a[i]-b[i];v=b[i+2]-a[i+2]
            if v==0 and n!=0:break
            if v!=0:
                if n%v or n//v<0:break
                if eligible is not None and eligible!=n//v:break
                eligible=n//v
        else:return False
    return True
def scatters(d,out):
    c=square(d);freq=Counter()
    for y in range(d+1):
        for tau in range(y%2,2*d,2):
            # Enter at 2d + tau, after one complete cycle.
            t0=2*d+tau;v=cell(-t0,y,1,0)
            end=6*d
            contacts=[]
            for t,b,e in steps(c|{v},end):
                if t<t0:continue
                by=Counter((x,y)for x,y,_,_ in e)
                contacts.extend((t,u,z,m)for (u,z),m in sorted(by.items())if m>=2 and(m>2 or u not in (0,d) or z not in (0,d)))
            assert t==end
            if c<=b:
                u=(b-c).pop()
                if u==cell(end-t0,y,1,0):kind='pass'
                else:
                    assert u==cell(t0-end,y,-1,0)
                    kind='reflect'
            else:
                assert free(e)
                kind='break'
            expected='reflect'if y in (0,d) and tau==y else ('break' if y in (0,d)or tau in (y,2*d-y) else 'pass')
            assert expected==kind
            # Check every encounter outside the ordinary corner pairs.
            if y in (0,d) and tau==y:want=[(t0,0,y,3)]
            elif 0<y<d:want=[(t0,0,y,2)]if expected=='break' else []
            else:
                lag=(tau-y)%(2*d)
                a=lag//2;assert 1<=a<d
                hit=t0+d-a
                want=[(hit,d-a,y,2),(hit+d,d-a,d-y,2)]
            assert want==contacts,(d,y,tau,want,contacts)
            freq[kind]+=1
            out.writerow([d,y,tau,kind,' '.join('%d/%d/%d/%d'%z for z in contacts)])
    assert freq['pass']==(d-1)*(d-2) and freq['break']==4*(d-1) and freq['reflect']==2
    return freq
def family():
    for d in range(1,33):
        x=square(d);classes=set()
        for t,s,e in steps(x,2*d):
            if t==2*d:assert s==x;continue
            # Re-center after changing the parity of the active partition.
            a=min(u for u,v in s);b=min(v for u,v in s)
            key=tuple(sorted((u-a+(a-t)%2,v-b+(b-t)%2)for u,v in s))
            assert key not in classes;classes.add(key)
            count=Counter((u,v)for u,v,a,b in e)
            assert all(m<=2 for m in count.values())
            assert sum(m==2 for m in count.values())==(2 if t in (0,d)else 0)
        assert len(classes)==2*d
    stream=io.StringIO();w=csv.writer(stream,lineterminator='\n')
    w.writerow(['side','y','tau','result','extra_events_t_u_v_multiplicity'])
    f=Counter()
    for d in range(1,13):f+=scatters(d,w)
    print('Incidences',sum(f.values()),dict(f))
    return stream.getvalue()
def read(name):
    with (root/'data'/name).open()as f:return list(csv.DictReader(f))
def records():
    stream=io.StringIO();w=csv.writer(stream,lineterminator='\n')
    w.writerow(['case','probe','t','u','v','incoming_du','incoming_dv','multiplicity','x','y'])
    for x in read('steps.csv'):
        k=int(x['background_id'])
        if k not in (4,44) or x['t']!='32':continue
        def pts(key):return {tuple(map(int,y.split(',')))for y in x[key].split()}
        z=pts('no_write')
        assert len(z)==4
        for probe in (0,1):
            for t,s,e in steps(z|({PORT}if probe else set()),20):
                n=Counter((u,v)for u,v,a,b in e)
                for u,v,a,b in sorted(e):w.writerow([k,probe,t,u,v,a,b,n[u,v],*cell(u,v,a,b)])
            if probe==0:assert s==z
            elif k==4:assert free(e) and sorted(e)==[(-3,-11,0,-1),(-2,-12,0,-1),(-2,-8,0,-1),(-1,-9,0,-1),(8,2,1,0)]
            else:assert s-z=={cell(-18,0,-1,0)} and z<=s
        pair=(pts('window_A'),pts('window_B'))
        assert pair==((set(),z) if k==4 else (z,set()))
        data=[t for t in read('repeat.csv') if int(t['background_id'])==k]
        assert len(data)==4
        observed=[]
        for l,row in enumerate(data):
            assert row['delay']==str(32+20*l) and all(PORT not in u for u in pair)
            z=measure(pair,0,R);observed.append(z['diff'])
            for field in ('A0','A1','B0','B1','diff'):assert str(z[field])==row[field]
            pair=tuple(list(steps(u|{PORT},20))[-1][1]for u in pair)
            for field,pts1 in zip(('after_A','after_B'),pair):
                assert window(pts1)=={tuple(map(int,c.split(',')))for c in row[field].split()}
        print('Recorded serial probes, transplanted dynamics',k,observed)
    return stream.getvalue()
def check():
    blocks()
    for fname,val in [('scattering.csv',family()),('square.csv',records())]:
        expected=(root/'tables'/fname).read_text()
        assert val==expected
        print('MATCH',fname,len(val.splitlines())-1)
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    check()
