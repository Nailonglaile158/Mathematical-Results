"""Check the five escaping directions in the single-probe proof.
Section 4.1 in the condensed draft, 3.4 in the longer study.
Each event uses the incoming state at its integer time. All cell updates
come from the archived rule. Reflections across the horizontal midline
require an additional time shift by s modulo 2s.
"""
from square import cell,square,steps,free
from collections import Counter

def escape(s,y,tau):
    """Return the time and five incoming rays, after the last event.
    The reference lower-left encounter is at absolute time 2s.
    """
    if y in (0,s):
        a=((tau-y)%(2*s))//2
        if a==0:return
        z=s-a
        reflect=(y==s)
        shift=tau-2*a
        assert (not reflect and shift==0) or (reflect and abs(shift)==s)
        now=2*s+a+1+shift
        rays={(0,-a-1,0,-1),(s,s-a-1,0,-1),(z,-s-1,0,-1),
              (z,s-1,0,-1),(z+1,s,1,0)}
    else:
        if tau not in (y,2*s-y):return
        reflect=(tau!=y)
        h=s-y if reflect else y
        now=2*s+(s if reflect else 0)
        rays={(0,0,-1,0),(0,2*h-2*s,0,-1),(s,s,0,1),
              (-s,s,-1,0),(h-2*s,h,-1,0)}
    if reflect:rays={(u,s-v,a,-b)for u,v,a,b in rays}
    assert len(rays)==5 and free(rays) and tau<now<=tau+2*s
    return 2*s+now,rays

def check():
    c=Counter()
    for s in range(1,13):
        for y in range(s+1):
            for tau in range(y%2,2*s,2):
                result=escape(s,y,tau)
                if not result:continue
                t0=2*s+tau
                end,desired=result
                support=square(s)|{cell(-t0,y,1,0)}
                last=0
                for t,_,rays in steps(support,end):
                    if len({(u,v)for u,v,a,b in rays})<5:last=t
                assert desired==rays,(s,y,tau,desired,rays)
                assert t0<=last<end and free(rays)
                c['boundary' if y in (0,s)else 'interior']+=1
    assert c=={'interior':132,'boundary':132}
    print('Exact outgoing positions and directions on all 264 disruptions:',dict(c))
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    check()
