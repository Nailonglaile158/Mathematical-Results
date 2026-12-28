"""Rebuild the six tables containing the two historical examples and their cohort."""
from pathlib import Path
from collections import Counter
import tempfile,csv,sys,subprocess,shutil,filecmp
here=Path(__file__).resolve().parent
def check():
    with tempfile.TemporaryDirectory()as d:
        tmp=Path(d)
        for name in ('run.py','cases.py'):
            shutil.copyfile(here/'source'/name,tmp/name)
            subprocess.run([sys.executable,'-B',name],cwd=tmp,check=True)
        wanted=sorted(p.name for p in (here/'data').glob('*.csv'))
        assert sorted(p.name for p in tmp.glob('*.csv'))==wanted and len(wanted)==6
        for name in wanted:
            assert filecmp.cmp(here/'data'/name,tmp/name,shallow=False)
            print('MATCH',name)
    with (here/'data/readings.csv').open()as f:
        rows=[r for r in csv.DictReader(f)if r['rule']=='main']
    assert len(rows)==600
    scores={}
    for row in rows:
        k=int(row['background_id']),int(row['delay']),row['branch']
        assert k not in scores
        inputs=[int(row[c],2) for c in ('A0','A1','B0','B1')]
        a,b,c,d=inputs
        n=bin(a^b^c^d).count('1')
        assert n==int(row['diff'])
        scores[k]=n
    good=[i for i in range(1,101)if all(scores[i,t,b]>0 for t in (32,48,64) for b in ('world','window'))]
    assert good==[4,44]
    print('Selected backgrounds satisfying all six conditions:',good)
if __name__=='__main__':
    if not __debug__:raise ValueError('Run without -O.')
    check()
