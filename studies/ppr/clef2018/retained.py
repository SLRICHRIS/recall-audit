"""Regenerate the 60 Retained work and risk results from the archived CLEF 2018 inputs."""
import runpy, json, sys, csv
from pathlib import Path
from fractions import Fraction as F
assert __debug__
base=Path(sys.argv[1]).resolve()
src=base/'studies/confirmation'
here=Path(__file__).resolve().parent
mod=runpy.run_path(str(src/'replay.py'))
solve=mod['run']['evaluate']
solve.__globals__['cut']=mod['fastcut']
saved={(v['ranking'],v['topic']):v for v in csv.DictReader((src/'topics.csv').open()) if v['design']=='25' and v['method']=='Retained'}
assert len(saved)==60
with (here/'retained_exact.txt').open('w') as out:
 for row in (here/'cases.txt').read_text().splitlines():
  r,d,t,k,n,L,H=row.split()
  k,n,L,H=map(int,(k,n,L,H))
  ret,_,risk=solve(n,L,H,True)
  work=k+ret
  assert mod['dec'](work)==saved[r,t]['expected_judgments'] and mod['dec'](risk)==saved[r,t]['shortfall_probability']
  assert 0 <= risk <= F(1,20) and k<=work<=k+n
  print(r,d,t,work,risk,file=out,flush=True)
print('All 60 Retained work and risk results reproduced at archived precision.')
