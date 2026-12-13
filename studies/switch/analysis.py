"""Exact finite-population replay. Ranked prefixes decide depth, future labels only score it."""
import csv
import json
import sys
from pathlib import Path
from math import comb
from fractions import Fraction as F
from bisect import bisect_right
from statistics import median
from io import StringIO
from functools import lru_cache

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / 'evidence_package/experiments'
NAMES=['BM25','Sheffield 4','AL30','Waterloo B']

def load(name):
    return json.loads((DATA/name).read_text())

def choose(n, label, early=1, den=2, multi=False):
    """label(rank) is a forward-only, one-based reader. No access to suffix."""
    positions=[n//10, n//4] if not multi else [n*j//100 for j in (10,15,20,25)]
    count=[0]
    for i,end in enumerate(positions):
        for pos in range(len(count),end+1):
            count.append(count[-1]+label(pos))
        a=count[early*end//den] if not multi else count[n*(5+5*i)//100]
        if 20*a>=19*count[end] or end==positions[-1]:
            return end,count[end]
    raise AssertionError

def cut(L,N,x):
    g=(L+x)//19+1
    u=comb(N-x,g)
    v=20*comb(x+g,g)
    lo,hi=x-1,N
    while hi-lo>1:
        j=(lo+hi)//2
        if u>=v*comb(N-j,g):hi=j
        else:lo=j
    return hi

@lru_cache(None)
def score(L,N,H):
    # Forward count of paths. A new discovery can cause an immediate
    # stop even if the earlier state had a later no-discovery threshold.
    times=[cut(L,N,x) for x in range(H+1)]
    active=[1]+[0]*H
    total=comb(N,H)
    mass=work=bad=0
    for t in range(N+1):
        for x in range(min(t,H),max(0,H+t-N)-1,-1):
            if x: active[x]+=active[x-1]
            if active[x] and t>=times[x]:
                w=active[x]*comb(N-t,H-x)
                mass+=w
                work+=t*w
                if 20*(L+x)<19*(L+H): bad+=w
                active[x]=0
        if mass==total:break
    assert mass==total and 20*bad<=total
    return F(work,total), F(bad,total)

def group():
    ra=load('clef_rankings/rank_inputs.json')
    re=load('clef_rankings/rank_topic_results.json')
    for name,key in zip(NAMES,['bm25','sheffield_4','strathclyde_al30','waterloo_b']):
        if key=='bm25':
            yield name,load('document_review/topics.json'),load('document_review/topic_results.json')
        else:yield name,ra[key],re[key]

def compare():
    per=[]; agg=[]
    for name,ts,results in group():
        cost = {k:[] for k in ('10','15','20','25','half','third','two_thirds','step','best_pair','best_four')}
        risks={k:[] for k in cost}
        ns=sum(r['n'] for r in ts.values())
        assert ns==117561 and len(ts)==30
        for topic,r in sorted(ts.items()):
            n=r['n']; p=r['positive_ranks']
            # Issue each prefix sequentially before using the suffix to score any action.
            actions={}
            for mode,kwargs in [('half',{}),('third',dict(den=3)),('two_thirds',dict(early=2,den=3)),('step',dict(multi=True))]:
                calls=[]
                def label(pos):
                    assert pos==len(calls)+1
                    calls.append(pos)
                    return int(pos in p)
                d,k=choose(n,label,**kwargs)
                assert len(calls)==d and k==bisect_right(p,d)
                actions[mode]=d
            scores={}
            for dep in (10,15,20,25):
                d=n*dep//100; L=bisect_right(p,d)
                t,risk=score(L,n-d,len(p)-L)
                scores[d]=(d+t,risk)
                actions[str(dep)]=d
                if dep in (10,25):
                    a=results[topic]['screens'][str(dep)]['rules']['proposed']
                    assert abs(float(t+d)-a['mean_judgments'])<1e-7
                    assert abs(float(risk)-a['false_stop_probability'])<1e-10
            actions['best_pair']=min([n//10,n//4],key=lambda d: scores[d][0])
            actions['best_four']=min(scores,key=lambda d:scores[d][0])
            for mode,d in actions.items():
                c,risk=scores[d]
                cost[mode].append(c);risks[mode].append(risk)
                per.append([name,topic,n,mode,bisect_right(p,n//20),bisect_right(p,n//10),d,bisect_right(p,d),len(p),f'{float(c):.9f}',f'{float(risk):.12f}'])
        for mode,vals in cost.items():
            v=sum(vals)
            gain=[a-b for a,b in zip(cost['25'],vals)]
            g=sum(gain)
            k=sum(a==b for a,b in zip(vals,cost['10']))
            agg.append([name,mode,k,f'{float(v):.7f}',f'{float(100*v/ns):.6f}',f'{float(100*max(risks[mode])):.8f}',f'{float(g):.6f}',sum(x>0 for x in gain),sum(x==0 for x in gain),sum(x<0 for x in gain),sum(g-x<0 for x in gain),f'{float(max(gain)):.4f}',f'{float(min(gain)):.4f}',f'{float(v-sum(cost["best_pair"])):.6f}',f'{float(v-sum(cost["best_four"])):.6f}'])
    return per,agg

def save(name,heading,rows):
    f=StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerow(heading.split());w.writerows(rows)
    path=HERE/name
    if '--write' in sys.argv: path.write_bytes(f.getvalue().encode())
    else: assert path.read_text()==f.getvalue(),name

if __name__=='__main__':
    a,b=compare()
    save('topics.csv','ranking topic n policy hits5 hits10 depth hits total expected_judgments risk',a)
    save('summary.csv','ranking policy same_cost_as10 expected_judgments percent max_risk_pct saves_vs25 wins ties losses omissions_losing_to25 max_gain max_loss_signed regret_vs_best_pair regret_vs_best_four',b)
    for row in b:
        print(*row[:11])
    # Mathematical two-continuation bound. These are conditional costs, not observed outcomes.
    z=score(45,9457,0)[0]+1050;v=score(45,9457,1)[0]+1050
    y=score(45,7881,0)[0]+2626
    assert y==score(46,7881,0)[0]+2626==7603 and z==7023
    assert cut(45,9457,1)==7262
    assert v==z+F(5973*(7262-5973),9457)
    A=y-z;B=v-y
    print('One extra positive, immediate switch',float(v),'regret lower bound',float(A*B/(A+B)))
    print('PASS. 480 fixed-depth workloads and risks, 240 endpoint pairs cross-checked.')
