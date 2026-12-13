"""Recompute the frozen validation from archived positive ranks. Only the standard library is needed."""
import argparse, csv, io, json, hashlib, runpy
from pathlib import Path
from math import comb
from fractions import Fraction as F
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
run=runpy.run_path(str(HERE.parent/'proof/running.py'))
targ=runpy.run_path(str(HERE.parent/'target/check.py'))
switch=runpy.run_path(str(HERE.parent/'switch/analysis.py'))
def checkplan():
    ext=HERE.parent/'external'
    for file in (HERE/'Frozen.sha256',ext/'Frozen.sha256',ext/'Amendment.sha256'):
        for line in file.read_text().splitlines():
            h,name=line.split()
            assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h
def fastcut(n,j,x,y):
    # Cancel common factors in running.cut before computing each threshold.
    # g=j-x is much smaller than j when there are many matches.
    g=j-x
    left=comb(n-x,g)*comb(j-y,g)
    right=20*comb(j,g)
    lo=y; hi=n-j+y+1
    while lo<hi:
        mid=(lo+hi)//2
        if left>=right*comb(n-mid-x+y,g):hi=mid
        else:lo=mid+1
    return lo
def assess(args):
    label,topic,n,p,depth=args
    R=len(p)
    count=n*depth//100
    L=bisect_right(p,count)
    N=n-count; H=R-L
    # For current, use the equivalent forward recursion and also check the
    # original deadline recursion for modest residual counts.
    cur,cr=switch['score'](L,N,H)
    if H<=30:
        t,_,r=run['evaluate'](N,L,H,False)
        assert (cur,cr)==(t,r)
    solve=run['evaluate']
    solve.__globals__['cut']=fastcut
    ret,_,rr=solve(N,L,H,True)
    k=switch['cut'](L,N,0)
    miss=F(comb(N-k,H),comb(N,H))
    fixed=N-(N-k)*miss
    fr=miss if 20*L<19*R else F(0)
    target,_,tr=targ['evaluate'](n,p,59,59)
    assert 0<=ret<=cur<=fixed<=N and 0<=cr<=rr<=F(1,20) and 0<=tr<=F(1,20) and 0<=fr<=F(1,20)
    return label,topic,depth,(n,count,L,R,{'Retained':(count+ret,rr),'Current':(count+cur,cr),'Fixed':(count+fixed,fr),'Target-59':(target,tr)})
def recompute(data,jobs,external=False):
    orders=[(label,topic,v['n'],v['p'],depth) for label,ts in data.items() for topic,v in ts.items() for depth in ((25,) if external else (25,10))]
    for label,topic,n,p,d in orders: assert sorted(set(p))==p and all(1<=q<=n for q in p)
    orders.sort(key=lambda t:len(t[3])-bisect_right(t[3],t[2]*t[4]//100),reverse=True)
    result={}
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        futures=[pool.submit(assess,a) for a in orders]
        for f in as_completed(futures):
            label,topic,d,r=f.result()
            result[label,topic,d]=r
            print('Checked',label,topic,d,flush=True)
    return result
def dec(x):
    return targ['decimal'](x,12)
def csvtext(rows):
    buf=io.StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    return buf.getvalue()
def report(data,result,external=False):
    outputs=[['ranking','topic','design','n','first_pass','found','total_matches','method','expected_judgments','shortfall_probability']]
    sums=[['ranking','design','method','pairs','first_pass','found','total_matches','judgments','percent','max_risk_percent','minus_target_pp','wins','ties','losses','min_loo_pp','max_loo_pp','minus_fixed_depth_25_judgments','early_switches']]
    omit=[['ranking','omitted_topic','remaining_pairs','retained_minus_target_pp_at_25']]
    for label,ts in data.items():
        tot=sum(v['n'] for v in ts.values())
        for design in ([25] if external else [25,10,'switch']):
            rows={}
            for topic,v in ts.items():
                n=v['n'];p=v['p']
                chosen=10 if 20*bisect_right(p,n//20)>=19*bisect_right(p,n//10) else 25
                depth=chosen if design=='switch' else design
                rows[topic]=result[label,topic,depth]
            for method in (['Retained','Current','Target-59'] if external else ['Retained','Current','Fixed','Target-59']):
                w=[];diff=[];risk=[];v25=[];first=found=total=early=0
                for topic,(n,k,L,R,values) in rows.items():
                    e,b=values[method]
                    first+=k;found+=L;total+=R;early+=int(k==n//10)
                    outputs.append([label,topic,design,n,k,L,R,method,dec(e),dec(b)])
                    w.append(e);risk.append(b);diff.append(e-values['Target-59'][0])
                    v25.append(e-result[label,topic,25][4][method][0])
                loo=[]
                for t,d in zip(rows,diff):
                    if tot==rows[t][0]:continue
                    z=100*(sum(diff)-d)/(tot-rows[t][0])
                    loo.append(z)
                    if method=='Retained' and design==25:omit.append([label,t,tot-rows[t][0],dec(z)])
                sums.append([label,design,method,tot,first,found,total,dec(sum(w)),dec(100*sum(w)/tot),dec(100*max(risk)),dec(100*sum(diff)/tot),sum(v<0 for v in diff),diff.count(0),sum(v>0 for v in diff),dec(min(loo)) if loo else '',dec(max(loo)) if loo else '',dec(sum(v25)),early if design=='switch' else ''])
    return {'topics.csv':csvtext(outputs),'summary.csv':csvtext(sums),'omissions.csv':csvtext(omit)}
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    a=argparse.ArgumentParser()
    a.add_argument('--write',action='store_true')
    a.add_argument('--jobs',type=int,default=2)
    a.add_argument('--external',action='store_true',help='Run the separate Cohen drug review analysis')
    args=a.parse_args()
    checkplan()
    folder=HERE
    if args.external:
        folder=HERE.parent/'external'
        data=json.loads((folder/'ranks.json').read_text())
        data.update(json.loads((folder/'abstract_ranks.json').read_text()))
    else:
        data=json.loads((HERE/'ranks.json').read_text())
    rows=recompute(data,args.jobs,args.external)
    for name,txt in report(data,rows,args.external).items():
        if args.write:(folder/name).write_text(txt)
        assert txt==(folder/name).read_text(),name
        print('PASS',name)

