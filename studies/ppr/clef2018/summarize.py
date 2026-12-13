"""Verify results and compare Full PPR against Retained. No simulation or network access."""
import sys, csv, math
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
assert __debug__
base=Path(__file__).resolve().parent
def rows(name):
    return [s.split() for s in (base/name).read_text().splitlines() if s.strip()]
def group(name,n):
    z=rows(name)
    a={tuple(v[:n]):v[n:] for v in z}
    assert len(a)==len(z)
    return a
def write(name,report):
    with (base/name).open('w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(report)
def fmt(x):return format(float(x),'.12f')
cases=group('cases.txt',3)
ret=group('retained_exact.txt',3)
exact=group('all_exact.txt',4)
approx=group('all_approx.txt',4)
assert cases.keys()==ret.keys() and len(cases)==60 and exact.keys()==approx.keys() and len(exact)==120
detail=[['ranking','pass_pct','topic','prior','pairs','first_pass','L','H','retained_work','retained_risk','full_ppr_work','full_ppr_risk','full_minus_retained','latest_work','upper_work']]
pooled=[['ranking','prior','topics','pairs','retained_work','retained_pct','full_ppr_work','full_ppr_pct','full_minus_retained','gap_pp','retained_wins','ties','retained_losses','min_loo_gap_pp','max_loo_gap_pp','retained_max_risk_pct','full_ppr_max_risk_pct']]
omits=[['ranking','prior','omitted_topic','remaining_pairs','gap_pp']]
groups=defaultdict(list)
maxwork=maxrisk=0.
for key in sorted(cases):
    rank,d,t=key
    k,n,L,H=map(int,cases[key])
    rw,rr=map(F,ret[key])
    assert k<=rw<=k+n and 0<=rr<=F(1,20)
    for b,name in [('99','Sparse'),('1','Flat')]:
        zk=key+(b,)
        den,*z=map(int,exact[zk])
        assert den==math.comb(n,H) and len(z)==6
        a,ar,u,ur,v,vr=[F(x,den) for x in z]
        assert 0<=v<=u<=a<=n and 0<=ar<=ur<=vr<=F(1,20)
        w=k+v
        pw,pr=map(float,approx[zk][:2])
        maxwork=max(maxwork,abs(float(w)-pw));maxrisk=max(maxrisk,abs(float(vr)-pr))
        assert maxwork<1e-7 and maxrisk<1e-10
        detail.append([rank,d,t,name,n+k,k,L,H,*map(fmt,(rw,rr,w,vr,w-rw,k+a,k+u))])
        groups[rank,name].append((t,k+n,rw,rr,w,vr))
for (rank,name),g in groups.items():
    ts,ns,rw,rr,w,vr=zip(*g)
    m=sum(ns)
    assert len(ts)==len(set(ts))==30 and m==218496
    work=sum(w); rwork=sum(rw); change=work-rwork
    diffs=[xi-yi for xi,yi in zip(w,rw)]
    loo=[100*(change-x)/(m-n) for n,x in zip(ns,diffs)]
    for t,n,delta in zip(ts,ns,loo):
        omits.append([rank,name,t,m-n,fmt(delta)])
    pooled.append([rank,name,len(g),m,*map(fmt,(rwork,100*rwork/m,work,100*work/m,change,100*change/m)),sum(a>0 for a in diffs),sum(a==0 for a in diffs),sum(a<0 for a in diffs),*map(fmt,(min(loo),max(loo),100*max(rr),100*max(vr)))])
write('summary.csv',pooled)
write('topics.csv',detail)
write('leave_one_out.csv',omits)
print('PASS: 60 Retained cases, 120 Full PPR cases, 120 leave-one-out comparisons.')
print('Maximum error vs numerical recursion: work',maxwork,'risk',maxrisk)
print((base/'summary.csv').read_text())
