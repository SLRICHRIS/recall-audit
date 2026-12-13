"""Current and history-aware recall tests. CPython 3.12, standard library.

The empirical input is the archived set of counts or rank positions. No simulation.
Use python -IBu studies/proof/running.py from the project root. The optional
--all flag includes larger medical runs. No original study file is modified.
"""
from fractions import Fraction as F
from math import comb as C
from itertools import combinations
from pathlib import Path
import argparse, json, time

DATA=Path(__file__).resolve().parents[2]/"evidence_package"
def load(path):
    return json.loads((DATA/path).read_text())
def h(L,x): return (20*(L+x))//19+1-L
def alt(L,j): return (19*(L+j)-1)//20-L
def reject(N,t,y,j,a):
    if j>N-t+y: return True
    if a<y: return False
    return C(N-t,a-y)*C(N,j)>=20*C(N-t,j-y)*C(N,a)
def direct(N,L,positions):
    """Cross-check the running upper endpoint against testing every total."""
    U=N; alive=set(range(h(L,0),N+1))
    x=0; early=None
    for t in range(N+1):
        x+=int(t in positions)
        j=h(L,x)
        if early is None:
            U=min(U,x+N-t)
            while U>=j and reject(N,t,x,U,alt(L,U)): U-=1
            alive={r for r in alive if r>=j and not reject(N,t,x,r,alt(L,r))}
            assert alive==set(range(j,U+1))
            if U<j: early=(t,x)
        if reject(N,t,x,j,x):
            assert early is not None
            return early,(t,x)
    raise ArithmeticError
def cut(n,j,x,y):
    """First t with y previous finds rejecting j vs x, or making j impossible."""
    assert j<=n and y<=x<j
    left=C(n,j); right=20*C(n,x)
    l=y; r=n-j+y+1
    while l<r:
        m=(l+r)//2
        if C(n-m,x-y)*left >= C(n-m,j-y)*right: r=m
        else: l=m+1
    return l
def markers(n,d,k,b):
    """sum_{t=0}^{d-1} C(t,k) C(n-t,b-k) by (k+1)st marked position."""
    assert 0<=d<=n+1 and k>=0
    m=b+1
    lo=max(k+1,m-(n+1-d))
    hi=min(d,m)
    if lo>hi: return 0
    # Count possibilities with at least k+1 marks in the first d positions.
    v=total=C(d,lo)*C(n+1-d,m-lo)
    for z in range(lo,hi):
        v=v*(d-z)*(m-z)//((z+1)*(n+1-d-m+z+1))
        total+=v
    return total
def evaluate(n,L,H,running):
    """Sum survival at every prefix using integer first crossings.

    Consider prefixes with x discoveries at t. They survive the history-aware
    test exactly when h_x is feasible and has never previously crossed. Indeed,
    h is nondecreasing, and each rejection region among currently unsafe totals
    is an upper interval. Thus a past stop would have ruled out h_x, and a past
    rejection of h_x rules out all currently unsafe totals. Before a candidate
    is infeasible or crosses, seeing one positive cannot make its likelihood
    ratio larger. At fixed y, a run of misses increases the ratio.

    For each x, d_y is its first crossing with y<=x positives (or the first
    infeasible time). The original rule uses h_y instead of testing h_x at y.
    A surviving prefix must place positive y+1 by d_y, for all y<x, and end
    before d_x. Tighten the deadlines backwards by one draw for each required
    intervening positive. This leaves the same set of surviving prefixes.

    With x fixed, v_y counts y-positive prefixes first violating a deadline at
    d_y. Subtract earlier violating prefixes and all their continuations to
    obtain v_y. Survival summed over t<d_x gives the expected draws attributable
    to x. Requiring draw t+1 to be a positive also yields the probability of
    reaching x+1 discoveries. Both sums use markers() for exact convolution.
    """
    total=C(n,H); t_sum=x_sum=0
    need=max(0,alt(L,H)+1)
    safe=total if need==0 else 0
    base=[]
    for x in range(H+1):
        j=h(L,x)
        if j>n: break
        if running: ds=[cut(n,j,x,y) for y in range(x+1)]
        else:
            base.append(cut(n,j,x,x))
            ds=base[:]
        end=ds[-1]
        if end<=x: continue
        for y in range(x-1,-1,-1):
            ds[y]=min(ds[y],ds[y+1]-1)
        assert all(ds[y]>y for y in range(x+1))
        terms=[(0,0,1)]
        for y,d in enumerate(ds[:-1]):
            v=sum(weight*C(d-b,y-a) for a,b,weight in terms)
            assert v>=0
            terms.append((y,d,-v))
        z=sum(weight*markers(n-b,end-b,x-a,H-a) for a,b,weight in terms)
        assert z>=0
        t_sum+=z
        if x<H:
            find=sum(weight*markers(n-1-b,end-b,x-a,H-1-a) for a,b,weight in terms)
            assert 0<=find<=total
            x_sum+=find
            if x+1==need: safe=find
    return F(t_sum,total),F(x_sum,total),F(total-safe,total)
def check():
    paths=designs=strict=0
    for n in range(1,9):
        for L in [0,1,18,19,20,37,38,39,55,56,57,58,75,76,95,114,133]:
            for H in range(n+1):
                designs+=1
                ways=C(n,H)
                sums=[[0,0,0] for _ in range(2)]
                for order in combinations(range(1,n+1),H):
                    vals=direct(n,L,order)
                    paths+=1; strict+=int(vals[0][0]<vals[1][0])
                    for k,(t,x) in enumerate(vals):
                        sums[k][0]+=t; sums[k][1]+=x
                        sums[k][2]+=int(20*(L+x)<19*(L+H))
                for k in range(2):
                    out=evaluate(n,L,H,k==0)
                    assert tuple(F(v,ways) for v in sums[k])==out,(n,L,H,k,sums[k],out)
                    assert out[2]<=F(1,20)
    print("Enumerated",designs,"designs,",paths,"orders,",strict,"strictly earlier.")
    print("N=7, L=38, 0001 then misses:",direct(7,38,(4,)))
def agent():
    rows=load("evidence/results/anytime_recall/group_costs.json")
    for screen in ['header','one-model']:
        costs=[0,0]
        for hold in (1,2,3):
            data=rows["holdout_"+str(hold)][screen]
            n,L,H=[data[k] for k in ('N','L','H')]
            for mode in (0,1):
                t,x,bad=evaluate(n,L,H,mode)
                assert bad<=F(1,20)
                lookups=data['K0']+(t-x)*F(data['c_neg'],n-H)+(x*F(data['c_pos'],H) if H else 0)
                costs[mode]+=lookups
                print(screen,hold,'running' if mode else 'current', 'ET, EX, risk, lookups',*(float(v) for v in (t,x,bad,lookups)))
        print('total lookups by screen:',screen,*(float(v) for v in costs),'gap',float(costs[0]-costs[1]))
def clef():
    records=[]
    ranks=load("experiments/clef_rankings/rank_inputs.json")
    ranks['bm25']=load("experiments/document_review/topics.json")
    frozen=load("experiments/clef_rankings/rank_topic_results.json")
    frozen['bm25']=load("experiments/document_review/topic_results.json")
    for percent in (25,10):
        for name in ['bm25','strathclyde_al30','sheffield_4','waterloo_b']:
            work=[0,0]; risks=[0,0]; strict=0
            for topic,data in ranks[name].items():
                k=data['n']*percent//100
                L=sum(y<=k for y in data['positive_ranks'])
                H=len(data['positive_ranks'])-L
                n=data['n']-k
                orig=frozen[name][topic]['screens'][str(percent)]['rules']['proposed']
                t0,x0,p0=evaluate(n,L,H,False)
                t1,x1,p1=evaluate(n,L,H,True)
                assert t1<=t0 and x1<=x0 and p0<=p1<=F(1,20)
                assert abs(float(t0+k)-orig['mean_judgments'])<5.1e-9
                assert abs(float(p0)-orig['false_stop_probability'])<5.1e-13
                strict+=int(t1<t0)
                work[0]+=t0+k; work[1]+=t1+k
                risks[0]=max(risks[0],p0); risks[1]=max(risks[1],p1)
                records.append((name,percent,topic,n,L,H,float(t0+k),float(t1+k),float(p0),float(p1)))
            print(name,percent,strict,'mean work and maximal risks',*(round(float(a),10) for a in work+risks),
                  'percent',*(round(float(a*100/117561),6) for a in work))
    print('CLEF results in order: ranking, prefix %, topic, N, L, H, current work, historical work, current risk, historical risk')
    for r in records: print(','.join(map(str,r)))
if __name__=='__main__':
    start=time.perf_counter()
    check()
    agent()
    parser=argparse.ArgumentParser()
    parser.add_argument('--all',action='store_true')
    if parser.parse_args().all: clef()
    print('Seconds',round(time.perf_counter()-start,2))
