"""Check each unrounded Full PPR count against both numerical recursions, and pooled display values."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from math import comb
assert __debug__
root=Path(__file__).resolve().parent
def table(file,width):
    lines=[x.split() for x in (root/file).read_text().splitlines() if x]
    data={tuple(line[:width]):line[width:] for line in lines}
    assert len(lines)==len(data)
    return data
cases=table('cases.txt',3)
ret=table('retained_exact.txt',3)
exact=table('all_exact.txt',4)
first=table('all_approx.txt',4)
second=table('forward.txt',4)
assert len(cases)==len(ret)==60 and sorted(ret)==sorted(cases)
assert len(exact)==120 and sorted(exact)==sorted(first)==sorted(second)
groups=defaultdict(list)
deltas=[[],[]]
for key,row in exact.items():
    rank,depth,topic,q=key
    k,n,L,H=map(int,cases[key[:3]])
    assert str(depth)=='25' and k==(k+n)//4
    work,short=map(F,ret[key[:3]])
    assert k<=work<=n+k and 0<=short<=F(1,20)
    D,A,a,B,b,C,c=map(int,row)
    assert D==comb(n,H)
    assert 0<=C<=B<=A<=D*n and 0<=a<=b<=c and c*20<=D
    fw=k+F(C,D)
    fr=F(c,D)
    for i,x in enumerate((first,second)):
        nw,nr=map(F,x[key][:2])
        dw,dr=abs(fw-nw),abs(fr-nr)
        assert dw<F(1,10**7) and dr<F(1,10**10)
        deltas[i].append((dw,dr))
    groups[rank,{'99':'Sparse','1':'Flat'}[q]].append((n+k,work,fw,short,fr))
for i,method in enumerate(('By candidate total','By draw')):
    d,r=zip(*deltas[i])
    print('%s versus integer totals (%d comparisons), maximum absolute differences %.12g judgments and %.12g shortfall probability.'%(method,len(d),float(max(d)),float(max(r))))
for key,rows in sorted(groups.items()):
    size,old,new,rr,rn=zip(*rows)
    n=sum(size)
    assert n==218496 and len(rows)==30
    assert sum(int(v[0]) for k,v in cases.items() if k[0]==key[0])==54613
    delta=sum(new)-sum(old)
    loo=[100*(delta-b+a)/(n-k) for k,a,b,*_ in rows]
    assert min(loo)>0
    print(*key, 'Retained and Full PPR work percent %.8f %.8f; expected saving %d; Retained wins %d; omission range %.8f to %.8f; maximum risks %.8f %.8f percent.'%(
       100*sum(old)/n,100*sum(new)/n,round(delta),sum(b>a for a,b in zip(old,new)),min(loo),max(loo),max(rr)*100,max(rn)*100))
print('All 120 comparisons agreed with both numerical methods. Every omission preserved the direction of the pooled difference.')
