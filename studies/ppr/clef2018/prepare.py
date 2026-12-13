import csv,sys,json,pathlib,hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'repo'/'IEEE_Submission'
assert __debug__
conf=root/'studies/confirmation'
ppr=root/'studies/ppr'
ranks=json.loads((conf/'ranks.json').read_text())
data=[d for d in csv.DictReader((conf/'topics.csv').open()) if d['method']=='Retained' and d['design']=='25']
assert len(data)==60
with (here/'cases.txt').open('w') as out:
 for d in data:
  r,t=d['ranking'], d['topic']; a=ranks[r][t]; n=a['n']; k=n//4; L=sum(i<=k for i in a['p']); H=len(a['p'])-L
  assert (n,k,L,H+L)==tuple(int(d[v]) for v in ('n','first_pass','found','total_matches'))
  assert n-k<=59840 and H<=300 and L+H<=1000
  print(r,25,t,k,n-k,L,H,file=out)
for name in ('intersect','independent'):
 s=(ppr/(name+'.cpp')).read_text();assert s.count('u.n<30000' if name=='independent' else 'c.n<30000')==1
 s=s.replace('u.n<30000','u.n<=59840 && u.H<=300 && u.L+u.H<=1000').replace('c.n<30000','c.n<=59840 && c.H<=300 && c.L+c.H<=1000')
 if name=='intersect':
  i=s.index('struct Factorials {'); j=s.index('// Beta(',i)
  s=s[:i]+"""// Retain the exact product every 64 steps; reconstruct intervening values on demand.
struct Checkpoints {
    int scale,plus; vector<Z> checkpoint;
    Z operator[](int k) const {
        Z tmp=checkpoint[k/64];
        for(int i=(k/64)*64; i<k; ++i)tmp*=scale*i+plus;
        return tmp;
    }
};
struct Factorials {
    Checkpoints v; vector<Head> a;
    Factorials(int n,int scale,int plus):v{scale,plus,{}} {
        a.reserve(n+1);Z tmp=1;
        for(int i=0;i<=n;i++){
            if(i%64==0)v.checkpoint.push_back(tmp);
            a.emplace_back(tmp);
            if(i<n)tmp*=scale*i+plus;
        }
    }
};
""" + s[j:];s=s.replace('x*(n+1)/t','int(1LL*x*(n+1)/t)')
 (here/(name+'.cpp')).write_text(s)
