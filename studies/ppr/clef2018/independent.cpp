// Independent full-intersection cross-check with floating prefix probabilities.
// Compile g++ -std=c++17 -O3 -fopenmp independent.cpp -lgmpxx -lgmp -o independent
// Input: rank depth topic screen_size n L H.
// Output: rank depth topic b work risk exact_fallbacks cells.
// Priors Beta(1/b,1) with b=1 and b=99. Targets 95% recall and 5% risk.
// This numerical cross-check does not supply the primary exact results.
// It iterates over candidate totals j, counting prefix probabilities at each
// arrival time. The separate exact solver iterates over time and uses integer counts.
#include <gmpxx.h>
#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <string>
#include <algorithm>
#include <sstream>
#include <cassert>
using namespace std;

struct Instance {string rank, topic; int pct,k,n,L,H;};
struct Bounds {int lo=1, hi=0;};
struct Pair{double both,only;};
mpz_class choose(int n,int k){
  mpz_class b;
  if(k>=0 && k<=n) mpz_bin_uiui(b.get_mpz_t(),n,k);
  return b;
}
struct Solve{
 int n,L,H,b,needed;
 vector<double> fac,poch,divisor;
 long long exact=0, cells=0;
 Solve(Instance z,int p):n(z.n),L(z.L),H(z.H),b(p),needed((19*(z.L+z.H)+19)/20-z.L),
  fac(n+2),poch(n+2),divisor(n+2){
  const long double a=1.L/b;
  for(int i=1;i<=n+1;++i){
    fac[i]=lgammal(i+1);
    poch[i]=lgammal(i+a)-lgammal(a);
    if(i<=n)divisor[i]=1./(n+1-i);
  }
 }
 bool inside(int t,int y,int j){
   ++exact;
   mpz_class lhs=choose(n,j),rhs=20*choose(n-t,j-y);
   if(b==1)rhs*=(t+1)*choose(t,y);
   else{
     for(int i=1;i<=t-y;++i)lhs*=b*i;
     for(int i=y;i<=t;++i)rhs*=1+b*i;
   }
   return lhs<rhs;
 }
 // Accepted times for hypothesis j with y matches. The PPR falls then rises.
 Bounds bounds(int j,int y){
    int z=j-y;
    double c=poch[y]-log(b*20.)+fac[n]-fac[j]-fac[n-j]+fac[z];
    auto ok=[&](int t){
       double d=c+(fac[t-y]-poch[t+1])+(fac[n-t-z]-fac[n-t]);
       return abs(d)<1.e-8 ? inside(t,y,j) : d<0;
    };
    int lo=y,hi=n-z;
    // At the minimum, the multiplier for a further miss first reaches one:
    // t*(1+b*j) >= n*(1+b*y) - (j-y)*(1+b). Clip to feasible times.
    int mid=(1LL*n*(1+b*y)-z*(1+b)+(b*j))/(1+b*j);
    mid=max(lo,min(hi,mid));
    if(!ok(mid))return {};
    int a=lo-1,d=mid;
    if(ok(lo))d=lo;
    while(d-a>1){
      const int m=(a+d)/2;
      (ok(m)?d:a)=m;
    }
    int l=mid,r=hi+1;
    if(ok(hi))l=hi;
    while(r-l>1){
      const int m=(r+l)/2;
      (ok(m)?l:r)=m;
    }
    return {d,l};
 }
 pair<double,double> run(){
    vector<Bounds> base(H+1),higher(H+1);
    vector<Pair> prior(n+1),next(n+1);
    long double elapsed=0, success=needed<=0;
    for(int j=n;j>=(L/19+1);--j){
      // j is unsafe through y=lmax. An extra positive cannot make a safe total unsafe.
      int lmax=min(H, (19*(L+j)-1)/20-L);
      Bounds src;
      for(int y=0;y<=lmax;++y){
         base[y]=bounds(j,y);
         Bounds current=base[y];
         int lo=max(current.lo,y==0?0:src.lo+1);
         int hi=min(current.hi,n-H+y);
         int plo=max(lo,higher[y].lo),phi=min(hi,higher[y].hi);
         if(hi<lo){
            fill(base.begin()+y,base.end(),Bounds{});
            break;
         }
         double q=0,p=0;
         double subtotal=0,found=0;
         int ts=lo;
         if(y==0){
            assert(lo==0);
            if(plo==0&&phi>=0)p=1;else q=1;
            next[0]={p,q};subtotal=q; ts=1;
            if(needed==1)found=q*H*divisor[1];
         }
         // p tracks survival of both j and j+1. q tracks survival of j only.
         // Summing q counts exactly once because the surviving set is an interval.
         for(int t=ts;t<=hi;++t){
            double a=0,bx=0;
            if(y&&t<=src.hi+1){a=prior[t-1].both;bx=prior[t-1].only;}
            p=(p*(n-H+y+1-t)+a*(H-y+1))*divisor[t];
            q=(q*(n-H+y+1-t)+bx*(H-y+1))*divisor[t];
            if(t<plo||t>phi){q+=p;p=0;}
            next[t]={p,q};
            subtotal+=q;
            // The first draw delivering the required match certifies actual
            // success on that path even if screening continues afterwards.
            if(y+1==needed)found+=q*(H-y)*divisor[t+1];
         }
         cells+=hi-lo+1;
         elapsed+=subtotal;
         success+=found;
         prior.swap(next);
         src={lo,hi};
      }
      higher.swap(base);
    }
    long double risk=1-success;
    assert(risk>=-1e-9L && risk<=0.050000001L);
    return {(double)elapsed,(double)risk};
 }
};
int main(){
 vector<Instance> v;Instance u;
 while(cin>>u.rank>>u.pct>>u.topic>>u.k>>u.n>>u.L>>u.H){
   assert(1<=u.n && u.n<=59840 && u.H<=300 && u.L+u.H<=1000 && u.L>=0 && u.L<=u.k && u.H>=0 && u.H<=u.n);
   v.push_back(u);
 }
 vector<string> out(v.size()*2);
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<(int)out.size();++i){
  Instance z=v[i/2]; Solve sol(z,(i%2?99:1));auto ans=sol.run();
  ostringstream s;
  s<<setprecision(16)<<z.rank<<" "<<z.pct<<" "<<z.topic<<" "<<sol.b<<" "<<z.k+ans.first<<" "<<ans.second<<" "<<sol.exact<<" "<<sol.cells<<"\n";
  out[i]=s.str();
 }
 for(auto &s:out)cout<<s;
}
