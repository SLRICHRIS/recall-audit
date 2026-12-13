// Time-forward Full PPR cross-check. Uses exact boundaries and floating-point probability weights.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <map>
#include <array>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
using Wide=unsigned __int128;
Z choose(int n,int k) {
    Z z=0;
    if(k>=0 && k<=n) mpz_bin_uiui(z.get_mpz_t(),n,k);
    return z;
}
// Exact interval enclosure for positive factorials. Represent V between
// m*2^s and (m+1)*2^s, rounded off only for the fast comparison.
struct Head {
    unsigned m; int s;
    Head(const Z& v) {
        s=int(mpz_sizeinbase(v.get_mpz_t(),2))-22;
        Z z;
        if(s>=0)z=v>>s;else z=v<<(-s);
        m=z.get_ui();
    }
};
struct Bound {
    Wide low,high; int s;
    Bound(unsigned k, Head a, Head b, Head c, Head d, Head e):
        low(Wide(k)*a.m*b.m*c.m*d.m*e.m),
        high(Wide(k)*(a.m+1)*(b.m+1)*(c.m+1)*(d.m+1)*(e.m+1)),
        s(a.s+b.s+c.s+d.s+e.s) {}
};
bool ge(Wide a,int s,Wide b,int t) {
    if(s<t) return t-s<128 && ((a>>(t-s))>=b);
    if(s-t>=128) return true;
    return a>(~Wide(0)>>(s-t)) || (a<<(s-t))>=b;
}
// Retain the exact product every 64 steps; reconstruct intervening values on demand.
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
// Beta(1/q,1) ordered mass is D[t-x]*B[x]/B[t+1] with
// D[s]=q^s*s!, B[s]=prod_{i=0}^{s-1}(1+iq).
struct Rule {
    const Factorials &F,&D,&B;
    bool out(int n,int t,int x,int j) const {
        if(j<x||j>x+n-t) return true;
        const int z=t-x;
        // Reject iff m(t,x) >= 20*f_j(t,x). Factors before the shifts
        // fit in 116 bits. If intervals touch, compare the exact integers.
        Bound l(1,D.a[z],B.a[x],F.a[n],F.a[j-x],F.a[n-j-z]);
        Bound r(20,B.a[t+1],F.a[n-t],F.a[j],F.a[n-j],F.a[0]);
        if(ge(l.low,l.s,r.high,r.s)) return true;
        if(ge(r.low,r.s,l.high,l.s)) return false;
        return D.v[z]*B.v[x]*F.v[n]*F.v[j-x]*F.v[n-j-z]
               >=20*B.v[t+1]*F.v[n-t]*F.v[j]*F.v[n-j];
    }
    // For fixed t,x, f_j is log-concave. Search from a previous
    // interval, checking each updated endpoint and its outer neighbor.
    void interval(int n,int t,int x,int &l,int &u)const{
        if(t==0){l=0;u=n;return;}
        const int end=x+n-t, mode=min(end,int(1LL*x*(n+1)/t));
        l=clamp(l,x,mode);u=clamp(u,mode,end);
        while(l> x && !out(n,t,x,l-1)) --l;
        while(l<mode && out(n,t,x,l)) ++l;
        while(u<end && !out(n,t,x,u+1)) ++u;
        while(u>mode && out(n,t,x,u)) --u;
    }
};
struct Case{
    string rank,topic; int pct,k,n,L,H;
    int h(int x)const{return 1+x+(L+x)/19;}
};
// Second numerical cross-check: time-forward recursion with exact inclusion
// boundaries. Derived from studies/ppr/intersect.cpp. No random trials.
#include <iomanip>
struct ProbRow {
 int lo=0,hi=-1,bot=0;
 vector<double> cover,last;
};
string forward(Case c, int q, const Rule& rule) {
 int H=c.H,n=c.n,k=max(0,(19*(c.L+c.H)+19)/20-c.L);
 vector<ProbRow> prev(H+2),curr(H+2);
 long double work=0,success=(k==0);
 for(int t=0;t<n;t++) {
   for(int x=max(0,H+t-n);x<=min(H,t);++x) {
     const auto &a=prev[x+1], &b=prev[x];
     auto &v=curr[x+1];
     v.lo=a.lo;v.hi=a.hi;
     rule.interval(n,t,x,v.lo,v.hi);
     v.bot=max(v.lo,c.h(x));
     int len=max(0,v.hi-v.bot+1);
     v.cover.resize(len);v.last.resize(len);
     if(!len)continue;
     const double p0=double(n-t+1-H+x)/(n-t+1),p1=double(H-x+1)/(n-t+1);
     double alive=0;
     for(int j=v.bot;j<=v.hi;++j){
        int i=j-v.bot;
        double cov=(t==0),mx=0;
        if(p0 && j>=a.bot && j<=a.hi){
          cov+=p0*a.cover[j-a.bot]; mx+=p0*a.last[j-a.bot];
        }
        if(x && j>=b.bot && j<=b.hi){
          cov+=p1*b.cover[j-b.bot]; mx+=p1*b.last[j-b.bot];
        }
        if(j==v.hi)mx=cov;
        v.cover[i]=cov; v.last[i]=mx;
        alive+=mx;
     }
     work+=alive;
     if(x+1==k)success+=((long double)alive)*(H-x)/(n-t);
   }
   prev.swap(curr);
 }
 assert(1-success>=-1.e-9 && 1-success<=0.050000001L);
 ostringstream o;
 o<<setprecision(17)<<c.rank<<" "<<c.pct<<" "<<c.topic<<" "<<q<<" "<<c.k+work<<" "<<1-success<<"\n";
 return o.str();
}
int main(){
    vector<Case> cases;Case c;int m=0;
    while(cin>>c.rank>>c.pct>>c.topic>>c.k>>c.n>>c.L>>c.H){
        assert(c.n>=1&&c.H<=c.n&&c.H>=0&&c.L>=0&&c.n<=59840 && c.H<=300 && c.L+c.H<=1000);
        cases.push_back(c); m=max(m,c.n);
    }
    Factorials F(m+1,1,1),D(m+1,99,99),B(m+1,99,1);
    stable_sort(cases.begin(),cases.end(),[](auto& a,auto& b){return 1LL*a.n*(a.H+1)*(a.H+1)>1LL*b.n*(b.H+1)*(b.H+1);});
    vector<string> results(cases.size()*2);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(results.size());++i){
       auto z=cases[i/2];results[i]=(i%2?forward(z,99,Rule{F,D,B}):forward(z,1,Rule{F,F,F}));
       #pragma omp critical
       cerr<<z.rank<<" "<<z.topic<<" "<<(i%2?99:1)<<"\n";
    }
    for(auto& s:results)cout<<s;
}
