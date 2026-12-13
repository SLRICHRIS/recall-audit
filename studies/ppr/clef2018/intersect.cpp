// Exact PPR first-passage counts on fixed rankings. No random draws.
// g++ -std=c++17 -O3 -fopenmp intersect.cpp -lgmpxx -lgmp -o intersect
// Read one case per line: rank depth topic first_pass n L H. All integers.
// Output: row identifiers, q, denominator, then (draw sum, unsafe count)
// for latest, running upper and full intersection, respectively.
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
struct Counts {
    Z draws=0,success=0;
};
struct Row {
    int l=0,u=-1,bot=0,top=-1;
    vector<Z> cover,maximum,upper;
    Z latest[4]; // at most four rankings sharing a topic and depth
};
struct Answer{
    Case c;
    int needed;
    Z ways,w;
    array<Counts,3> sums;
    Answer(Case row): c(row), needed(max(0,(19*(c.L+c.H)+19)/20-c.L)),
       ways(choose(c.n,c.H)),w(ways) {
        if(!needed)for(auto& s:sums)s.success=ways;
    }
    void add(int t,int x,const Z& now,const Z& up,const Z& all){
        const int left=c.n-t,b=c.H-x;
        if(b<0||left<b)return;
        // w counts suffixes for this cell. The next match would make
        // the target safe exactly at x+1=needed.
        assert(0<=all && all<=up && up<=now);
        const Z* count[]={&now,&up,&all};
        Z hit;
        if(x+1==needed)hit=w*b/left;
        for(int i=0;i<3;i++){
            sums[i].draws+=(*count[i])*w;
            if(x+1==needed)sums[i].success+=(*count[i])*hit;
        }
    }
};
void combine(Z &dst, const vector<Z>& a,int ai,const vector<Z>& b,int bi) {
    // ai,bi negative signify absent parents
    if(ai>=0){
        if(bi>=0)dst=a[ai]+b[bi];else dst=a[ai];
    }else if(bi>=0)dst=b[bi];else dst=0;
}
string solve(vector<Case> cases,int q,const Rule &rule) {
    int n=cases[0].n,H=0,hmax=0;
    sort(cases.begin(),cases.end(),[](auto&a,auto&b){return a.L>b.L;});
    vector<Answer> answers;
    for(auto c:cases){
        H=max(H,c.H); hmax=max(hmax,c.h(c.H));
        answers.emplace_back(c);
    }
    assert(cases.size()<=4);
    vector<Row> old(H+2),next(H+2);
    // Only process cells reachable by at least one archived true count.
    // Prefix feasibility for the particular case is checked separately.
    for(int t=0;t<n;t++) {
        for(int x=0;x<=min(t,H);x++){
            const auto& a=old[x+1];const auto& b=old[x];
            Row& v=next[x+1];
            v.l=a.l;v.u=a.u;rule.interval(n,t,x,v.l,v.u);
            int hmin=cases.back().h(x);
            v.bot=max(v.l,hmin);v.top=min(v.u,hmax);
            // cover[j]: prefixes whose intersection contains j.
            // maximum[j]: prefixes whose nonempty intersection ends at j.
            // upper[j]: prefixes with every one-step upper bound >= j.
            int length=max(0,v.u-v.bot+1);
            if(int(v.cover.size())<length){v.cover.resize(length);v.maximum.resize(length);}
            if(int(v.upper.size())<=v.top)v.upper.resize(v.top+1);
            for(int j=hmin;j<=v.top;j++){
                if(!t)v.upper[j]=1;
                else combine(v.upper[j],a.upper,j<=a.top?j:-1,b.upper,j<=b.top?j:-1);
            }
            // h(x) cannot decrease. Below hmin no path can matter again.
            // Since labels are binary, all prefixes have two possible parents.
            Z total=0;
            size_t r=0;
            auto emit=[&](int j){
                while(r<cases.size() && cases[r].h(x)>=j){
                    int h=cases[r].h(x);
                    if(!t)v.latest[r]=(h<=n);
                    else if(h<=v.u)v.latest[r]=a.latest[r]+b.latest[r];
                    else v.latest[r]=0;
                    auto& ans=answers[r];
                    if(x<=ans.c.H && n-t>=ans.c.H-x){
                        const int vleft=n-t, k=ans.c.H-x;
                        if(k==vleft)ans.w=1;
                        else if(!x)ans.w=choose(vleft,k);
                        else ans.w=ans.w*(k+1)/(vleft-k);
                        ans.add(t,x,v.latest[r],h<=v.top?v.upper[h]:Z(0),total);
                    }
                    ++r;
                }
            };
            emit(v.u+1);
            for(int j=v.u;j>=v.bot;--j){
                int i=j-v.bot;
                int ai=j>=a.bot && j<=a.u?j-a.bot:-1;
                int bi=j>=b.bot && j<=b.u?j-b.bot:-1;
                if(!t)v.cover[i]=1;
                else combine(v.cover[i],a.cover,ai,b.cover,bi);
                if(j==v.u)v.maximum[i]=v.cover[i];
                else combine(v.maximum[i],a.maximum,ai,b.maximum,bi);
                total+=v.maximum[i];
                if(j<=hmax)emit(j);
            }
            emit(0);
        }
        old.swap(next);
    }
    ostringstream stream;
    for(auto& a:answers){
        auto c=a.c;
        stream<<c.rank<<" "<<c.pct<<" "<<c.topic<<" "<<q<<" "<<a.ways;
        for(auto& v:a.sums){
            assert(v.success<=a.ways && 20*v.success>=19*a.ways);
            stream<<" "<<v.draws<<" "<<(a.ways-v.success);
        }
        stream<<"\n";
    }
    return stream.str();
}
int main(){
    map<pair<int,string>,vector<Case>> groups;Case c;int m=0;
    while(cin>>c.rank>>c.pct>>c.topic>>c.k>>c.n>>c.L>>c.H){
        assert(c.n>=1&&c.H<=c.n&&c.H>=0&&c.L>=0&&c.n<=59840 && c.H<=300 && c.L+c.H<=1000);
        groups[{c.n,c.topic}].push_back(c);
        m=max(m,c.n);
    }
    Factorials F(m+1,1,1),D(m+1,99,99),B(m+1,99,1);
    vector<vector<Case>> tasks;
    for(auto& row:groups)for(int i=0;i<2;i++)tasks.push_back(row.second);
    // Give large topics first access to the worker threads.
    auto scale=[](const vector<Case>& a){int h=0;for(auto c:a)h=max(h,c.H);return 1LL*(1+h)*(1+h)*a[0].n;};
    stable_sort(tasks.begin(),tasks.end(),[&](auto& a,auto& b){return scale(a)>scale(b);});
    vector<string> results(tasks.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(tasks.size());i++){
        if(i%2)results[i]=solve(tasks[i],99,Rule{F,D,B});
        else results[i]=solve(tasks[i],1,Rule{F,F,F});
        #pragma omp critical
        cerr<<"Checked "<<tasks[i][0].topic<<" n="<<tasks[i][0].n<<" q="<<(i%2?99:1)<<"\n";
    }
    for(auto& s:results)cout<<s;
}
