// Exact verification of the two finite hitting families. Run sh check.sh.
// Gaps are half-gaps. A state is oriented as in its own lower triangle.
// A reflected transition swaps the endpoints and complements future bits.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Enable assertions."
#endif
using namespace std;
using Z=mpz_class;
using U=unsigned long;
using V=vector<int>;
static_assert(ULONG_MAX >= 0xffffffffffffffffULL && INT_MAX >= 2147483647);
constexpr int bits=30;
constexpr U unit=1UL<<bits; // A product of two counts is at most 2^60.
U read_count(istream& in){
 long a;
 in>>a;
 assert(in && a>=0 && U(a)<=unit);
 return U(a);
}
struct Step{int group,pos;U f;};
struct Arc{int i,j,g,closing; vector<Step> step;};
struct Group{int next,flip;V id;};
struct State{
 int n,span=0;
 string relation,mask;
 vector<U> zero;
 vector<Group> child;
 vector<Arc> arc;
 V where,ends;
 int gap(int i,int j)const{
  if(i==j)return 1;
  if(i<j)return 0;
  return relation[i*(i-1)/2+j]-'0';
 }
 U count(int k)const{return k%2?unit-zero[k/2]:zero[k/2];}
 bool allowed(int k)const{return (mask[k/2]-'0')&(1<<(k%2));}
 void init(istream& f){
  int h;
  f>>n>>relation>>mask>>h;
  assert(f&&n>=2&&n<=62&&relation.size()==size_t(n*(n-1)/2)&&mask.size()==size_t(n)&&h>0&&h<=2*n);
  assert(relation.find_first_not_of("0123456789")==string::npos);
  assert(mask.find_first_not_of("123")==string::npos);
  zero.resize(n);
  for(int i=0;i<n;i++){
   zero[i]=read_count(f);
   if(!allowed(2*i))assert(!zero[i]);
   if(!allowed(2*i+1))assert(zero[i]==unit);
  }
  child.resize(h);
  for(auto&c:child){
   int k;f>>c.next>>c.flip>>k;
   assert(f&&(c.flip==0||c.flip==1)&&k>0&&k<=n*2);
   c.id.resize(k);for(int &u:c.id){f>>u;assert(f&&0<=u&&u<n*2);}
  }
  // Process active ordered tests by earliest completion, then by (i,j).
  V ones(n),zeros(n);vector<string> word(n);
  where.assign(n*n,-1);ends.assign(n,0);
  vector<array<int,3>> e;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(int g=gap(i,j))e.push_back({i,j,g});
  while(!e.empty()){
   int best=100000000,k=-1;
   for(int t=0;t<int(e.size());t++){auto [i,j,g]=e[t];int v=ones[i]+zeros[j]+g;if(v<best)best=v,k=t;}
   assert(k>=0);
   auto [i,j,g]=e[k];e.erase(e.begin()+k);
   while(int(word[i].size())<best)word[i]+='0',zeros[i]++;
   while(int(word[j].size())<best)word[j]+='1',ones[j]++;
  }
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(int g=gap(i,j)){
   int t=0,d=g;
   while(d&&t<int(min(word[i].size(),word[j].size()))){d+=word[i][t]-word[j][t];t++;}
   assert(!d);
   ends[i]=max(ends[i],t);ends[j]=max(ends[j],t);
   where[i*n+j]=int(arc.size());arc.push_back({i,j,g,t,{}});
  }
  for(int i=0;i<n;i++){
   assert(ends[i]>0);span=max(span,ends[i]);
   where[i*n+i]=int(arc.size());arc.push_back({i,i,1,ends[i],{}});
  }
 }
};
vector<State> states;
void audit(State& s){
 int n=s.n;
 V group(2*n,-1),pos(2*n,-1),cc(2*n);
 iota(cc.begin(),cc.end(),0);
 auto root=[&](int i){while(cc[i]!=i)i=cc[i]=cc[cc[i]];return i;};
 // Check connectivity, including the initial component.
 for(auto &e:s.arc)cc[root(e.i)]=root(e.j);
 for(int i=1;i<n;i++)assert(root(i)==root(0));
 iota(cc.begin(),cc.end(),0);
 for(int j=0;j<int(s.child.size());j++){
  const Group& c=s.child[j];
  assert(c.next>=-1&&c.next<int(states.size()));
  assert(int(c.id.size())==(c.next<0?1:states[c.next].n));
  for(int k=0;k<int(c.id.size());k++){
   int u=c.id[k];assert(group[u]==-1&&s.allowed(u));group[u]=j;pos[u]=k;
  }
 }
 for(int u=0;u<2*n;u++)assert((group[u]>=0)==s.allowed(u));
 // Reconstruct the full child relation, including absent and immediate-hit orders.
 for(int u=0;u<2*n;u++)if(s.allowed(u))
  for(int v=0;v<2*n;v++)if(s.allowed(v)){
   int g=s.gap(u/2,v/2),h=g?g+u%2-v%2:0;
   int k=group[u];auto &c=s.child[k];
   if(group[v]!=k){assert(!h);continue;}
   int i=pos[u],j=pos[v];if(c.flip)swap(i,j);
   // One position per distinct extension. A singleton can only carry equality.
   assert((i==j)==(u==v));
   assert((c.next<0?1:states[c.next].gap(i,j))==h);
   if(!h)continue;
   cc[root(u)]=root(v);
   U f=s.count(u)*s.count(v);if(!f)continue;
   int dest=c.next<0?0:states[c.next].where[i*states[c.next].n+j];
   assert(dest>=0);
   s.arc[s.where[(u/2)*n+v/2]].step.push_back({c.next,dest,f});
  }
 for(auto &c:s.child)for(int u:c.id)assert(root(u)==root(c.id[0]));
}
struct Flow{
 vector<Z> value,ways;
 void ensure(int k){if(value.empty()){value.resize(states[k].arc.size());ways.resize(states[k].n);}}
};
string digits(Z p,Z q,int n){
 string a=Z(p/q).get_str()+".";
 for(int i=0;i<n;i++){p=(p%q)*10;a+=Z(p/q).get_str();}
 return a;
}
int main(int argc,char**argv){
 assert(argc==5 && (string(argv[3])=="45" || string(argv[3])=="80") && string(argv[4])=="30");
 const int H=stoi(argv[3]);
 ifstream f(argv[1]),r(argv[2]);assert(f&&r);
 int N;f>>N;assert(f&&N==16896);
 vector<string> roots;string a;
 while(r>>a){assert(a.size()==10&&a[0]=='0'&&a.find_first_not_of("01")==string::npos);
  assert(roots.empty()||roots.back()<a);roots.push_back(a);}
 assert(r.eof()&&!r.bad()&&roots.size()==39);
 int n=int(roots.size());
 vector<U> x(n);U total=0;
 for(auto &w:x){w=read_count(f);assert(w>0);total+=w;}
 assert(total==unit);
 states.resize(N);for(auto &s:states)s.init(f);
 assert(!(f>>a)&&f.eof()&&!f.bad());for(auto &s:states)audit(s);
 auto&s=states[0];assert(s.n==n);
 // Each of the four signed orders is charged literally through ten.
 vector<Flow> v(N);v[0].ensure(0);
 Z T=0,E=0,K=0,D=Z(unit)*unit;
 for(int i=0;i<n;i++){
  v[0].ways[i]=(x[i]>0);
  for(int j=0;j<n;j++){
   Z prod=Z(x[i])*x[j];
   for(int b=0;b<2;b++)for(int c=0;c<2;c++){
    int g=1,t=0;
    while(g&&t<10){g+=((roots[i][t]-'0')^b)-((roots[j][t]-'0')^c);t++;}
    T+=prod*t;
    assert(g==(b!=c?0:b?s.gap(j,i):s.gap(i,j)));
    if(g&&!b&&!c)v[0].value[s.where[i*n+j]]=prod;
   }
  }
 }
 int shortest=100000000,longest=0;
 auto expiry=[&](int t){shortest=min(shortest,t);longest=max(longest,t);};
 // value[e] sums the product of the two path numerators over all occurrences.
 // Reflected copies give the same summed cost by exchanging the two orders.
 for(int d=0;d<=H;d++){
  vector<Flow> next(N);Z tick=0;
  if(d<H){E<<=2*bits;D<<=2*bits;}
  for(int k=0;k<N;k++)if(!v[k].value.empty()){
   auto &st=states[k];auto &F=v[k];
   for(int i=0;i<int(st.arc.size());i++){
    const Z& u=F.value[i];if(!u)continue;
    const auto &e=st.arc[i];
    if(d==H){tick+=u*e.closing;if(e.i==e.j)E+=u;}
    else{
     tick+=u;
     for(auto z:e.step){
      if(z.group<0)mpz_addmul_ui(E.get_mpz_t(),u.get_mpz_t(),z.f);
      else{
       auto &out=next[z.group];out.ensure(z.group);
       mpz_addmul_ui(out.value[z.pos].get_mpz_t(),u.get_mpz_t(),z.f);
      }
     }
    }
   }
   if(d==H){
    for(int i=0;i<st.n;i++)if(F.ways[i]){K+=F.ways[i];expiry(10+d+st.ends[i]);}
   }else for(auto& c:st.child)for(int i=0;i<int(c.id.size());i++){
    int id=c.id[i];if(!st.count(id)||!F.ways[id/2])continue;
    if(c.next<0){K+=F.ways[id/2];expiry(10+d+1);}
    else{auto &out=next[c.next];out.ensure(c.next);out.ways[i]+=F.ways[id/2];}
   }
   F=Flow{};
  }
  T+=2*tick;
  if(d<H){T<<=2*bits;v.swap(next);}
 }
 assert(E>0&&E<=D&&K>0);
 // T is the clock numerator. E so far counts only the unreflected copy.
 const Z W=4*D, equal=2*E, den=W-equal;
 assert(W==(Z(4)<<(60*(H+1))) && 0<=equal && equal<W && T>0);
 mpq_class mean(T,den);mean.canonicalize();
 assert(mean.get_num()*den==T*mean.get_den() && mean.get_den()>0);
 assert(gcd(mean.get_num(),mean.get_den())==1);
 assert(shortest==21);
 if(H==45){
  assert(K==1024795966 && longest==62);
  assert(100000000*T < 425067050*den);
 }else{
  assert(K==Z("602274180670168") && longest==97);
  assert(Z("1000000000000000")*T < Z("4250670496292353")*den);
  assert(digits(T,den,32)=="4.25067049629235268475601076962063");
 }
 cout<<"states "<<N<<"\nextra_steps "<<H<<"\nbits "<<bits
     <<"\ncanonical_support "<<K<<"\nshortest "<<shortest<<"\nlongest "<<longest
     <<"\nclock_numerator "<<T<<"\nequality_numerator "<<equal<<"\ncommon_denominator "<<W
     <<"\nR "<<mean<<"\ntruncated "<<digits(T,den,65)<<"\n";
 return cout.flush()?0:1;
}
