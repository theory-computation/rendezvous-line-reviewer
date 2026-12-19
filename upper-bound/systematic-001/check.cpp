// Exact signed first contacts, renewal and fixed closure replay.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
using I = __int128_t;
string dec(I x){assert(x>=0);return (x<10?"":dec(x/10))+char('0'+x%10);}

struct Word { U hi,lo; };
struct Mass { U a,b; };
struct Branch { int lo,left,right; uint32_t packed; };
vector<Word> words;
vector<Mass> mass;
vector<Branch> branches;
vector<uint8_t> expiry,last;
int d,n;
U hits=0, late=0;
I area[2]={}, survive[2]={}, extra[2]={}, diag[2]={}, paid[2]={};

int bit(int i,int t){
    return (t<64 ? words[i].hi>>(63-t) : words[i].lo>>(127-t))&1;
}
Branch node(int i){
    return i<n ? Branch{i,-1,-1,64u+unsigned(d)} : branches[i-n];
}
int build(int lo,int hi){
    if(lo+1==hi) return lo;
    int t=__builtin_clzll(words[lo].hi^words[hi-1].hi);
    assert(0<t && t<d);
    int j=partition_point(words.begin()+lo,words.begin()+hi,
             [t](Word w){return !(w.hi>>(63-t)&1);})-words.begin();
    assert(lo<j && j<hi);
    int x=build(lo,j), y=build(j,hi);
    branches.push_back({lo,x,y,(uint32_t(hi-lo)<<6)|unsigned(t)});
    mass.push_back({mass[x].a+mass[y].a,mass[x].b+mass[y].b});
    return int(mass.size())-1;
}

// Each pending order has a lower bound on its earliest current completion.
// Store just the lexicographically first order under reflected exchange.
deque<U> pending[128];
void enqueue(int t,int l,int j,int gap){
    assert(d<t && t<=2*d+3 && 0<gap && gap<64);
    pending[t].push_back((U(l)<<32)|(U(j)<<6)|U(gap));
}
U replay(){
    vector<uint8_t> len(n,d);
    auto extend=[&](int i,int t,int b){
        assert(t<=expiry[i]);
        while(len[i]<t){
            assert(bit(i,len[i])==b);
            ++len[i];
        }
    };
    U choices=0;
    for(int tick=d+1;tick<=2*d+3;++tick){
        auto &q=pending[tick];
        vector<U> batch(q.begin(),q.end());
        deque<U>().swap(q);
        sort(batch.begin(),batch.end());
        for(U e:batch){
            int l=e>>32,j=uint32_t(e)>>6, flip=l>=n;
            int i=flip?2*n-1-l:l;
            int a=len[i],b=len[j],g=e&63,t=d;
            while(t<max(a,b) && g){
                g+=(t<a ? bit(i,t)^flip : 0)-(t<b ? bit(j,t) : 1);
                ++t;
            }
            t+=g;
            assert(t>=tick);
            if(t<=min(a,b)) continue;
            if(t>tick){enqueue(t,l,j,e&63);continue;}
            extend(i,t,flip);
            if(i!=j) extend(j,t,1);
            ++choices;
        }
    }
    assert(len==expiry);
    return choices;
}

// All orders in the rectangle share the steps through stop.
// area accumulates S(t) for t<d. The two initial ticks are set in main.
void walk(int i,int j,int t,int gap,int flip){
    auto x=node(i),y=node(j);
    int stop=min(x.packed&63,y.packed&63),m=2-flip,start=t;
    U a=words[x.lo].hi,b=words[y.lo].hi;
    while(t<stop && gap){
        gap+=(int((a>>(63-t))&1)^flip)-int((b>>(63-t))&1);
        ++t;
    }
    I q[]={I(m)*mass[i].a*mass[j].a,I(m)*mass[i].b*mass[j].b};
    int intervals=t-start-int(!gap || t==d);
    assert(intervals>=0);
    for(int r=0;r<2;r++) area[r]+=intervals*q[r];
    if(!gap){
        hits+=U(m)*(x.packed>>6)*(y.packed>>6);
        for(int r=0;r<2;r++) paid[r]+=q[r];
        return;
    }
    if(t<d){
        if(t==int(x.packed&63) && t==int(y.packed&63)){
            for(int h:{x.left,x.right}) for(int l:{y.left,y.right}) walk(h,l,t,gap,flip);
        }else if(t==int(x.packed&63)){
            walk(x.left,j,t,gap,flip); walk(x.right,j,t,gap,flip);
        }else{
            walk(i,y.left,t,gap,flip); walk(i,y.right,t,gap,flip);
        }
        return;
    }
    assert(i<n && j<n);
    for(int r=0;r<2;r++) survive[r]+=q[r];
    if(i==j && !flip){
        for(int r=0;r<2;r++){diag[r]+=q[r]; extra[r]+=q[r]*(expiry[i]-d);}
        return;
    }
    if(!flip || i>=j) enqueue(d+gap,flip?2*n-1-i:i,j,gap);
    while(gap && t<min(expiry[i],expiry[j])){
        gap+=(bit(i,t)^flip)-bit(j,t);
        ++t;
    }
    assert(!gap);
    late+=m; hits+=m;
    last[i]=max(int(last[i]),t); last[j]=max(int(last[j]),t);
    for(int r=0;r<2;r++){paid[r]+=q[r]; extra[r]+=q[r]*(t-d);}
}

int main(int argc,char**argv){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    assert(argc==3);
    d=stoi(argv[1]); n=stoi(argv[2]);
    assert(8<=d && d<=47 && 1<=n && n<(1<<26));
    bool wide=d>=46;
    words.reserve(n); expiry.reserve(n); last.assign(n,d);
    mass.reserve(2*n); branches.reserve(n);
    vector<unsigned char> in(size_t(n)*(wide?32:24));
    cin.read((char*)in.data(),in.size()); assert(cin && cin.peek()==EOF);
    U prevhi=0,prevlo=0,N=0,N2=0;
    I squares[2]={};
    int k=0,minlen=128,maxlen=0;
    for(int i=0;i<n;++i){
        auto column=[&](int p){
            U v=0;
            for(int z=0;z<8;z++) v|=U(in[size_t(p+z)*n+i])<<(8*z);
            return v;
        };
        U hi=column(0)^prevhi,lo=wide?(column(8)^prevlo):0;
        U a=column(wide?16:8),b=column(wide?24:16);
        assert(hi||lo);
        int h=lo?127-__builtin_ctzll(lo):63-__builtin_ctzll(hi);
        assert(d<=h && h<=2*d+3 && !(hi>>63));
        assert(!i || (prevhi>>(64-d))<(hi>>(64-d)));
        assert(a && a<=(U(1)<<48)-N && b<=(U(1)<<48)-N2);
        N+=a; N2+=b; k+=b>0; prevhi=hi; prevlo=lo;
        squares[0]+=2*I(a)*a; squares[1]+=2*I(b)*b;
        maxlen=max(h,maxlen); minlen=min(h,minlen);
        words.push_back({hi,lo}); expiry.push_back(h); mass.push_back({a,b});
    }
    vector<unsigned char>().swap(in);
    assert(k>0);
    int root=build(0,n);
    assert(mass[root].a==N && mass[root].b==N2);
    I D[]={4*I(N)*N,4*I(N2)*N2};
    for(int r=0;r<2;r++){paid[r]=D[r]/4;area[r]=D[r]*7/4;}
    hits=U(n)*n;
    walk(root,root,1,1,0); walk(root,root,1,2,1);
    assert(last==expiry && hits==U(2*n)*(2*n-1));
    vector<Mass>().swap(mass); vector<Branch>().swap(branches);
    U choices=replay();
    cout<<n<<" "<<k<<" "<<minlen<<" "<<maxlen<<" "<<hits<<" "<<late;
    for(int r=0;r<2;r++){
        assert(diag[r]==squares[r] && paid[r]>0 && paid[r]+diag[r]==D[r]);
        for(I v:{D[r],diag[r],area[r]+(d+3)*survive[r],area[r]+extra[r],paid[r],survive[r]})
            cout<<" "<<dec(v);
    }
    cout<<" "<<choices<<"\n";
    cout.flush(); assert(cout.good());
}
