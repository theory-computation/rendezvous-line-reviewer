// Exact comparison of the prefix vectors.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <utility>
#if defined(__AVX512F__) && !defined(SCALAR)
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error This checker requires assertions
#endif
namespace {
using Small = int32_t;
using Int = int64_t;
using Big = __int128;
using namespace std;
constexpr Int unit = 2000000000000LL;
constexpr Big gram = Big(1)<<54, terms = Big(1)<<28;
constexpr Big scale = terms*unit*unit;
constexpr Big roots = scale/gram;
constexpr Big divisor = scale/1000000000000000LL;
static_assert(roots*gram==scale && divisor*1000000000000000LL==scale);
static_assert(8500*scale < (Big(1)<<126));

struct Path {
    int length;
    int8_t hi[62],lo[62];
};
vector<Path> decode(int n, const Small *keys) {
    vector<Path> x(n);
    Int cursor=0;
    for(int i=0;i<n;i++){
        int v=keys[i],d=0;
        assert(v>=2);
        while(v>1){v/=2;++d;}
        assert(d>=1 && d<=30);
        Int first=keys[i]-(Int(1)<<d);
        assert(first<(Int(1)<<(d-1)));
        Int width=Int(1)<<(30-d);
        assert(cursor==first*width);
        cursor+=width;
        auto &w=x[i]; w.length=d;
        int y=0;
        for(int t=1;t<=61;t++){
            if(t<=d) y+=((keys[i]>>(d-t))&1) ? 1:-1;
            int delta=max(0,t-d);
            w.hi[t]=y+delta;
            w.lo[t]=y-delta;
        }
    }
    assert(cursor==Int(1)<<29);
    return x;
}
// Left word heads right after its last bit. Right word heads left.
// At contact the accumulated signed advances sum to 2.
inline int hit(const Path& left,const Path& right){
    for(int t=1;t<=61;t++) if(left.hi[t]-right.lo[t]==2) return t;
    abort();
}
inline int opposite(const Path& a,const Path& b){
    int u=1,v=1;
    while(u<=61 && a.hi[u]+b.hi[u]!=2) ++u;
    while(v<=61 && a.lo[v]+b.lo[v]!=-2) ++v;
    assert(u<=61 && v<=61);
    return u+v;
}
struct Minimum {
    Big num=scale*8500;
    int i=-1,j=-1;
    void update(Big z,int a,int b){
        if(z<num || (z==num && pair<int,int>(a,b)<pair<int,int>(i,j))){
            num=z;i=a;j=b;
        }
    }
};
inline int pos(int i){return i*(i+1)/2;}
inline Int scalar(const Small* a,const Small* b,int len){
    Int x=0;
    #pragma omp simd reduction(+:x)
    for(int c=0;c<len;c++)x+=Int(a[c])*b[c];
    return x;
}
// A rectangle uses j+1 common columns. The remaining columns are a small triangle.
constexpr int R=4, C=5;
inline void tile(const Small* T,int i,int j,Int (&z)[R][C]){
    const Small *a[R], *b[C];
    for(int r=0;r<R;r++) a[r]=T+pos(i+r);
    for(int c=0;c<C;c++) b[c]=T+pos(j+c);
    int k=0;
#if defined(__AVX512F__) && !defined(SCALAR)
    __m512i sum[R][C]{};
    for(;k+8<=j+1;k+=8){
        __m512i u[R];
        for(int r=0;r<R;r++)u[r]=_mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i*)(a[r]+k)));
        for(int c=0;c<C;c++){
            auto v=_mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i*)(b[c]+k)));
            for(int r=0;r<R;r++)sum[r][c]=_mm512_add_epi64(sum[r][c],_mm512_mul_epi32(u[r],v));
        }
    }
    for(int r=0;r<R;r++)for(int c=0;c<C;c++) z[r][c]=_mm512_reduce_add_epi64(sum[r][c]);
#else
    for(int r=0;r<R;r++)for(int c=0;c<C;c++) z[r][c]=0;
#endif
    for(int r=0;r<R;r++)for(int c=0;c<C;c++)
        for(int h=k;h<=j+c;h++) z[r][c]+=Int(a[r][h])*b[c][h];
}
struct Arc {
    int vertex;
    Int L;
    array<Int,6> q;
};
}
extern "C" void check(int n,int m,const Small *keys,const Int *fees,
                      const Int *prices,const Small *A,const Small *B,Int *result){
    assert(n>=2 && n<=16384 && m>=0 && m<=n*(n-1));
    auto x=decode(n,keys);
    vector<vector<Arc>> out(n),in(n);
    for(int l=0;l<m;l++){
        const Int* f=fees+10LL*l;
        assert(f[0]>=0 && f[0]<n && f[1]>=0 && f[1]<n && f[0]!=f[1]);
        int u=f[0],v=f[1];
        assert(f[2]>=-60 && f[2]<=60 && f[2]!=0);
        assert(x[u].length+abs(f[2])==(f[2]>0?hit(x[u],x[v]):hit(x[v],x[u])));
        assert(0<=f[3] && f[3]<=unit);
        Big norm=0;
        Arc arc{v,f[3],{}};
        for(int t=0;t<6;t++){
            Int b=f[t+4];
            assert(b>=-2*unit && b<=2*unit);
            norm+=Big(b)*b; arc.q[t]=b;
        }
        assert(norm<=Big(4)*unit*unit);
        out[u].push_back(arc);
        arc.vertex=u;
        in[v].push_back(arc);
    }
    vector<int> seen(n,-1);
    for(int i=0;i<n;i++){
        assert(in[i].size()<=2048);
        assert(prices[i]>=0 && prices[i]<=5*(unit/2));
        for(auto& a:out[i]){
            assert(seen[a.vertex]!=i);
            seen[a.vertex]=i;
        }
        for(auto T:{A,B}){
            Big norm=0;
            for(int k=pos(i);k<pos(i+1);k++)norm+=Big(T[k])*T[k];
            assert(norm<=64*gram);
        }
    }
    constexpr int block=16;
    vector<array<Minimum,3>> all((n+block-1)/block);
    vector<Int> count(all.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int h=0;h<n;h+=block){
        int end=min(n,h+block);
        auto &best=all[h/block];
        Int hits=0;
        vector<Big> work((end-h)*end);
        for(int i=h;i<end;i++){
            auto row=work.data()+(i-h)*end;
            for(auto& a:out[i]) if(a.vertex<=i) row[a.vertex]+=Big(a.L)*unit;
            for(auto& a:in[i]){
                if(a.vertex<=i) row[a.vertex]+=Big(a.L)*unit;
                for(auto& b:out[a.vertex]) if(b.vertex<=i){
                    Big ab=0;
                    for(int t=0;t<6;t++)ab+=Big(a.q[t])*b.q[t];
                    row[b.vertex]-=ab;
                }
            }
        }
        auto inspect=[&](int i,int j,Int u,Int v){
            Big y=work[(i-h)*end+j]*terms;
            y+=i==j?x[i].length*scale+2*Big(prices[i])*unit*terms:
                    (hit(x[i],x[j])+hit(x[j],x[i]))*(scale/2);
            best[i==j?0:1].update(y-Big(u+v)*roots,i,j);
            best[2].update(opposite(x[i],x[j])*(scale/2)-Big(u-v)*roots,i,j);
            ++hits;
        };
        for(int i=h;i<end;i+=R){
            int j=0;
            if(i+R<=end)for(;j+C<=i;j+=C){
                Int a[R][C],b[R][C];
                tile(A,i,j,a);tile(B,i,j,b);
                for(int r=0;r<R;r++)for(int c=0;c<C;c++)
                    inspect(i+r,j+c,a[r][c],b[r][c]);
            }
            for(int p=i;p<min(i+R,end);p++)for(int q=j;q<=p;q++)
                inspect(p,q,scalar(A+pos(p),A+pos(q),q+1),scalar(B+pos(p),B+pos(q),q+1));
        }
        assert(hits==pos(end)-pos(h));
        count[h/block]=hits;
    }
    Int total=0;
    for(auto v:count)total+=v;
    assert(total==pos(n));
    for(int c=0;c<3;c++){
        Minimum b;
        for(auto &row:all)if(row[c].i>=0)b.update(row[c].num,row[c].i,row[c].j);
        assert(b.i>=0);
        assert(b.num >= Big(38282166069546521LL)*(scale/(Big(1)<<53)));
        result[3*c]=Int(b.num/divisor-(b.num%divisor<0));
        result[3*c+1]=b.i;result[3*c+2]=b.j;
    }
}
