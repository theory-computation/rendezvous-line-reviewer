// Exact verification of the two hitting families in Section 3.3.
#include <algorithm>
#include <array>
#include <deque>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Z = mpz_class;
using U = unsigned long;
static_assert(sizeof(U) >= 8);
constexpr U B = 1UL << 30;
constexpr int meeting = -2, singleton = -1;
#define CHECK(test) do { if (!(test)) throw runtime_error( \
    string("line ") + to_string(__LINE__) + ": " + #test); } while (false)

void addmul(Z& sum, const Z& x, U c) {
    mpz_addmul_ui(sum.get_mpz_t(), x.get_mpz_t(), c);
}

struct Family {
    string name;
    int cut, horizon, layers, initial, complete, maxLength;
    U total, support;
    string bound;
};
const Family crown{"Crown",38,108,1,1623843,2928,115,
    1152934471212224820UL,570645792473378076UL,"4.25066844159893079283"};
const Family c7{"C7",36,55,7,760002,623,62,
    1152921504606846976UL,170468081UL,"4.25066844999969857365"};

struct Child {
    int group = -1, rule = -1, index = -1, flip = 0, row = -1;
};
struct Row {
    int rule, index;
    array<unsigned,7> zero{};
    Child child[2];
    string tail;
    U weight(int bit, int layer) const {
        return bit ? B - zero[layer] : zero[layer];
    }
};
struct Order {
    int left, right, delay = 0;
    int next[4] = {meeting,meeting,meeting,meeting};
};
struct Rule {
    int n = 0, start = 0;
    string triangle;
    vector<int> orders;
    int gap(int i, int j) const {
        return i == j ? 1 : i < j ? 0 : triangle[i*(i-1)/2+j]-'0';
    }
    int order(int i, int j) const { return orders[i*n+j]; }
};
struct Head {
    string word;
    U count;
    int row = -1, flip = 0, horizon = 0, next = -1;
};
struct Node {
    U count = 0;
    int child[2] = {-1,-1}, head = -1;
};
struct Entry { int order; U a,b; };

struct Verifier {
    Family f;
    int m;
    vector<Rule> rules;
    vector<Row> rows;
    vector<Order> orders;
    vector<Node> trie;
    vector<Head> heads;
    vector<deque<Entry>> entries;
    vector<vector<pair<int,U>>> starts;
    map<int,Z> lengths;
    Z D, W, earlyTime, earlyHit, earlyEqual, time, hit, equal;
    Z mass, collision;
    U live = 0, recursive = 0, outside = 0, mixed = 0, complete = 0;
    int lastMixed = 0, lastOutside = 0, shared = 0;

    explicit Verifier(const Family& law) : f(law), m(f.horizon-f.cut),
        entries(m+1), starts(m+1) {
        D = (2*Z(f.total)) << (30*m);
        W = D*D;
    }
    int layer(int h) const { return h < f.layers ? h : 0; }

    // Greedy closure in the rule's own coordinates. All slots participate.
    void closure(Rule& r) {
        int n = r.n, a = r.start;
        vector<int> ones(n), zeros(n), keep(n);
        vector<pair<int,int>> pending;
        vector<bool> seen(n);
        seen[0] = true;
        r.orders.assign(n*n,-1);
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) if (r.gap(i,j)) {
            r.orders[i*n+j] = (int)orders.size();
            orders.push_back({a+i,a+j});
            if (i != j) pending.emplace_back(i,j);
        }
        // Each rule represents one connected component.
        for (int t=1; t<n; ++t)
            for (auto [i,j] : pending) if (seen[i] || seen[j]) seen[i]=seen[j]=true;
        CHECK(find(seen.begin(),seen.end(),false)==seen.end());
        while (!pending.empty()) {
            auto key = [&](pair<int,int> p) {
                auto [i,j] = p;
                return make_tuple(r.gap(i,j)+ones[i]+zeros[j],i,j);
            };
            auto best = min_element(pending.begin(),pending.end(),
                [&](auto x, auto y) { return key(x)<key(y); });
            auto [t,i,j] = key(*best);
            pending.erase(best);
            string &x = rows[a+i].tail, &y = rows[a+j].tail;
            while ((int)x.size()<t) { x+='0'; ++zeros[i]; }
            while ((int)y.size()<t) { y+='1'; ++ones[j]; }
        }
        for (int i=0; i<n; ++i) for (int j=0; j<i; ++j) if (r.gap(i,j)) {
            int g = r.gap(i,j), t = 0;
            const string &x = rows[a+i].tail, &y = rows[a+j].tail;
            while (g>0) {
                CHECK(t<(int)x.size() && t<(int)y.size());
                g += x[t]-y[t];
                ++t;
            }
            keep[i]=max(keep[i],t);
            keep[j]=max(keep[j],t);
            orders[r.order(i,j)].delay=t;
        }
        for (int i=0; i<n; ++i) {
            CHECK(keep[i]>0);
            rows[a+i].tail.resize(keep[i]);
            orders[r.order(i,i)].delay=keep[i];
        }
    }

    void dictionary(istream& in) {
        int count;
        CHECK(in>>count && count>0 && count<=100000);
        for (int k=0; k<count; ++k) {
            int id, n, blocks;
            string gaps, mask;
            CHECK(in>>id>>n>>gaps>>mask>>blocks);
            CHECK(id>=0 && id<100000 && n>=2 && n<=64 && blocks>=1 && blocks<=2*n);
            CHECK((int)gaps.size()==n*(n-1)/2 && gaps.find_first_not_of("0123456789")==string::npos);
            CHECK((int)mask.size()==n && mask.find_first_not_of("123")==string::npos);
            if (id>=(int)rules.size()) rules.resize(id+1);
            Rule& r=rules[id];
            CHECK(!r.n);
            r.n=n; r.triangle=gaps; r.start=(int)rows.size();
            for (int i=0; i<n; ++i) {
                rows.emplace_back();
                rows.back().rule=id; rows.back().index=i;
            }
            for (int l=0; l<f.layers; ++l) for (int i=0; i<n; ++i) {
                U w;
                CHECK(in>>w && w<=B);
                rows[r.start+i].zero[l]=(unsigned)w;
            }
            for (int t=0; t<blocks; ++t) {
                int dest, flip, size;
                CHECK(in>>dest>>flip>>size && dest>=-1 && dest<100000);
                CHECK((flip==0 || flip==1) && size>=1 && size<=2*n);
                CHECK((size==1)==(dest==-1));
                for (int j=0; j<size; ++j) {
                    int pos;
                    CHECK(in>>pos && pos>=0 && pos<2*n);
                    Child& c=rows[r.start+pos/2].child[pos%2];
                    CHECK(c.group==-1);
                    c={t,dest,j,flip,-1};
                }
            }
            for (int i=0; i<n; ++i) for (int b=0; b<2; ++b) {
                Row& v=rows[r.start+i];
                bool allowed=(mask[i]-'0') & (1<<b);
                CHECK(allowed==(v.child[b].group>=0));
                for (int l=0; l<f.layers; ++l)
                    CHECK(allowed || v.weight(b,l)==0);
            }
            closure(r);
        }
        in>>ws;
        CHECK(in.eof());
        for (const Rule& r : rules) if (r.n) transitions(r);
        cerr << f.name << " rules=" << count << " rows=" << rows.size() << endl;
    }

    // Test all ordered child slots, even those of weight zero. A resolved
    // order stays resolved. A reflected destination exchanges the two roles.
    void transitions(const Rule& r) {
        int a=r.start;
        vector<int> size(2*r.n);
        for (int i=0; i<r.n; ++i) for (auto& c : rows[a+i].child)
            if (c.group>=0) ++size[c.group];
        for (int i=0; i<r.n; ++i) for (auto& c : rows[a+i].child)
            if (c.rule>=0) {
                CHECK(c.rule<(int)rules.size() && rules[c.rule].n==size[c.group]);
                c.row=rules[c.rule].start+c.index;
            }
        for (int x=0; x<2*r.n; ++x) for (int y=0; y<2*r.n; ++y) {
            const Child &s=rows[a+x/2].child[x%2], &t=rows[a+y/2].child[y%2];
            if (s.group<0 || t.group<0) continue;
            int g=r.gap(x/2,y/2);
            int next=g ? g+x%2-y%2 : 0;
            if (s.group!=t.group) { CHECK(next==0); continue; }
            int dest=singleton;
            if (s.rule==-1) {
                CHECK(x==y && next==1);
            } else {
                int i=s.index, j=t.index;
                if (s.flip) swap(i,j);
                const Rule& z=rules[s.rule];
                CHECK(z.gap(i,j)==next && ((x==y)==(i==j)));
                if (!next) continue;
                dest=z.order(i,j);
                CHECK(dest>=0);
            }
            CHECK(g>0);
            orders[r.order(x/2,y/2)].next[2*(x%2)+y%2]=dest;
        }
    }

    // Trie of the actual initial words, stopping at the recursive cut.
    // A complete word may share all cut bits with a recursive one.
    void initial(istream& in) {
        trie.reserve(6*f.initial);
        trie.emplace_back();
        heads.reserve(f.initial);
        int number=0;
        string line;
        while (getline(in,line)) {
            istringstream s(line);
            Head u;
            CHECK(s>>u.word>>u.count && u.count>0 && u.count<=f.total);
            CHECK(u.word[0]=='0' && u.word.find_first_not_of("01")==string::npos);
            int len=(int)u.word.size();
            CHECK(len<=f.maxLength && (int)heads.size()<f.initial);
            s>>ws;
            if (s.eof()) {
                ++number;
                ++lengths[len];
                mass+=Z(u.count)<<(30*m);
                collision+=(Z(u.count)*u.count)<<(60*m);
            } else {
                int k,i;
                CHECK(s>>k>>i>>u.flip && k>=0 && k<(int)rules.size());
                CHECK(i>=0 && i<rules[k].n && (u.flip==0 || u.flip==1));
                CHECK(len==f.cut);
                u.horizon=f.horizon;
                if (f.layers>1) CHECK(s>>u.horizon);
                s>>ws;
                CHECK(s.eof() && f.cut<=u.horizon && u.horizon<=f.horizon);
                u.row=rules[k].start+i;
                starts[u.horizon-f.cut].emplace_back(u.row,u.count);
            }
            int v=0;
            for (int d=0; ; ++d) {
                CHECK(trie[v].count<=f.total-u.count);
                trie[v].count+=u.count;
                if (d==min(len,f.cut)) break;
                CHECK(trie[v].head<0);
                int b=u.word[d]-'0';
                if (trie[v].child[b]<0) {
                    trie[v].child[b]=(int)trie.size();
                    trie.emplace_back();
                }
                v=trie[v].child[b];
            }
            CHECK(trie[v].child[0]<0 && trie[v].child[1]<0);
            for (int j=trie[v].head; j>=0; j=heads[j].next) {
                CHECK(heads[j].word!=u.word);
                if ((u.row>=0)!=(heads[j].row>=0)) ++shared;
            }
            u.next=trie[v].head;
            trie[v].head=(int)heads.size();
            heads.push_back(move(u));
        }
        CHECK(in.eof() && (int)heads.size()==f.initial && number==f.complete);
        CHECK(trie[0].count==f.total);
        CHECK(!starts[m].empty() && (f.layers==1 || !starts[0].empty()));
        cout << "initial=" << heads.size() << " complete=" << number
             << " recursive=" << heads.size()-number << " total=" << f.total
             << " shared_prefixes=" << shared << endl;
    }

    // Explicit continuation for an order without a common rule coordinate.
    // A fixed cursor addresses the unconsumed part of a complete word or tail.
    struct Cursor {
        int row, flip;
        const string* fixed;
        int pos;
    };
    Cursor cursor(const Head& u, int sign) const {
        return {u.row, sign^u.flip, u.row<0 ? &u.word : nullptr, f.cut};
    }
    struct Step { Cursor after; int bit; U count; };
    int options(Cursor u, int h, Step* out) const {
        if (!u.fixed && h==0) {
            u.fixed=&rows[u.row].tail;
            u.pos=0;
        }
        if (u.fixed) {
            CHECK(u.pos<(int)u.fixed->size());
            int bit=((*u.fixed)[u.pos++]-'0')^u.flip;
            out[0]={u,bit,B};
            return 1;
        }
        int n=0;
        const Row& v=rows[u.row];
        for (int b=0; b<2; ++b) if (U p=v.weight(b,layer(h))) {
            const Child& c=v.child[b];
            CHECK(c.group>=0);
            out[n++]={{c.row,u.flip^c.flip,nullptr,0},b^u.flip,p};
        }
        return n;
    }
    // Here mass is on the final scale W. All recursive choices in this
    // comparison have the same horizon. Fixed bits consume no probability.
    void walk(Cursor x, Cursor y, int g, int h, int d, const Z& w, int& last) {
        CHECK(g>0 && w>0);
        CHECK((x.row>=0 || x.fixed) && (y.row>=0 || y.fixed));
        Step a[2], b[2];
        int nx=options(x,h,a), ny=options(y,h,b);
        time+=w;
        Z unit;
        if (h>0) {
            CHECK(mpz_divisible_2exp_p(w.get_mpz_t(),60));
            unit=w>>60;
        }
        for (int i=0; i<nx; ++i) for (int j=0; j<ny; ++j) {
            int gap=g+a[i].bit-b[j].bit;
            Z part=w;
            if (h>0) part=unit*(a[i].count*b[j].count);
            if (gap==0) {
                hit+=part;
                last=max(last,d+1);
            } else {
                walk(a[i].after,b[j].after,gap,max(0,h-1),d+1,part,last);
            }
        }
    }

    void boundary(int i, int j, int s, int t, int g) {
        ++live;
        const Head &a=heads[i], &b=heads[j];
        bool same=i==j && s==t;
        if (a.row<0 && b.row<0) {
            ++complete;
            int d=f.cut;
            while (g && d<(int)min(a.word.size(),b.word.size())) {
                g+=((a.word[d]-'0')^s)-((b.word[d]-'0')^t);
                ++d;
            }
            Z w=(Z(a.count)*b.count)<<(60*m);
            time+=w*(d-f.cut);
            if (g) {
                CHECK(same && g==1 && d==(int)a.word.size());
                equal+=w;
            } else {
                CHECK(!same);
                hit+=w;
            }
            return;
        }
        Cursor x=cursor(a,s), y=cursor(b,t);
        bool both=a.row>=0 && b.row>=0;
        int h=max(a.horizon,b.horizon)-f.cut;
        if (both) {
            ++recursive;
            CHECK(a.horizon==b.horizon);
            const Row &u=rows[a.row], &v=rows[b.row];
            if (u.rule==v.rule && x.flip==y.flip) {
                int p=u.index, q=v.index;
                if (x.flip) swap(p,q);
                const Rule& r=rules[u.rule];
                if (g==r.gap(p,q) && same==(p==q)) {
                    entries[h].push_back({r.order(p,q),a.count,b.count});
                    return;
                }
            }
            ++outside;
        } else ++mixed;
        // Different initial choices may never renew, even if their
        // continuations later acquire equal labels.
        CHECK(!same);
        Z w=(Z(a.count)*b.count)<<(60*m);
        walk(x,y,g,h,f.cut,w,both ? lastOutside : lastMixed);
    }

    void prefixes(int a, int b, int s, int t, int g, int d) {
        const Node &x=trie[a], &y=trie[b];
        if (!g) { earlyHit+=Z(x.count)*y.count; return; }
        if (d==f.cut) {
            CHECK(x.head>=0 && y.head>=0);
            for (int i=x.head; i>=0; i=heads[i].next)
                for (int j=y.head; j>=0; j=heads[j].next) boundary(i,j,s,t,g);
            return;
        }
        if (x.head>=0 || y.head>=0) {
            CHECK(a==b && s==t && g==1 && heads[x.head].row<0);
            CHECK(heads[x.head].next<0 && (int)heads[x.head].word.size()==d);
            earlyEqual+=Z(x.count)*y.count;
            return;
        }
        earlyTime+=Z(x.count)*y.count;
        for (int i=0; i<2; ++i) if (x.child[i]>=0)
            for (int j=0; j<2; ++j) if (y.child[j]>=0)
                prefixes(x.child[i],y.child[j],s,t,g+(i^s)-(j^t),d+1);
    }

    void compare() {
        for (int s=0; s<2; ++s) for (int t=0; t<2; ++t)
            prefixes(0,0,s,t,1,0);
        earlyTime<<=60*m;
        time+=earlyTime;
        hit+=earlyHit<<(60*m);
        equal+=earlyEqual<<(60*m);
        CHECK(live==recursive+mixed+complete);
        cout << "live=" << live << " recursive=" << recursive
             << " outside_common_rule=" << outside << " last_outside=" << lastOutside
             << " mixed=" << mixed << " last_mixed=" << lastMixed
             << " complete_pairs=" << complete << endl;
        vector<Head>().swap(heads);
        vector<Node>().swap(trie);
    }

    // Single-draw check. Carry the number, sum and sum of squares
    // of individual prefix counts, separately for each starting horizon.
    struct Totals {
        Z paths, sum, squares;
        void extend(const Totals& t, U w) {
            paths+=t.paths;
            addmul(sum,t.sum,w);
            addmul(squares,t.squares,w*w);
        }
        void clear() { paths=0; sum=0; squares=0; }
    };
    // Process disjoint intervals of rules separately to reduce peak memory.
    // Every transition is checked to stay in its interval. Orders that span
    // intervals at the cut were handled directly in compare().
    struct Block { int firstRow, endRow, firstOrder, endOrder; };
    vector<Block> blocks() const {
        vector<int> end(rows.size());
        for (int i=0; i<(int)rows.size(); ++i) {
            const Rule& r=rules[rows[i].rule];
            end[i]=max(end[i],r.start+r.n);
            for (const Child& c : rows[i].child) if (c.row>=0) {
                int a=min(i,c.row);
                end[a]=max(end[a],max(i,c.row)+1);
            }
        }
        auto first=[&](int i) {
            return i==(int)rows.size() ? (int)orders.size() : rules[rows[i].rule].order(0,0);
        };
        vector<Block> result;
        for (int a=0,z; a<(int)rows.size(); a=z) {
            z=a+1;
            for (int i=a; i<z; ++i) z=max(z,end[i]);
            for (int i=a; i<z; ++i)
                for (const Child& c : rows[i].child)
                    CHECK(c.row<0 || (a<=c.row && c.row<z));
            int lo=first(a), hi=first(z);
            for (int i=lo; i<hi; ++i)
                for (int j : orders[i].next)
                    CHECK(j<0 || (lo<=j && j<hi));
            result.push_back({a,z,lo,hi});
        }
        return result;
    }

    void singleDraw() {
        for (const Block& b : blocks()) countBlock(b.firstRow,b.endRow);
        CHECK(2*mass==D);
        Z count=0;
        for (const auto& p : lengths) count+=p.second;
        CHECK(count==f.support && lengths.begin()->first==16 &&
              lengths.rbegin()->first==f.maxLength);
        cout << "support=" << count << " signed=" << 2*count
             << " min=" << lengths.begin()->first << " max=" << lengths.rbegin()->first
             << " normalized=yes" << endl;
    }

    void countBlock(int lo, int hi) {
        vector<Totals> cur(hi-lo), next(hi-lo);
        for (auto* v : {&cur,&next}) for (Totals& t : *v) {
            mpz_realloc2(t.paths.get_mpz_t(),128);
            mpz_realloc2(t.sum.get_mpz_t(),30*m+192);
            mpz_realloc2(t.squares.get_mpz_t(),60*m+256);
        }
        for (int limit=0; limit<=m; ++limit) if (!starts[limit].empty()) {
            for (auto [i,w] : starts[limit]) if (lo<=i && i<hi) {
                ++cur[i-lo].paths;
                cur[i-lo].sum+=w;
                cur[i-lo].squares+=Z(w)*w;
            }
            for (int h=limit; h>=0; --h) {
                Totals end;
                int used=limit-h+(h>0);
                for (int i=lo; i<hi; ++i) if (cur[i-lo].paths>0) {
                    const Row& r=rows[i];
                    if (h==0) {
                        lengths[f.cut+used+(int)r.tail.size()]+=cur[i-lo].paths;
                        end.extend(cur[i-lo],1);
                    } else {
                        for (int b=0; b<2; ++b) if (U w=r.weight(b,layer(h))) {
                            int j=r.child[b].row;
                            if (j<0) {
                                lengths[f.cut+used]+=cur[i-lo].paths;
                                end.extend(cur[i-lo],w);
                            } else next[j-lo].extend(cur[i-lo],w);
                        }
                    }
                    cur[i-lo].clear();
                }
                mass+=end.sum<<(30*(m-used));
                collision+=end.squares<<(60*(m-used));
                cur.swap(next);
            }
        }
    }

    // At h steps remaining an entry has denominator W / B^(2h).
    // Store a sum of products of individual probabilities, never a product
    // of two pooled sums. Different horizons enter at their own h.
    void pairs() {
        for (const Block& b : blocks()) {
            cerr << f.name << " block of " << b.endOrder-b.firstOrder << " orders" << endl;
            pairBlock(b.firstOrder,b.endOrder);
        }
        CHECK(hit+equal==W && equal==2*collision);
        CHECK(equal>0 && equal<W && time>0 && time<=W*f.maxLength);
    }

    void pairBlock(int lo, int hi) {
        vector<Z> cur(hi-lo), next(hi-lo);
        for (auto* v : {&cur,&next}) for (Z& x : *v)
            mpz_realloc2(x.get_mpz_t(),60*m+256);
        for (int h=m; h>=0; --h) {
            int l=layer(h);
            for (const Entry& e : entries[h]) {
                CHECK(e.order>=0);
                if (e.order<lo || e.order>=hi) continue;
                Z a=Z(e.a)<<(60*(m-h));
                addmul(cur[e.order-lo],a,e.b);
            }
            Z ticks=0, contacts=0, renewals=0;
            for (int k=lo; k<hi; ++k) if (cur[k-lo]!=0) {
                const Order& p=orders[k];
                const Z& w=cur[k-lo];
                if (h==0) {
                    addmul(ticks,w,p.delay);
                    if (p.left==p.right) renewals+=w;
                    else contacts+=w;
                } else {
                    ticks+=w;
                    const Row &x=rows[p.left], &y=rows[p.right];
                    for (int b=0; b<2; ++b) for (int c=0; c<2; ++c) {
                        U factor=x.weight(b,l)*y.weight(c,l);
                        if (!factor) continue;
                        int j=p.next[2*b+c];
                        if (j==meeting) addmul(contacts,w,factor);
                        else if (j==singleton) addmul(renewals,w,factor);
                        else addmul(next[j-lo],w,factor);
                    }
                }
                cur[k-lo]=0;
            }
            time+=ticks<<(60*h);
            hit+=contacts<<(60*max(0,h-1));
            equal+=renewals<<(60*max(0,h-1));
            cur.swap(next);
            if (h%10==0) cerr << f.name << " checked h=" << h << endl;
        }
    }

    // All strings below are parsed as base-ten integers.
    void decimal(string s, bool upper) const {
        CHECK(s.at(1)=='.');
        Z scale;
        mpz_ui_pow_ui(scale.get_mpz_t(),10,s.size()-2);
        s.erase(1,1);
        Z n(s,10), a=scale*time, b=W-equal;
        if (upper) CHECK((n-1)*b<a && a<n*b);
        else CHECK(n*b<a && a<(n+1)*b);
    }
    void result() const {
        decimal(f.bound,true);
        decimal("4.25066845",true);
        if (f.name=="Crown") CHECK(D==2*Z(f.total)*(Z(1)<<2100));
        else CHECK(D==(Z(1)<<631));
        if (f.name=="Crown") decimal("4.25066844159893079282447285593895",false);
        Z denominator=W-equal, common;
        mpz_gcd(common.get_mpz_t(),time.get_mpz_t(),denominator.get_mpz_t());
        cout << "D=" << D << "\nW=" << W << "\nT=" << time << "\nE=" << equal
             << "\nT_before=" << earlyTime << "\nT_after=" << time-earlyTime
             << "\nR=" << time/common << "/" << denominator/common
             << "\nPASS " << f.name << " R < " << f.bound << endl;
    }
};

int main(int argc, char** argv) try {
    CHECK(argc==4);
    const string name=argv[1];
    CHECK(name=="Crown" || name=="C7");
    Verifier v(name=="Crown" ? crown : c7);
    ifstream rules(argv[2]), initial(argv[3]);
    CHECK(rules && initial);
    v.dictionary(rules);
    v.initial(initial);
    v.compare();
    v.singleDraw();
    v.pairs();
    v.result();
    return 0;
} catch (const exception& e) {
    cerr << "FAIL " << e.what() << endl;
    return 1;
}
