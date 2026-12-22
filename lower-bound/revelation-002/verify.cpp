// Exact verification for T = 82, k = 3. Read the decompressed data on stdin.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

using I = int64_t;
using Z = __int128;
using Row = vector<I>;
using Matrix = vector<Row>;
constexpr I P = I(1) << 44, D = I(1) << 32;
constexpr int N = 512, T = 82, k = 3;
constexpr I B1 = 74774976320967, B2 = 74774980001735, B3 = 74776308926714;

void require(bool ok, const char* what) {
    if (!ok) {
        cerr << "FAIL " << what << '\n';
        exit(1);
    }
}

Row read_row(int n) {
    Row r(n);
    require(bool(cin.read(reinterpret_cast<char*>(r.data()), n * sizeof(I))), "short row");
    for (I a : r) require(-4*D < a && a < 4*D, "integer range");
    return r;
}

Matrix read_matrix(int n, int width = 0) {
    Matrix a(n);
    for (int i = 0; i < n; ++i) a[i] = read_row(width ? width : i+1);
    return a;
}

Matrix parity(int plus, int minus) {
    Matrix a = read_matrix(N, plus), b = read_matrix(N, minus);
    for (int i = 0; i < N; ++i) {
        a[i].insert(a[i].end(), b[i].begin(), b[i].end());
        Row reflected = a[i];
        for (int j = plus; j < plus+minus; ++j) reflected[j] *= -1;
        a.push_back(move(reflected));
    }
    reverse(a.begin()+N, a.end());
    return a;
}

// The packed rows have implicit trailing zeros.
Z dot(const Row& a, const Row& b) {
    Z s = 0;
    for (size_t j = 0; j < min(a.size(), b.size()); ++j) s += Z(a[j])*b[j];
    return s;
}

Z floor_pow2(Z a, int e) {
    const Z d = Z(1) << e;
    return a/d - (a%d < 0);
}

string digits(Z a) {
    require(a > 0, "positive integer");
    string s;
    while (a) {
        s.push_back(char('0' + a%10));
        a /= 10;
    }
    reverse(s.begin(), s.end());
    return s;
}

// x starts on the left. One unit of gap represents two units of distance.
int time_to_meet(int x, int y, int m) {
    int gap = 1;
    for (int t = 1; t <= m; ++t) {
        gap += ((y >> (m-t)) & 1) - ((x >> (m-t)) & 1);
        if (gap == 0) return t;
    }
    return m + gap;
}

int twice_H(int x, int y, int m) {
    return time_to_meet(x,y,m) + time_to_meet(y,x,m);
}

template<class A> void symmetries(const A& a) {
    const int n = int(a.size());
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            require(a[i][j] == a[j][i] && a[i][j] == a[n-1-i][n-1-j],
                    "symmetry or simultaneous reflection");
}

// A_t and W_m use units of 2^-44. Use all four pairs of appended moves.
Matrix recurrence(const Matrix& V, const Row& rates, Matrix& A70) {
    Matrix A(N, Row(N)), next = A;
    vector<vector<Z>> gram(2*N, vector<Z>(2*N));
    Matrix contact(2*N, Row(2*N));
    for (int i = 0; i < 2*N; ++i)
        for (int j = 0; j < 2*N; ++j) {
            gram[i][j] = dot(V[i],V[j]);
            contact[i][j] = twice_H(i,j,10)*(P/2);
        }
    symmetries(gram);
    symmetries(contact);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            A[i][j] = (i >> k) == (j >> k) ? 6*P + 17*(P/4) : twice_H(i,j,9)*(P/2);
    symmetries(A);
    for (int t = 0; t < T+k-10; ++t) {
        I r = rates[t];
        require(0 <= r && r < D, "lambda");
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                Z least = Z(1) << 120;
                for (int x : {2*i,2*i+1})
                    for (int y : {2*j,2*j+1}) {
                        I L = (x/N == y/N) ? P + A[x%N][y%N] : contact[x][y];
                        Z adjusted = Z(L)*(Z(1)<<52) - r*gram[x][y];
                        least = min(least, floor_pow2(adjusted,52));
                    }
                require(-4096*P < least && least < 4096*P, "A range");
                next[i][j] = I(least);
            }
        A.swap(next);
        symmetries(A);
        if (t+1 == T+k-15) A70 = A;
    }
    return A;
}

// Unwind L_m down to the first unequal step or the width-nine matrix.
I lift(const Matrix& A, int x, int y, int m) {
    if (m == 9) return A[x][y];
    const int h = 1 << (m-1);
    if ((x & h) != (y & h)) return twice_H(x,y,m)*(P/2);
    return P + lift(A,x%h,y%h,m-1);
}

void unrestricted(const Matrix& A, const Matrix& Z10) {
    Matrix W(2*N, Row(2*N));
    Z least = Z(1) << 100;
    for (int i = 0; i < 2*N; ++i)
        for (int j = 0; j < 2*N; ++j) {
            W[i][j] = lift(A,i,j,10);
            Z diff = Z(W[i][j])*(1<<20) - dot(Z10[i],Z10[j]);
            least = min(least, floor_pow2(diff,20));
        }
    symmetries(W);
    require(least == B1, "W10");
    cout << "W10 floor = " << I(least) << "/" << P << '\n';
    // f1 + (f1-17/4)/(2^82-1). Agreement probability is at least 2^-82.
    require(4*B1 > 17*P && 10000*B1 > 42504*P, "continuation premise");
    const Z a = least*(Z(1) << (T+2-44)) - 17, b = 4*((Z(1) << T)-1);
    require(digits(a) == "82215955931578282008379375" &&
            digits(b) == "19342813113834066795298812", "agreement correction");
    cout << "S(82,3) >= " << digits(a) << "/" << digits(b)
         << " > " << B1 << "/" << P << '\n';
}

// Both terms remain unrounded until after averaging and Gram subtraction.
void reflected(const Matrix& A, const Matrix& G, const vector<int>& labels,
               int m, I bound) {
    int mask = (1<<m)-1;
    Z least = Z(1) << 100;
    for (size_t i = 0; i < labels.size(); ++i)
        for (size_t j = 0; j < labels.size(); ++j) {
            int x = labels[i], y = labels[j];
            I a = lift(A,x,y,m), b = lift(A,x,mask-y,m);
            require(a == lift(A,mask-x,mask-y,m) && b == lift(A,mask-x,y,m),
                    "reflection in W");
            Z diff = Z(a+b)*(1<<19) - dot(G[i],G[j]);
            least = min(least, floor_pow2(diff,20));
        }
    require(least == bound, "reflected comparison");
    cout << (m == 10 ? "M10" : "M15 restricted") << " floor = "
         << I(least) << "/" << P << '\n';
}

vector<int> extensions(const Matrix& G, const Row& alpha, const Matrix& v) {
    vector<int> words;
    for (int i = 0; i < N; ++i) {
        I a = alpha[i];
        require(0 <= a && a <= (1<<20), "alpha");
        Z norm = dot(v[i], v[i]);
        Z least = Z(1) << 110;
        for (int j = 0; j < N; ++j) {
            int four = twice_H(i,j,10) + twice_H(i,1023-j,10);
            I cost = 1250*four + (i == j ? 8126 : 0); // 5000 c_ij
            Z term = 10000*dot(v[i],G[j]) + Z(a)*P*cost;
            least = min(least,term);
        }
        // Multiply both sides of the strict test by 5000 * 2^64.
        Z lhs = 5000*(Z(B2)*(1<<20)-norm) + least;
        Z rhs = Z(21253)*((1<<20)+a)*P;
        if (lhs <= rhs)
            for (int tail = 0; tail < 32; ++tail) words.push_back(32*i+tail);
    }
    int kept = int(words.size())/32;
    require(kept == 68 && N-kept == 444 && words.size() == 2176, "coverage");
    cout << "tests = " << N << ", excluded = " << N-kept << ", retained = "
         << kept << ", extensions = " << words.size() << '\n';
    return words;
}

int main() {
    ios::sync_with_stdio(false);
    const uint16_t one = 1;
    require(*reinterpret_cast<const unsigned char*>(&one) == 1, "little endian required");
    Matrix V = parity(327,328);
    Row rates = read_row(75);
    Matrix Z10 = parity(511,512);
    Matrix G10 = read_matrix(N);
    Row alpha = read_row(N);
    Matrix v = read_matrix(N,N);
    Matrix G15 = read_matrix(2176);
    require(cin.peek() == EOF && !cin.bad(), "trailing data or read error");
    Matrix A70, A75 = recurrence(V,rates,A70);
    unrestricted(A75,Z10);
    vector<int> labels;
    for (int x = 0; x < N; ++x) labels.push_back(x);
    reflected(A75,G10,labels,10,B2);
    vector<int> words = extensions(G10,alpha,v);
    reflected(A70,G15,words,15,B3);
    require(B3 == 2*37388154463357LL && P == 2*8796093022208LL &&
            5000*B3 < 21253*P, "strict bound and case split");
    cout << "PASS R > " << B3/2 << "/" << P/2 << '\n';
}
