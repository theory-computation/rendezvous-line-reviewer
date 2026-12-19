from collections import Counter
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import ctypes as ct
import hashlib, lzma, os, subprocess, tempfile
import numpy as np
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
os.environ.setdefault('OMP_NUM_THREADS', '3')
here = Path(__file__).resolve().parent
dat = here / 'data'
n = 9110
M = 10 ** 6
S = 1 << 26

def ptr(*arr):
    assert all((x.flags.c_contiguous and x.dtype.isnative for x in arr))
    return [ct.c_void_p(x.ctypes.data) for x in arr]

def library(name, wd):
    so = Path(wd).resolve() / (Path(name).stem + '.so')
    subprocess.run([os.getenv('CXX', 'g++'), '-std=c++17', '-O3', '-march=native', '-fopenmp', '-shared', '-fPIC', str(here / name), '-o', str(so)], check=True)
    return ct.CDLL(str(so))

def recompute(keys, fees, prices, A, B, result):
    """Evaluate the three minimizing pairs independently with unbounded integers."""
    U = 2000000000000

    def clock(a, b):
        left, right = (-1, 1)
        for t in range(1, 62):
            left += 1 if t > len(a) or a[t - 1] == '1' else -1
            right += -1 if t > len(b) or b[t - 1] == '0' else 1
            if left == right:
                return t
        raise ArithmeticError

    def dot(a, b):
        return sum((int(u) * int(v) for u, v in zip(a, b)))

    def row(M, i):
        return M[i * (i + 1) // 2:(i + 1) * (i + 2) // 2]

    def incoming(z):
        return {int(a[0]): a[4:] for a in fees if int(a[1]) == z}
    exact = []
    for kind, (bound, i, j) in enumerate(result.tolist()):
        a = bin(int(keys[i]))[3:]
        b = bin(int(keys[j]))[3:]
        if kind == 2:
            b = b.translate(str.maketrans('01', '10'))
        if a == b:
            v = len(a) + F(2 * int(prices[i]), U)
        else:
            v = F(clock(a, b) + clock(b, a), 2)
        if kind != 2:
            v += F(sum((int(w[3]) for w in fees if (int(w[0]), int(w[1])) in {(i, j), (j, i)})), U)
            s, t = (incoming(i), incoming(j))
            v -= F(sum((dot(s[k], t[k]) for k in s.keys() & t.keys())), U * U)
        v -= F(dot(row(A, i), row(A, j)) + (1 if kind != 2 else -1) * dot(row(B, i), row(B, j)), 1 << 54)
        assert (v * 10 ** 15).__floor__() == bound, (kind, i, j, v, bound)
        exact.append(v)
    return exact

def verify(path, cap=4215029):
    """Check the 988 signed prefixes and both directions of the three projection inequalities."""
    T = 1 << 26
    M = 10 ** 6
    assert __debug__ and isinstance(cap, int) and (0 <= cap <= 4250000)
    with np.load(path, allow_pickle=False) as f:
        words = f['words'].tolist()
        for q in ('V', 'F', 'G', 'A', 'B', 'r', 'alpha'):
            assert f[q].dtype == np.int32
        V, F, G, A, B, r, alpha = (f[q].astype(np.int64) for q in ('V', 'F', 'G', 'A', 'B', 'r', 'alpha'))
        r = int(r)
    n = len(words)
    k = len(alpha)
    assert 1 <= k <= 8 and V.shape == (2, k, k) and (A.shape == B.shape == (n, k))
    assert np.abs(V).max() <= 4 * M and np.abs(alpha).max() <= 8 * M and (0 < r <= 4250000)
    for W in (A, B, F, G):
        assert W.ndim == 2 and W.shape[0] == n
        assert max((sum((v * v for v in row)) for row in W.tolist())) < 32 * T * T
    E = F @ F.T + A @ A.T
    O = G @ G.T + B @ B.T
    assert all((set(w) <= {'0', '1'} and w.startswith('0') for w in words))
    d = max(map(len, words))
    assert 1 <= d <= 32
    seq = words + [''.join(('1' if x == '0' else '0' for x in w)) for w in words]
    cursor = 0
    for w in sorted(seq):
        assert int(w, 2) << d - len(w) == cursor
        cursor += 1 << d - len(w)
    assert cursor == 2 ** d
    L = np.zeros(2 * n, np.int32)
    R = L.copy()
    z = np.zeros((2 * n, 2 * n), np.int32)
    for t in range(1, 2 * d + 2):
        L += np.array([int(t <= len(w) and w[t - 1] == '1') for w in seq])
        R += np.array([int(t > len(w) or w[t - 1] == '1') for w in seq])
        z[(z == 0) & (R[:, None] - L == 1)] = t
    assert z.min() >= 1
    C = (z[:n].astype(np.int64) + z.T[:n]) * 500000 - r
    C[np.arange(n), np.arange(n)] = np.array(list(map(len, words)), np.int64) * M + cap - r
    D = C * (T * T // M) + C * (T * T % M) // M
    b = [int((D[:, :n] - E - O).min()), int((D[:, n:] - E + O).min())]
    assert min(b) >= 0, (path, b)
    margin = []
    for bit, sgn in [('1', 1), ('0', -1)]:
        rows = []
        for w, a, o in zip(words, A.tolist(), B.tolist()):
            outward = [sum((q != bit for q in w[:i])) for i, c in enumerate(w) if c == bit]
            outward.extend([w.count('0' if bit == '1' else '1')] * k)
            row = []
            for j in range(k):
                prod = sum((u * v - sgn * x * y for u, v, x, y in zip(a, V[0, j].tolist(), o, V[1, j].tolist())))
                row.append((outward[j] * M - int(alpha[j])) * T - prod)
            rows.append(row)
        margin.append([min(v) for v in zip(*rows)])
    assert min(map(min, margin)) >= 0, (path, margin)
    print(Path(path).name, 'n', n, 'width', F.shape[1] + G.shape[1] + 2 * k, 'depth', d, 'r', r, 'alpha', alpha.tolist(), 'cap', cap, 'local*2^52 >=', b, 'projections*10^6*2^26 =', margin)
    return (n, d, F.shape[1] + G.shape[1] + 2 * k, r, alpha, V)

def cost(w, t):
    """Average the two inward completions, accounting for agreement through t."""
    d = max(map(len, w))
    n = len(w)
    g = np.ones((n, n), dtype=np.int16)
    C = np.zeros_like(g)
    for h in range(2 * d + 1):
        a = np.array([h >= len(s) or s[h] == '1' for s in w], dtype=np.int16)
        b = np.array([h < len(s) and s[h] == '1' for s in w], dtype=np.int16)
        g += b[None, :] - a[:, None]
        C[(g == 0) & (C == 0)] = h + 1
    assert C.min() > 0
    H = (C.astype('i8') + C.T) * (M // 2)
    for i, x in enumerate(w):
        if len(x) < t:
            H[i, i] = M * len(x) + 3540000
        else:
            for j, y in enumerate(w):
                if x[:t] == y[:t]:
                    H[i, j] = M * t + 4250000
    return H

def private(t):
    """Check the continuation table for a common prefix at scale 2**52."""
    z = np.load(dat / ('fix%d.npz' % t))
    w = z['s'].tolist()
    assert all((s.startswith('0') and set(s) <= {'0', '1'} for s in w))
    w += [s.translate(str.maketrans('01', '10')) for s in w]
    W = set(w)
    assert len(w) == len(W) and all((s[:l] not in W for s in w for l in range(1, len(s))))
    assert max(map(len, w)) <= min(t + 2, 12) and sum((1 << t + 2 - len(s) for s in w)) == 1 << t + 2
    for k in 'FGU':
        assert z[k].dtype == np.int32 and len(z[k]) * 2 == len(w)
    e = z['F'].astype('i8')
    o = np.c_[z['G'], z['U']].astype('i8')
    X = np.block([[e, o], [e, -o]])
    assert max((sum((b * b for b in row)) for row in X.tolist())) <= 64 * S * S
    T = cost(w, t) - 4215029
    assert np.abs(T).max() <= 64 * M
    v = int((T * (S * S // M) + T * (S * S % M) // M - X @ X.T).min())
    assert v >= 0
    print('private', t, len(w), X.shape[1], 'slack floor / 2^52', v)
    return (X.shape[1], Counter(map(len, w)))

def dimensions(table, keys, T=43):
    """Check the remaining horizons and count the columns in all disjoint blocks."""
    small_checks()
    Y = {t: private(t) for t in (9, 10, 11, 13)}

    def size(h):
        assert h >= 9
        s, hist = Y[h if h < 12 else 13]
        return s + sum((c * (7 if h - l >= 2 else 1 if h - l == 1 else 0) for l, c in hist.items()))
    n, depth, b, r, a, V = verify(table, 4215029)
    assert depth <= T - 21 - 9
    z = np.load(table)
    H = Counter(map(len, z['words'].tolist()))
    d = Counter((int(x).bit_length() - 1 for x in keys))
    assert min(d) == 8 and max(d) == 21
    width = 2 * len(keys) + sum((2 * u * (b + sum((2 * c * size(T - l - m) for m, c in H.items()))) for l, u in d.items()))
    print('T,k', T, 2, 'rows', 2 ** (T + 2), 'ordered', 2 ** (2 * T + 4), 'width', width, 'root', 2 * len(keys), 'depths', sorted(d.items()))
    assert d[21] * H[T - 21 - 9] > 0
    return (r, a, V, width)

def ticks(x, y):
    a, b = (-1, 1)
    for i, (s, t) in enumerate(zip(x, y), 1):
        a += s
        b += t
        if a == b:
            return i
    return len(x) + (b - a) // 2

def check(m, Z, diag, den):
    W = list(product((-1, 1), repeat=m))
    gaps = []
    for i, x in enumerate(W):
        for j, y in enumerate(W):
            cost = diag if i == j else F(ticks(x, y) + ticks(y, x), 2)
            gram = F(sum((u * v for u, v in zip(Z[i], Z[j]))), den ** 2)
            assert cost <= diag and gram <= diag - F(177, 50)
            gaps.append(cost - gram)
    r = min(gaps)
    assert r > F(177, 50)
    print('bits', m, 'entries', len(gaps), 'minimum cost minus Gram', r, 'surplus', r - F(177, 50))

def small_checks():
    """Check the one-move and four-move tables for all ordered pairs."""
    Z = [list(map(int, l.split())) for l in (dat / 'rows.txt').read_text().splitlines()]
    assert len(Z) == 8 and all((len(row) == 7 for row in Z))
    Z = Z + [r[:3] + [-u for u in r[3:]] for r in Z[::-1]]
    check(4, Z, F(6), 16)
    check(1, [[5], [-5]], F(21, 4), 4)

def charges(e, params, weights):
    """Form the integer coefficients of L and q at scale 2 * 10**12."""
    price, alpha, V, width = params
    h = weights.astype('i8')
    assert weights.dtype == np.int32 and h.shape == (len(e),) and (h.min() >= 0) and (h.max() <= 10 ** 6)
    assert V.shape == (2, 3, 3) and alpha.shape == (3,) and (price == 4233119)
    i, j, t = e.astype('i8').T[:3]
    u = np.minimum(abs(t), 3) - 1
    q = np.c_[V[0, u], -np.sign(t)[:, None] * V[1, u]]
    fees = np.column_stack((i, j, t, h * alpha[u], h[:, None] * q))
    prices = np.full(n, price * 10 ** 6, dtype='i8')
    return (fees, prices)

def triangle(name):
    """Read the packed lower triangle by rows, including the diagonal."""
    x = np.empty(n * (n + 1) // 2, dtype=np.int32)
    for i, start in enumerate(range(0, x.size, 3000000)):
        raw = lzma.decompress((dat / f'{name}{i:02d}.xz').read_bytes())
        a = np.frombuffer(raw, dtype='u1').reshape(4, -1).T.copy().view('<i4').ravel()
        assert a.size == min(3000000, x.size - start)
        x[start:start + a.size] = a
    return x

def main():
    for line in (here / 'SHA256SUMS').read_text().splitlines():
        digest, path = line.split('  ', 1)
        with (here / path).open('rb') as f:
            assert hashlib.file_digest(f, 'sha256').hexdigest() == digest, path
    with np.load(dat / 'prefix.npz') as z:
        keys, e, w = (np.ascontiguousarray(z[k]) for k in ('keys', 'records', 'weights'))
    assert keys.dtype == e.dtype == np.int32 and keys.shape == (n,) and (e.shape == (len(w), 3))
    assert np.all((e[:, :2] >= 0) & (e[:, :2] < n))
    assert np.all((e[:, 2] != 0) & (e[:, 2] >= -42) & (e[:, 2] <= 42))
    params = dimensions(dat / 'local.npz', keys)
    assert params[3] == 66511215804 and params[1].tolist() == [432178, 875186, 1134856]
    fees, prices = charges(e, params, w)
    assert fees.shape == (len(w), 10) and prices.shape == (n,) and (fees.dtype == prices.dtype == np.int64)
    A, B = (triangle('U'), triangle('V'))
    result = np.zeros((3, 3), dtype='i8')
    with tempfile.TemporaryDirectory() as tmp:
        lib = library('check.cpp', tmp)
        lib.check.restype = None
        lib.check(n, len(e), *ptr(keys, fees, prices, A, B, result))
    assert np.all((result[:, 1:] >= 0) & (result[:, 1:] < n))
    assert result[0, 1] == result[0, 2] and result[1, 1] != result[1, 2]
    values = recompute(keys, fees, prices, A, B, result)
    target = F(38282166069546521, 9007199254740992)
    print('Prefix comparisons:', n * (n + 1))
    for pair, value in zip(result[:, 1:].tolist(), values):
        print(pair, value)
    assert min(values) == target > F(17, 4)
    print('PASS S(43,2) >=', target)
if __name__ == '__main__':
    main()
