"""Independent integer and rational verification. No compiled verifier is used."""
from fractions import Fraction as Q
import lzma
from pathlib import Path

import numpy as np

T, K = 82, 3
P, D = 2**44, 2**32
N = 512
B1, B2, B3 = 74774976320967, 74774980001735, 74776308926714


def check(condition, message):
    if not condition:
        raise ValueError(message)


def load():
    with lzma.open(Path(__file__).with_name("data.xz"), "rb") as stream:
        def read(*shape):
            size = 8 * int(np.prod(shape))
            buf = stream.read(size)
            check(len(buf) == size, "truncated array")
            a = np.frombuffer(buf, "<i8").reshape(shape)
            check(int(a.min()) > -2**34 and int(a.max()) < 2**34, "entry range")
            return a

        def triangle(n):
            a = np.zeros((n, n), dtype=np.int64)
            for i in range(n):
                a[i, :i+1] = read(i+1)
            return a

        vp, vm = read(N, 327), read(N, 328)
        rates = read(75)
        zp, zm = read(N, 511), read(N, 512)
        g10, alpha, v = triangle(N), read(N), read(N, N)
        g15 = triangle(2176)
        check(not stream.read(1), "extra bytes")
    check(0 <= rates.min() and rates.max() < D, "multipliers")
    check(0 <= alpha.min() and alpha.max() <= 2**20, "alpha")
    return vp, vm, rates, zp, zm, g10, alpha, v, g15


def product(x, y):
    """All integer row products. Base 2^23 gives |low + high| < 2^24.
    Each of the three int64 products is below 2^60 in absolute sum.
    Recombine with arbitrary precision, including for negative entries.
    """
    xl, yl = x % 2**23, y % 2**23
    xh, yh = x // 2**23, y // 2**23
    low = xl @ yl.T
    high = xh @ yh.T
    cross = (xl+xh) @ (yl+yh).T - low - high
    return ((high.astype(object)*2**23 + cross)*2**23 + low)


def full_gram(plus, minus):
    # Assemble the four products algebraically, in lexicographic order.
    p, m = product(plus, plus), product(minus, minus)
    same, opposite = p+m, p-m
    return np.block([[same, opposite[:, ::-1]],
                     [opposite[::-1], same[::-1, ::-1]]])


def positions(words, length):
    shifts = np.arange(length-1, -1, -1)
    return np.cumsum(2*((words[:, None] >> shifts) & 1)-1, axis=1)


def twice_H(x, y):
    """x,y contain successive signed displacements. Work backwards so
    earlier contacts overwrite later ones, separately for each placement.
    """
    m = x.shape[1]
    delta = x[:, -1, None] - y[:, -1]
    left = m + abs(2-delta)//2
    right = m + abs(2+delta)//2
    for t in reversed(range(m)):
        delta = x[:, t, None] - y[:, t]
        left[delta == 2] = t+1
        right[delta == -2] = t+1
    return left+right


def invariant(a):
    check(np.array_equal(a, a.T) and np.array_equal(a, a[::-1, ::-1]),
          "symmetry or simultaneous reflection")


def recurrence(vp, vm, rates):
    words = np.arange(N)
    paths = positions(words, 9)
    a = twice_H(paths, paths)*(P//2)
    agree = (words[:, None] // 2**K == words // 2**K)
    a[agree] = (9-K)*P + 17*(P//4)
    invariant(a)
    moves = positions(np.arange(2*N), 10)
    ideal = twice_H(moves, moves)
    invariant(ideal)

    def lift(matrix):
        out = ideal*(P//2)
        out[:N, :N] = out[N:, N:] = matrix + P
        return out

    # Signed quotient and nonnegative remainder of -V_int V_int^T.
    # The two remainder digits are below 2^26. Each carry is exact.
    neg = -full_gram(vp, vm)
    invariant(neg)
    top = (neg // 2**52).astype(np.int64)
    mid = (neg // 2**26 % 2**26).astype(np.int64)
    low = (neg % 2**26).astype(np.int64)
    del neg
    check(max(int(top.max()), -int(top.min())) <= 2**26, "scaled Gram range")
    for step, rate in enumerate(rates, 1):
        carry = (low*rate) // 2**26
        delta = top*rate + (mid*rate + carry) // 2**26
        adjusted = lift(a) + delta
        invariant(adjusted)
        a = adjusted.reshape(N, 2, N, 2).min(axis=(1, 3))
        check(a.min() > -2**56 and a.max() < 2**56, "recurrence range")
        invariant(a)
        if step == T+K-15:
            a70 = a.copy()
    w = lift(a)
    invariant(w)
    return w, ideal, a70


def minimum(twice_matrix, gram):
    # 2 P times the cost matrix, followed by subtraction at scale 2^64.
    residual = twice_matrix.astype(object)*2**19 - gram
    return int(residual.min()) // 2**20


def screen(g10, alpha, v, ideal):
    lower = Q(B2, P)
    price, cutoff = Q("4.2504"), Q("4.2506")
    four = ideal[:N, :N] + ideal[:N, :N-1:-1]
    products = product(v, g10)
    keep = np.zeros(N, dtype=bool)
    for i in range(N):
        a = Q(int(alpha[i]), 2**20)
        norm = Q(sum(int(t)**2 for t in v[i]), D**2)
        # Only the diagonal has a non-dyadic correction. Retain it exactly.
        terms = [2*int(z) + int(alpha[i])*int(c)*2**42
                 for z, c in zip(products[i], four[i])]
        terms[i] += D**2*a*(price-1)/2
        lhs = lower - norm + Q(min(terms), D**2)
        keep[i] = lhs <= (1+a)*cutoff
    labels = np.flatnonzero(np.repeat(keep, 32))
    count = int(keep.sum())
    check(count == 68 and N-count == 444 and len(labels) == 2176, "coverage")
    print(f"tests = {N}, excluded = {N-count}, retained = {count}, extensions = {len(labels)}")
    return labels


def final_minimum(a70, labels, g15):
    # Six leading agreements give 6 + A70. Otherwise H already includes
    # all leading agreements. Reflection of a path negates its positions.
    paths = positions(labels, 15)
    smallest = None
    for start in range(0, len(labels), 64):
        rows = slice(start, start+64)
        x = labels[rows, None]
        agree = x//N == labels//N
        same = twice_H(paths[rows], paths)*(P//2)
        same[agree] = (6*P + a70[x % N, labels % N])[agree]
        other = twice_H(paths[rows], -paths)*(P//2)
        # Packed lower triangles imply a shared dot product ends at
        # the smaller row index. Here use only the first row block's width.
        end = start+64
        gram = product(g15[rows, :end], g15[:, :end])
        value = minimum(same+other, gram)
        smallest = value if smallest is None else min(smallest, value)
    return smallest


def main():
    vp, vm, rates, zp, zm, g10, alpha, v, g15 = load()
    w, ideal, a70 = recurrence(vp, vm, rates)
    signed = minimum(2*w, full_gram(zp, zm))
    check(signed == B1, "unrestricted comparison")
    print(f"W10 floor = {signed}/{P}")
    f1, d = Q(signed, P), Q(17, 4)
    agreement = Q(1, 2**T)
    corrected = (f1 - d*agreement)/(1-agreement)
    check(corrected == Q(82215955931578282008379375, 19342813113834066795298812)
          and corrected > f1 > Q("4.2504") > d, "agreement correction")
    print(f"S(82,3) >= {corrected} > {f1}")
    folded = w[:N, :N] + w[:N, :N-1:-1]
    physical = minimum(folded, product(g10, g10))
    check(physical == B2, "reflected comparison")
    print(f"M10 floor = {physical}/{P}")
    labels = screen(g10, alpha, v, ideal)
    final = final_minimum(a70, labels, g15)
    check(final == B3 and Q(final, P) == Q(37388154463357, 8796093022208)
          and Q(final, P) < Q("4.2506"), "final comparison or case split")
    print(f"M15 restricted floor = {final}/{P}")
    print(f"PASS R > {Q(final, P)}")


if __name__ == "__main__":
    main()
