# Lower bound for the (43,2)-Revelation Rendezvous Problem

The certificate establishes

$$
\mathcal R\geq\mathcal S_{43,2}\geq
\frac{38282166069546521}{9007199254740992}
=4.25017422029344793532\ldots .
$$

## Verification

Use 64-bit Linux with Python 3.11 or later, NumPy, and g++ with C++17, OpenMP and signed 128-bit integers. The temporary directory must allow execution. From this directory run

```sh
python3 -B verify.py
```

The verifier checks the file hashes, compiles the integer comparisons in a temporary directory and checks the certificate. It requires no network access or optimization software. A successful run exits with status zero and ends with

```text
PASS S(43,2) >= 38282166069546521/9007199254740992
```

## Rows of the certificate

We use the notation of the appendix on the lower bound certificate. Bit 0 denotes a move to the left and bit 1 a move to the right. All indices start at zero. An antipode complements every bit.

* In `data/prefix.npz`, deleting the leading 1 of each binary integer in `keys` gives the 9,110 prefixes starting with 0. Include their antipodes. Each row of `records` gives the indices of $a,b$ and the signed integer $s(t_0-|a|)$. The corresponding entry of `weights` divided by $10^6$ is $\lambda_{ab}$. Reflect both prefixes to obtain the other records. Unlisted coefficients are zero. For a reflected prefix, complement its remaining movement and reverse the direction before applying the following rules.
* In `data/local.npz`, the prefixes in `words` and their antipodes determine $w$. The vector $p_w$ is the corresponding row of $(F,A,G,B)/2^{26}$. For an antipode negate $G,B$. The arrays `r` and `alpha` are scaled by $10^6$. On the $A,B$ coordinates, $b_j^s$ equals rows $j-1$ of the two tables $V[0],-sV[1]$ divided by $10^6$. All its other coordinates are zero.
* For $h=9,10,11$ use `data/fix9.npz`, `data/fix10.npz`, `data/fix11.npz`, respectively. For $h\geq12$ use `data/fix13.npz`. The strings in `s` and their antipodes determine $z$. The vector associated with $z$ is the corresponding row of $(F,G,U)/2^{26}$. Negate $G,U$ on taking the antipode. Read the remaining moves in the same orientation as before looking up $z$.
* For one remaining move before the resampling test use $5/4$ for bit 0 and $-5/4$ for bit 1. For at least two remaining moves use the next four bits. The eight rows in `data/rows.txt` divided by 16 correspond in lexicographic order to the four-bit strings starting with 0. Negate the last four coordinates for the antipodes. These additional coordinates are separate for every triple $(a,w,z)$.
* The files `data/U00.xz` through `data/U13.xz` and the analogous files for V encode the two lower triangular integer matrices of order 9,110. Read each lower triangle by rows, including the diagonal. Each part contains 3,000,000 signed 32-bit integers except for the shorter last part. After XZ decompression each part consists of four successive byte planes, from least to most significant. The rows of the two matrices, divided by $2^{27}$, give $R_a$, negating the second block for the antipode.

## Exact comparisons

The local tests check prefix coverage, the inner products for equal prefixes, and the inequalities involving the moves away from the other agent. The two small final tables are checked for all ordered pairs. The column count includes a separate copy of each block wherever it occurs.

For the prefix comparison, the verifier checks both initial placements and uses the prescribed signed times to compute $j$. It subtracts all products for common sources, including the squared norms for equal prefixes. For opposite initial moves the source sets are disjoint. Interchanging the prefixes and simultaneously reflecting them reduces the comparison to two triangles, each including the diagonal. This gives 83,001,210 comparisons. No symmetry of the distribution is required.

The integer scale for rows is $D=32768000000000000$. The C++ code compares each of the three minima with the claimed fraction at scale $D^2$ before rounding. Python recomputes the three minimizing entries as exact fractions. The printed decimal floors do not certify the last digits.
