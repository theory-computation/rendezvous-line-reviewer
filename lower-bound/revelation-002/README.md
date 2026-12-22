# Lower bounds for symmetric rendezvous at distance two

This certificate verifies Sections 4.2.2, 4.2.3 and Appendix B.4 of *New Methods for Symmetric Rendezvous on the Line*. The unrestricted bound concerns $\mathcal S_{82,3}$. The last bound concerns $\mathcal R$ and uses reflection invariance and optimality.

## Verification

From this directory, use Bash on a little-endian 64-bit system with GNU coreutils. The first verifier needs XZ Utils and g++ with C++17 and signed 128-bit integers. The second needs Python 3.10 or later with lzma and NumPy. Each works offline and reads only the supplied data.

On a fresh checkout, the `cat` command joins the two parts of `data.xz`. The checksum test covers the reconstructed file.

```bash
set -eo pipefail
cat data.xz.000 data.xz.001 > data.xz
sha256sum -c SHA256SUMS
g++ -std=c++17 -O3 verify.cpp -o verify
xz -dc data.xz | ./verify
python3 -B independent.py
```

Both programs must exit with status zero and print

```text
W10 floor = 74774976320967/17592186044416
S(82,3) >= 82215955931578282008379375/19342813113834066795298812 > 74774976320967/17592186044416
M10 floor = 74774980001735/17592186044416
tests = 512, excluded = 444, retained = 68, extensions = 2176
M15 restricted floor = 74776308926714/17592186044416
PASS R > 37388154463357/8796093022208
```

## Reading the witness

Bits 0 and 1 denote moves $-1$ and $+1$. Read the first move as the most significant bit. Rows are in lexicographic order. Reflection complements all bits. Canonical words start with 0.

After XZ decompression, `data.xz` contains 28,974,168 bytes of little-endian signed 64-bit integers, in the order below, by rows and without headers. The denominator applies when assembling the rational quantity from the stored integers. The two lower triangles include the diagonal and have zeros above it.

| Quantity | Stored dimensions | Denominator |
| --- | --- | --- |
| $V^+,V^-$ | $512\times327$, then $512\times328$ | $2^{32}$ |
| $\lambda_0,\ldots,\lambda_{74}$ | 75 | $2^{32}$ |
| $Z^+,Z^-$ | $512\times511$, then $512\times512$ | $2^{32}$ |
| $G_{10}$ | lower triangle of order 512 | $2^{32}$ |
| $\alpha_x$ | 512 | $2^{20}$ |
| $v_x^\top$ | $512\times512$ | $2^{32}$ |
| $G_{15}$ | lower triangle of order 2176 | $2^{32}$ |

For $V$ and $Z_{10}$ concatenate the two integer blocks horizontally, append their rows in reverse order with the second block negated, then divide by $2^{32}$. The programs derive the row labels of $G_{15}$ from the tests below.

## What the programs check

**Appendix B.4.** For each starting order use the first meeting time, or the length of the movements plus half the remaining distance on a miss. Let $H$ average the two times. Start with $A_0=C_6$ on nine moves, using $6+17/4$ on agreement through move six and $H$ otherwise. A lift $L$ charges one plus the suffix entry for equal initial moves and $H$ for unequal moves.

Each lift preserves the quadratic lower bound. Conditional on a fixed common first move, the suffixes are independent draws from the same law. For unequal moves, resampling is impossible and direct completion can only decrease the time. Subtracting $\lambda_t VV^\top$ from the whole lifted matrix decreases its quadratic form by a nonnegative squared norm times $\lambda_t$. Round every entry down to a multiple of $2^{-44}$ and minimize over all four appended move pairs. Summing against nonnegative product masses gives the next comparison on nine moves.

Starting at $A_{85-m}$, apply $m-9$ lifts without subtraction or rounding. This gives $W_{10}$ from $A_{75}$ and the required entries of $W_{15}$ from $A_{70}$. Symmetry and simultaneous reflection hold initially and are preserved by the lifts, Gram subtraction and minimization. For each pair $(W_{10},Z_{10})$, $(M_{10},G_{10})$, $(M'_{15},G_{15})$, the printed floor is the minimum entry of the first matrix minus the Gram matrix of the second, rounded down at scale $2^{44}$.

**Section 4.2.2.** Write $N=p^\top Q_{82,3}p$, $s=p^\top E_{82,3}p$ and $d=17/4$. The comparison on all signed words gives $N+ds\ge p_{10}^\top W_{10}p_{10}\ge f_1$, using $Z_{10}Z_{10}^\top$ and the first floor $f_1$. The sum of squared length-82 masses gives $s\ge 2^{-82}$. For $s=1$ the renewal value is infinite. Otherwise $N/(1-s)\ge f_1+(f_1-d)/(2^{82}-1)>f_1$.

**Section 4.2.3.** A minimizing sequence of reflection-invariant grid laws has a subsequence converging on all finite prefixes. The limiting law is optimal by continuity of capped expectations and monotone convergence. After each fixed common length-82 word the tails cost at least $\mathcal R_{\mathrm c}\ge\mathcal S_{82,3}>4.2504$ by Section 4.1. Thus $\mathcal R\ge N+s\mathcal R_{\mathrm c}>N+ds$. Combining antipodal masses gives $q_m$ and $M_m(x,y)=(W_m(x,y)+W_m(x,-y))/2$. The second floor $f_2$ uses $G_{10}G_{10}^\top$.

At the optimum, both directions of mass transfer between occupied classes are feasible with their conditional laws fixed. The first derivative vanishes, so all occupied row means equal their weighted average $\mathcal R$. Each row is bounded below by the average of $H(x,y)$ and $H(x,-y)$, plus $(4.2504-1)/2$ on the diagonal. For this addition condition separately on the common signed word $x$ and on $-x$. Denote the resulting entries by $c_{xy}$. The tangent inequality for $\|G_{10}^\top q_{10}\|^2$ then gives, for every occupied $x$,

$$
f_2-\|v_x\|^2+\min_y\bigl(2(G_{10}v_x)_y+\alpha_x c_{xy}\bigr)
\le (1+\alpha_x)\mathcal R.
$$

If $\mathcal R\le 4.2506$, a left side exceeding $(1+\alpha_x)4.2506$ excludes $x$. Both programs test all 512 opponents for every row and retain equality. Every five-bit suffix of each remaining word is included. The last floor uses $G_{15}G_{15}^\top$ on all ordered pairs of these extensions. The strict comparison above gives the stated bound. If $\mathcal R>4.2506$, the conclusion already holds.
