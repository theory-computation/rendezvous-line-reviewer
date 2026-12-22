# Recursive hitting families

Section 3.3 of *New Methods for Symmetric Rendezvous on the Line* gives the following two bounds. The support counts one movement per antipodal pair.

| Family | Support | Lengths | Strict upper bound on the expected rendezvous time |
|:--|--:|:--:|--:|
| Crown | 570,645,792,473,378,076 | 16 to 115 | 4.25066844159893079283 |
| C7 | 170,468,081 | 16 to 62 | 4.25066844999969857365 |

## Verification

On 64-bit Linux use GNU C++17, GMP with C++ headers, ``sh``, GNU coreutils, ``sed`` and ``xz``. Allow 3 GiB of available RAM and 200 MiB of temporary space. Run from this directory.

On a fresh checkout, the first command below joins the two parts of `Crown-initial.txt.xz`. The checksum test covers the reconstructed file.

```sh
cat Crown-initial.txt.xz.000 Crown-initial.txt.xz.001 > Crown-initial.txt.xz
sh check.sh
```

For one family use ``sh check.sh Crown`` or ``sh check.sh C7``. The script checks ``MANIFEST.sha256``, compiles ``verify.cpp``, decompresses the data and verifies the construction. It checks the SHA-256 of each computed reduced fraction, written as ``numerator/denominator`` followed by a newline. A full run prints the counts, exact integers, fractions and the following two lines. Any failure gives a nonzero exit status.

```text
PASS Crown R < 4.25066844159893079283
PASS C7 R < 4.25066844999969857365
```

## Sampling a movement

Write $0$ for $+1$ and $1$ for $-1$. Indices start at zero. In each ``*-initial.txt.xz`` file a line begins with a word and a positive integer $a$. Choose the line with probability $a/A$, where $A$ is the sum of the integers. A two-field line gives a complete movement. Each remaining line also gives the rule identifier, row, reflection bit and, for C7, the horizon $H$.

| Family | Initial words | Complete | Recursive word length | $H$ | $A$ |
|:--|--:|--:|--:|:--:|--:|
| Crown | 1,623,843 | 2,928 | 38 | 108 | 1152934471212224820 |
| C7 | 760,002 | 623 | 36 | 36 to 55 | $2^{60}$ |

Each ``*-rules.txt.xz`` starts with the number of rules. Identifiers need not be consecutive. For each rule read the following lines.

1. ``id n gaps masks m``. The digits of ``gaps`` give $g_{ij}$ for $i>j$ in row order. Set $g_{ii}=1$ and $g_{ij}=0$ for $i<j$. Mask digits 1, 2 and 3 allow respectively bit 0, bit 1 and both bits.
2. One line for Crown or seven for C7, each with $n$ counts. With $h>0$ moves remaining to $H$, use line zero for Crown. For C7 use line $h$ if $h<7$ and line zero otherwise. A count $c_i$ gives bit 0 probability $c_i/2^{30}$ in row $i$. Bit 1 has the complementary probability.
3. Read $m$ lines of the form ``destination flip size children...``. They partition the allowed children $2i+b$ in destination row order. Zero-probability choices play no part in a draw.

Draw bit $b$, append its XOR with the current reflection bit and find child $2i+b$. Stop immediately at destination $-1$ (a singleton). Otherwise move to the indicated rule and row and XOR the reflection bit with ``flip``. On reaching $H$ apply the closure below in the current rule, reflecting its suffix if indicated. Finally reflect the entire movement independently with probability $1/2$.

## Closure and verification

In an unresolved order, the half-distance starts at one and changes by $b-c$ for physical bits $b,c$. Zero records a meeting and is absorbing. The verifier checks the components and all ordered child transitions, including transposition under reflection.

For closure start with empty suffixes for every row. Among unprocessed positive off-diagonal entries minimize $(g_{ij}+o_i+z_j,i,j)$ lexicographically, where $o_i,z_j$ count ones and zeros in the respective suffixes. Extend row $i$ with zeros and row $j$ with ones to the first coordinate if shorter. Process each such entry once. Compute actual first meetings and trim each suffix to its last incident first meeting.

The verifier traverses all four signs of ordered initial words. A live order can use a common rule only with matching orientations, gap, horizon and identity status. Otherwise the verifier follows both prescribed continuations directly. Only identical choices may expire without meeting. This also excludes duplicate terminal words, including a complete word sharing a recursive prefix. Within a recursive word different choices differ at their first different bit.

With $D=2A\,2^{30(\max H-d)}$ for recursive initial length $d$, set $W=D^2$. The verifier propagates sums of individual probability products using integers. It charges one move per live order, then actual closure times or identical expiry lengths. No movement is padded. The outputs are $T=Wp^\top M^S p$ and $E=W\|p\|_2^2$. A separate calculation counts positive paths, checks normalization and recomputes $E$ from squared individual weights. By Lemma 3.2,

$$
R_{\mathcal A(S,p)}=\frac{T}{W-E}.
$$

The verifier checks $0<E<W$ and both strict upper bounds by integer cross multiplication.
