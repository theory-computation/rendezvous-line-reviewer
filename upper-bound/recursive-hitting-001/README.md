# Recursive hitting families

The two families use the same initial movements and extension rules. The cutoff $h$ counts moves after the initial ten and before the hitting closure. Write $S$ for the movements of positive probability and $p$ for their distribution. Support sizes count one movement per pair $x,-x$.

| $h$ | Support size | Lengths | Strict upper bound on $R_{\mathcal A(S,p)}$ |
|---:|---:|:---:|---:|
| 45 | 1,024,795,966 | 21 to 62 | 4.25067050 |
| 80 | 602,274,180,670,168 | 21 to 97 | 4.250670496292353 |

## Verification

On 64-bit Linux with GNU C++17, GMP development libraries, `sh`, GNU coreutils and `sed`, run from this directory

```sh
sh check.sh
```

For one cutoff use `sh check.sh 45` or `sh check.sh 80`. The script checks `MANIFEST.sha256`, compiles `verify.cpp` with assertions enabled and checks each exact reduced fraction against its SHA-256. A full run prints both fractions, `PASS h=45` and `PASS h=80`. Any failure gives a nonzero exit status.

## Sampling a movement

Write $0$ for $+1$ and $1$ for $-1$. Indices start at zero. Each agent independently chooses one of the 39 ten-bit movements in `roots.txt`, all starting with $0$. The first two lines of `policy.txt` give the number of rules (16,896) and the 39 positive counts in file order. Divide each count by their sum $B=2^{30}$ to obtain its probability.

A rule on $n$ vertices starts with `n gaps masks m a_0 ... a_(n-1)`.

* The digits of `gaps` list $g_{ij}$ for $i>j$ in row order. Above the diagonal the entries are zero and $g_{ii}=1$.
* At vertex $i$, mask digits 1, 2 and 3 allow bit 0, bit 1 and both, respectively. Bit 0 has probability $a_i/B$ and bit 1 has probability $(B-a_i)/B$. Forbidden bits have count zero. Allowed bits of count zero enter the component checks but do not contribute to the support.
* The next $m$ lines partition all allowed children. Each gives a destination rule, a reflection bit, a size and the children $2i+b$ in destination vertex order. Destination $-1$ means a singleton.

Start at the chosen index in rule zero with flag zero. Draw a local bit $b$, append $b$ XOR the flag and follow the unique list containing $2i+b$. The child's position gives the new index. XOR the flag with the reflection bit. Stop at a singleton. After $h$ steps close each remaining component as below, complementing its extensions if the flag is set. Each agent independently reflects the entire movement with probability $1/2$. Thus $p$ is reflection-invariant and each agent can sample its movement before the epoch begins.

## Hitting property

With $i$ initially on the left, record the half-distance

$$
g_{ij}=1+\frac{D^{x^j}(t)-D^{x^i}(t)}{2}
$$

until rendezvous and zero thereafter. Bits $b,c$ change a positive entry to $g_{ij}+b-c$. The verifier checks all four signs for each ordered pair of initial movements. Opposite signs meet by time ten. Equal signs give the matrix of rule zero or its transpose.

Join distinct vertices if either order remains positive. The verifier reconstructs every child entry, including pairs of children of one vertex, and checks the connected components. Across components both orders have met, so singletons can stop. Each component can reuse a rule up to relabelling and transposition. Transposition complements all subsequent bits since $(1-c)-(1-b)=b-c$. A vertex uses the same choice in every incident pair.

For closure start with empty local extensions. Let $o_i,z_i$ count the ones and zeros already appended to $i$. Among unprocessed positive off-diagonal entries choose the lexicographically least $(t,i,j)$ with

$$
t=o_i+z_j+g_{ij}.
$$

Extend $i$ with zeros and $j$ with ones to length $t$ whenever shorter. In the first $t$ bits they have at most $o_i$ and at least $t-z_j$ ones, respectively. Thus the gap reaches zero by $t$. Process each pair once. The verifier finds every actual first meeting and trims each extension to the latest incident first meeting.

Distinct paths differ at the root or at a chosen bit. The prefix fixes the rule, orientation and stopping decision, so no terminal movement is a proper prefix of another. Opposite signs differ at the first bit. Hence positive paths count distinct movements, and unequal signed movements meet by the end of the shorter one.

## Exact calculation

Charge each signed order up to rendezvous or time ten, whichever comes first. Thereafter the two equal-sign cases contribute equally by reversal of the orders. For each unresolved order in a rule, sum the products of prefix probabilities over occurrences, multiplying **within** each occurrence. Charge this mass for one move and pass surviving parts to child orders using products of conditional probabilities. At closure charge the additional first meeting time or, on the diagonal, the trimmed extension length. Count positive paths and record lengths at singleton exits and closure.

Only equal signed movements leave the agents at distance two and require resampling. Their probability is the total diagonal mass at termination. With $W=4B^{2(h+1)}$, the integer outputs `clock_numerator`, `equality_numerator` and `common_denominator` are $N=Wp^\top M^S p$, $E=W\|p\|_2^2$ and $W$. Thus

$$
R_{\mathcal A(S,p)}=\frac{p^\top M^S p}{1-\|p\|_2^2}=\frac{N}{W-E}.
$$

The verifier checks $0\le E<W$, both support sizes and length ranges, and the strict bounds by integer cross multiplication. For $h=80$ it also checks $4.25067049629235268475601076962063\ldots$.
