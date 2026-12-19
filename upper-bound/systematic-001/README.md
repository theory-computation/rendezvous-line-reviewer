# Systematic construction for d = 8, …, 47

This certificate verifies the 40 rows of the systematic construction table. It includes each hitting family and its two rational distributions. The prefix law is recovered by truncation. Verification includes the greedy closure. It makes no optimality claim and requires no search or optimization.

## Reproduction

Use 64-bit Linux or WSL with Git, Python 3.11 or later, GCC with C++17 and 128-bit integers, XZ Utils, GNU coreutils and cmp. Allow 4 GiB of available memory and an executable temporary directory. To download the systematic certificate, run

```sh
set -eu
git clone --depth 1 --filter=blob:none --sparse https://github.com/theory-computation/rendezvous-line-reviewer.git
cd rendezvous-line-reviewer
git sparse-checkout set upper-bound/systematic-001
cd upper-bound/systematic-001
```

From this directory, verify the files and reproduce the table offline.

```sh
set -eu
sha256sum -c --strict SHA256SUMS
python3 -I verify.py > verified.tsv
cmp verified.tsv table.tsv
```

A successful run exits with status zero and `cmp` prints nothing. To check one row, run e.g. `python3 -I verify.py 47`. Leave assertions enabled. The verifier reads the parts in order, so no manual assembly or separate download is needed.

The last exact result is
`32887989681675804482993871/7737125064004196613509758 < 4.25067314`.

## Table and figure

In `table.tsv`, d is the initial length, K counts pairs in the prefix family and its closure, min and max are lengths in the full closure, and K_final is the number K′ of pairs with positive final weight. A is the prefix objective. R_cl and R_heu are the expected times with inherited and final probabilities. The next three fields give the corresponding eight-place entries, rounded down for A and up for both times by integer division. The last field counts greedy choices. The verifier recomputes and compares every field.

Optionally run `python3 plot.py` with NumPy and Matplotlib to produce `Systematic_Three_Panels.pdf`. The plot uses the exact fractions as input. Only the plot and the descriptive least-squares fit of log₂ K′ on d for 33 ≤ d ≤ 47 use floating point.

## Witnesses

Each two-digit dimension DD has one XZ stream. For 08 through 38 it is `data/DD.xz`. For 39 through 47 the verifier concatenates `data/DD.xz.000`, `data/DD.xz.001`, … in numeric order to recover that stream. Each part except the last is 8 MiB. Decompression starts as the verifier streams the parts in order.

The decompressed contents have no header. For K rows there are 24K bytes through d = 45 and 32K bytes thereafter. Each column consists of eight consecutive planes of K bytes. For zero-based row i and column j, byte i of plane 8j + z contributes that byte times 256^z, for z = 0,…,7.

* Through 45 the columns are word difference, original count, final count.
* At 46 and 47 the columns are high and low word differences, original count, final count. Concatenate the high 64 bits before the low 64 bits.
* XOR each word difference with the preceding **decoded** word, starting from zero. Read from the most significant end. The least significant set bit is a terminator. All bits before it are steps, with 0 denoting +1 and 1 denoting −1. The counts are unsigned and are read directly.

Every word starts with +1. Its first d steps uniquely identify it in strictly increasing binary order. Include its reflection by negating every step. For either count column c with sum N, select pair i with probability cᵢ/N and independently choose either sign with probability 1/2. Thus each signed movement has probability cᵢ/(2N). Original counts are positive and apply unchanged to both prefixes and extensions. Final counts may vanish. Both agents sample independently.

## Exact checks

The ordered starts are 0 and 2. The half-gap is initially 1 and changes by the left step bit minus the right step bit. Its first zero is contact, including at the earlier expiry. The inward first signs meet at tick 1. Reflection and exchange map (+,+) to (−,−) with the same mass and time. The checker traverses (+,+) with multiplicity two and (−,+) with multiplicity one.

A tree node represents all words sharing a prefix up to the next split. On a product of two nodes the gap is common up to the earlier split. A first zero accounts for the whole product. Otherwise splitting either or both nodes partitions that product into disjoint child products. Thus multiplication of the two subtree counts or mass sums accounts for each order exactly once. At d every surviving product is a singleton. Each distinct signed order must meet by the shorter length, including orders of zero final mass. The checker requires 2K(2K−1) distinct orders and verifies that each expiry equals the latest required incident first contact or d, whichever is larger.

For each column let D = 4N², Z = 2Σ cᵢ², and S(t) be the numerator over D of survival through tick t. The sum U of S(t) for 0 ≤ t < d starts with D + 3D/4. The prefix cost numerator U + (d+3)S(d) charges 2d+3 on every failure by d, including equality. Divide by D for A with the original weights. For the epoch numerator add to U the weighted time beyond d to first contact, or to the movement's end on identical signed draws. Equality has mass Z/D and restarts the process. The checker independently verifies Z and distinct mass D−Z, then divides the epoch numerator by D−Z for each law.

Greedy replay retains the earlier of (x,y) and (−y,−x), which impose the same steps. The initial earliest time for a missing order is d plus its half-gap at d. Fixed extensions can only delay this earliest time. Entries are processed by increasing time and then by the ordered prefixes with +1 first. Recompute the time using only the steps already imposed, completing inward when needed. Discard resolved orders and reinsert delayed ones at their new time. A current unresolved entry therefore minimizes time with the required tie rule. Every imposed step must equal the next certified bit. Final replay lengths must equal the given lengths, all at most 2d+3. No fallback is needed.

K < 2²⁶, each N ≤ 2⁴⁸, D ≤ 2⁹⁸ and lengths and deadlines are at most 97. The six-bit depth field uses unsigned packing. Ordered counts fit in 64 bits and the weighted time sums are below 2¹⁰⁵, within signed 128-bit range. Python uses unbounded integers for fractions and display.

For an audit, `--raw` writes d, K, K′, min, max, distinct orders and distinct orders surviving d to standard error, followed for each law by D, Z, prefix cost numerator, epoch numerator, D−Z and S(d), then the number of greedy choices.
