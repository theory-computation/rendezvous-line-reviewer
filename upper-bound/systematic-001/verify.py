"""Verify all rows, or a specified dimension, without a numerical solver."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
import subprocess as sp
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Enable assertions")

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("d", type=int, nargs="?", choices=range(8, 48))
parser.add_argument("--raw", action="store_true", help="also emit integer totals on stderr")
args = parser.parse_args()

def display(x, up):
    a, b = x.as_integer_ratio()
    u = (10**8*a + (b-1 if up else 0)) // b
    return "%d.%08d" % divmod(u, 10**8)

def check(exe, d, row):
    path = root / "data" / f"{d:02}.xz"
    if path.is_file():
        parts = [path]
    else:
        parts = sorted(path.parent.glob(path.name + ".*"))
        assert parts and parts == [Path(f"{path}.{i:03}") for i in range(len(parts))]
    with sp.Popen(["cat", *parts], stdout=sp.PIPE) as cat, sp.Popen(
        ["xz", "-dc"], stdin=cat.stdout, stdout=sp.PIPE
    ) as xz:
        cat.stdout.close()
        out = sp.check_output([exe, str(d), row[1]], stdin=xz.stdout)
        assert xz.wait() == 0 and cat.wait() == 0
    if args.raw:
        import sys
        print(d, out.decode().strip(), file=sys.stderr, flush=True)
    v = list(map(int, out.split()))
    assert len(v) == 19
    k, kp, lo, hi, orders, missing = v[:6]
    assert orders == 2*k*(2*k-1) and 0 <= missing <= orders
    assert 0 < kp <= k and d <= lo <= hi <= 2*d+3
    if d >= 16:
        assert lo == d and 2*hi < 3*d
    for i in (6, 12):
        assert 0 < v[i+1] <= v[i+5] <= v[i]
        assert v[i+4] == v[i]-v[i+1] > 0
    a, c, r = Q(v[8], v[6]), Q(v[9], v[10]), Q(v[15], v[16])
    assert r < c
    if d == 47:
        assert r == Q(32887989681675804482993871, 7737125064004196613509758)
        assert r < Q(425067314, 10**8)
    got = list(map(str, (d, k, lo, hi, kp, a, c, r, display(a, False),
                         display(c, True), display(r, True), v[18])))
    assert got == row, (d, got, row)
    print(*got, sep="\t", flush=True)
    return kp, r

with (root / "table.tsv").open() as f:
    header, *rows = csv.reader(f, delimiter="\t")
assert header == "d K min max K_final A R_cl R_heu A_down R_cl_up R_heu_up choices".split()
assert [int(row[0]) for row in rows] == list(range(8, 48))
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / "check"
    sp.run(["g++", "-O3", "-std=c++17", root / "check.cpp", "-o", exe], check=True)
    print(*header, sep="\t", flush=True)
    results = {d: check(exe, d, row) for d, row in enumerate(rows, 8)
               if args.d is None or args.d == d}
    if args.d is None:
        assert results[47][0] > 21*results[39][0]
        assert 0 < results[39][1] - results[47][1] < Q(6, 10**7)
