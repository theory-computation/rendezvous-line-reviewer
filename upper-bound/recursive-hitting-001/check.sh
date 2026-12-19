#!/bin/sh
set -eu
export LC_ALL=C
case "$#" in
    0) set -- 45 80 ;;
    1) case "$1" in 45|80) ;; *) exit 2 ;; esac ;;
    *) exit 2 ;;
esac
sha256sum --check --strict --quiet MANIFEST.sha256
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -UNDEBUG -ftrapv verify.cpp -lgmpxx -lgmp -o "$tmp/verify"

for h do
    case "$h" in
        45) expected=815e70e4238de02bc828e1c430a6de247cd0679208e5e3d0642d2609a456de11 ;;
        80) expected=344efd24e17ed3fac117726ad94062cf0c87adbd2e11ab3014511250c357a793 ;;
    esac
    "$tmp/verify" policy.txt roots.txt "$h" 30 > "$tmp/result"
    # Hash just the reduced numerator/denominator, without a line break.
    fraction=$(sed -n 's/^R //p' "$tmp/result")
    actual=$(printf %s "$fraction" | sha256sum)
    if [ "$actual" != "$expected  -" ]; then
        echo "Fraction mismatch for h=$h" >&2
        exit 1
    fi
    cat "$tmp/result"
    echo "PASS h=$h"
done
