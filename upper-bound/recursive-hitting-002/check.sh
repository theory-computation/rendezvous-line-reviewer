#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
if [ "$#" -eq 0 ]; then
    set -- Crown C7
elif [ "$#" -ne 1 ] || { [ "$1" != Crown ] && [ "$1" != C7 ]; }; then
    echo "Usage: sh check.sh [Crown|C7]" >&2
    exit 2
fi
sha256sum -c MANIFEST.sha256
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
g++ -std=c++17 -O3 verify.cpp -lgmpxx -lgmp -o "$work/verify"
for name do
    case "$name" in
        Crown) digest=c4da901d55004e042307df598a8e52db895e5dcfd6c6232d77401361d35369a5 ;;
        C7) digest=db751a48a73d80e78c07dbcbeb2fd1c85a261c1d9e42b7d14238364c8c5bed0f ;;
    esac
    xz -dc "$name-rules.txt.xz" > "$work/rules"
    xz -dc "$name-initial.txt.xz" > "$work/initial"
    "$work/verify" "$name" "$work/rules" "$work/initial" > "$work/output"
    sed -n 's/^R=//p' "$work/output" > "$work/fraction"
    printf '%s  %s\n' "$digest" "$work/fraction" | sha256sum --status -c -
    cat "$work/output"
done
