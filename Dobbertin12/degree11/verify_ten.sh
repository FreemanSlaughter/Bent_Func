#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
function build_check {
    g++ -march=native -O3 -std=c++17 "check_$1.cpp" -o "$tmp/$1"
}
function core_checks {
    python3 check_r10pairs.py
    for p in form10 tenzero aff528 aff520 six10 xor10 bal10; do
        echo "Checking $p"
        build_check "$p"
        if [[ $p = six10 ]]; then
            "$tmp/$p" "$tmp/flats"
        elif [[ $p = bal10 ]]; then
            python3 check_bal10flats.py < "$tmp/flats" | "$tmp/$p" | tee "$tmp/scan"
        else
            "$tmp/$p"
        fi
    done
}
function affine_checks {
    for p in tenaff tennine; do
        echo "Checking $p"
        build_check "$p"
        "$tmp/$p"
    done
}
function moment_checks {
    echo "Checking r10moment464"
    build_check r10moment464
    "$tmp/r10moment464"
}
function finite_checks {
    if [[ ${SERIAL:-0} = 1 ]]; then
        core_checks
        affine_checks
        moment_checks | tee "$tmp/moments"
    else
        moment_checks > "$tmp/moments" &
        mpid=$!
        affine_checks > "$tmp/affine" &
        apid=$!
        core_checks
        wait "$apid"
        cat "$tmp/affine"
        wait "$mpid"
        cat "$tmp/moments"
    fi
    cat "$tmp/scan" "$tmp/moments" | python3 check_bal10.py
    for p in bal532 r10joint r10last r10b45 r10b54 genone; do
        echo "Checking $p"
        python3 "check_$p.py"
    done
    echo "All rank-ten finite checks passed"
}
finite_checks | sed -u 's/[[:blank:]]*$//'
