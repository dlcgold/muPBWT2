#!/usr/bin/env bash
cap=$1
timev=$2
needs=$3
cmd=$4
for f in $needs; do
    if [ ! -s "$f" ]; then
        echo "Exit status: index_failed" > "$timev"
        exit 0
    fi
done
( ulimit -v "$cap"; /usr/bin/time -v -o "$timev" bash -c "exec $cmd" ) || true
