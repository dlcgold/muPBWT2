#!/usr/bin/env bash
cap=$1
reps=$2
prefix=$3
outs=$4
cmd=$5
ok=0
for r in $(seq 1 "$reps"); do
    rc=0
    ( ulimit -v "$cap"; /usr/bin/time -v -o "${prefix}_rep$r.timev" bash -c "exec ${cmd//@R/.rep$r.tmp}" ) || rc=$?
    if [ "$rc" -eq 0 ] && [ "$ok" -eq 0 ]; then
        for o in $outs; do mv "$o.rep$r.tmp" "$o"; done
        ok=1
    else
        for o in $outs; do rm -f "$o.rep$r.tmp"; done
    fi
done
if [ "$ok" -eq 0 ]; then
    for o in $outs; do rm -f "$o"; : > "$o"; done
fi
