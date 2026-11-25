#!/usr/bin/env bash
set -u
exe=$1; panel=$2; workdir=$3; outdir=$4; rep=$5; n=$6; cap_kb=$7
pids=()
for i in $(seq 0 $((n-1))); do
  ( ulimit -v $cap_kb; /usr/bin/time -v -o $outdir/shard${i}_rep${rep}.timev \
      $exe -read $panel -matchDynamic $workdir/shard${i}.pbwt > /dev/null 2>/dev/null ) &
  pids+=($!)
done
rc=0
for p in "${pids[@]}"; do wait $p || rc=$?; done
echo "[shards] rep $rep exit code $rc" >&2
