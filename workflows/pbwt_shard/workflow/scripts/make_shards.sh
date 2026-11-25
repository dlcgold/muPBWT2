#!/usr/bin/env bash
set -euo pipefail
exe=$1; query=$2; workdir=$3; total=$4; n=$5
base=$((total / n)); extra=$((total % n)); start=0
for i in $(seq 0 $((n-1))); do
  size=$base; [ $i -lt $extra ] && size=$((base+1))
  $exe -read $query -subsample $start $size -write $workdir/shard${i}.pbwt > /dev/null 2>&1
  start=$((start+size))
done
