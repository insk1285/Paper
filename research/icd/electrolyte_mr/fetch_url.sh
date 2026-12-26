#!/bin/bash
# $1 url  $2 label  $3 rsid-list file  $4 rsid column (1-based)
U=$1; lab=$2; rsf=$3; col=$4; d=/tmp/w/rep/$lab; mkdir -p $d; cd $d
T=$(curl -sSI --retry 5 --retry-all-errors --max-time 40 "$U" | awk 'tolower($1)=="content-length:"{print $2}' | tr -d '\r' | tail -1)
[ -z "$T" ] && { echo "$lab: no content-length"; exit 1; }
C=12000000; n=0; s=0
while [ $s -lt $T ]; do
  e=$((s+C-1)); [ $e -ge $T ] && e=$((T-1)); nn=$(printf %03d $n); w=$((e-s+1))
  if [ ! -f p$nn ] || [ "$(stat -c%s p$nn 2>/dev/null)" != "$w" ]; then
    ( for i in $(seq 30); do curl -sS --retry 2 --retry-all-errors -r $s-$e -o p$nn "$U"; [ "$(stat -c%s p$nn 2>/dev/null)" = "$w" ] && exit 0; sleep 1; done; echo "FAIL $lab $nn" ) &
  fi
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do sleep 0.3; done
  s=$((e+1)); n=$((n+1))
done
wait
cat $(ls p* | sort) > all.gz && gzip -t all.gz || { echo "$lab BAD gzip"; exit 1; }
zcat all.gz | awk -F'\t' -v c=$col 'NR==FNR{k[$1]=1;next} FNR==1{print "#"$0;next} ($c in k){print}' "$rsf" - > /tmp/w/rep/$lab.rows
wc -l /tmp/w/rep/$lab.rows; rm -f p* all.gz; echo "$lab done"
