#!/bin/bash
# sweep_lfun_rows.sh INDIR OUTDIR: certified L-function rows for every in_*.txt written by
# `sweep_lfun.py inputs`, with the settings of the loaded pilots (40 bits).  On lava.
# Writes OUTDIR/<name>/{e.json,d.log,rows/...} and OUTDIR/summary.txt (one line per form).
# The rows are first written with label index 0; then lfun_index.py numbers the L-functions of
# each prelabel (one level and weight) by their first zero, and those rows are rebuilt with
# --index from the same driver output (the index changes the label only).  A rerun keeps the
# finished rows and reuses an existing e.json.  LFUN / LFUN_ROWS override the paths (default: lava's).
IN=$1; OUT=$2; L=${LFUN:-~/lfun}; ROWS=${LFUN_ROWS:-$L/sweep/lfunc_rows.py}; HERE=$(dirname "$0"); mkdir -p $OUT
rows() {  # rows NAME INDEX
  local n=$1 f=$IN/in_$1.txt D=$OUT/$1
  read lab k j fr < <(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(d['smf_label'], *d['weight'], d['fricke'])" $f.factors.json)
  rm -rf $D/rows
  python3 $ROWS rows --driver $D/e.json --factors $f.factors.json --smf-label $lab \
       --weight $k $j --aut-rep-type G --fricke $fr --accuracy 40 --index $2 --outdir $D/rows > $D/rows.log 2>&1
}
for f in $IN/in_*.txt; do
  n=$(basename $f .txt); n=${n#in_}; D=$OUT/$n
  [ -s $D/rows/lfunc_lfunctions.txt ] && continue
  mkdir -p $D
  [ -s $D/e.json ] || $L/smf_driver_pr40.exe $f $D/e.json --self-dual --target-prec 40 > $D/d.log 2>&1
  rows $n 0
done
python3 $HERE/lfun_index.py $OUT | while read n i; do rows $n $i; done
: > $OUT/summary.txt
for f in $IN/in_*.txt; do
  n=$(basename $f .txt); n=${n#in_}; D=$OUT/$n
  lab=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['smf_label'])" $f.factors.json)
  if [ -s $D/rows/lfunc_lfunctions.txt ]; then st=ok; else st=FAILED; fi
  echo "$lab $st $(tail -1 $D/rows.log)" >> $OUT/summary.txt
done
