#!/bin/bash
# Load a stage-2 file of qexp_batch into the db, check it, rebuild smf_qexp_short and drop the
# backup tables, in that order, logging to PREFIX.log.  The backups are dropped only if every
# earlier step exited 0.  Writes to the production db: run a dry run first,
#     sage -python -m smf_lmfdb.db_tables.load_qexp PREFIX.json --dry
#
#     load_qexp.sh PREFIX.json LMFDB_ROOT SMF_PARENT [PROCS]
# LMFDB_ROOT: an lmfdb checkout with editor credentials; SMF_PARENT: the directory containing
# smf_lmfdb.  Run it detached (setsid nohup ...), it takes up to an hour for smf_qexp_short.
set -u
F=$1; ROOT=$2; SMF=$3; PROCS=${4:-6}
LOG=${F%.json}.log
SHORT=${F%.json}_short
export PYTHONPATH=$SMF:$ROOT
cd "$ROOT"
run() { echo "== $*" >> "$LOG"; sage -python -m "$@" >> "$LOG" 2>&1; local rc=$?; echo "rc=$rc" >> "$LOG"; return $rc; }
: > "$LOG"
run smf_lmfdb.db_tables.load_qexp "$F" \
  && run smf_lmfdb.db_tables.check_qexp "$F" \
  && run smf_lmfdb.db_tables.fill_qexp_short --datafile "$SHORT" --procs "$PROCS" --apply \
  && run smf_lmfdb.db_tables.cleanup_qexp_backups --apply \
  || echo "STOPPED: a step failed; the backups are kept" >> "$LOG"
echo DONE >> "$LOG"
