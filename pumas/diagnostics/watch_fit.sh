#!/bin/zsh
# Watches the Pumas full fit (03_fit_full_one.jl). Every 60 s:
#   - one notification per 10 Optim iterations seen in the log
#   - when 03_finished.txt appears: final notification (exit code, iterations), then exit
#   - if the fit process is gone and no 03_finished.txt for 2 checks: warn, then exit
R=/Users/jyotheeshwarakshay/pharmacometrics/denosumab-mpbpk/pumas/results
LOG=$R/03_fit_full_one.log
DONE=$R/03_finished.txt
CSV=$R/D_M3_rep001_R29.csv

notify() {  # $1 title, $2 message
  osascript -e "display notification \"$2\" with title \"$1\" sound name \"Glass\""
  echo "$(date '+%H:%M:%S') notified: $1 | $2"
}

# Highest Optim trace iteration in the log (lines: iter, f value, gradient norm)
last_iter() {
  tr -d '\r' < $LOG 2>/dev/null |
    awk '$1 ~ /^[0-9]+$/ && $2 ~ /^[0-9.]+e[+-][0-9]+$/ && $3 ~ /^[0-9.]+e[+-][0-9]+$/ {n = $1} END {print (n == "" ? -1 : n)}'
}

notified=0   # highest multiple of 10 already notified
gone=0
echo "$(date '+%H:%M:%S') watcher started"
while true; do
  it=$(last_iter)
  while (( it >= notified + 10 )); do
    notified=$(( notified + 10 ))
    notify "Pumas fit: iteration $notified" "D rep 1 M3 LaplaceI - log at iteration $it"
  done

  if [[ -f $DONE ]]; then
    code=$(awk '{print $2}' $DONE)
    if [[ -f $CSV ]]; then
      n=$(awk -F, 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "iterations") c = i} NR == 2 {print $c}' $CSV)
      conv=$(awk -F, 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "converged") c = i} NR == 2 {print $c}' $CSV)
      msg="Exit code $code, $n iterations, converged = $conv"
    else
      msg="Exit code $code, no results CSV; last trace iteration $(last_iter)"
    fi
    notify "Pumas fit finished" "$msg"
    exit 0
  fi

  if pgrep -f 'julia.*03_fit_full_one' > /dev/null; then
    gone=0
  else
    gone=$(( gone + 1 ))
    if (( gone >= 2 )); then
      notify "Pumas fit: process gone" "No Julia process and no 03_finished.txt. Last trace iteration $(last_iter)"
      exit 1
    fi
  fi
  sleep 60
done
