#!/bin/bash
# Progress of a session:  bash status.sh S1
SESSION=${1:-S1}
R="$(dirname "$0")/../results/$SESSION"
echo "== Slurm"; squeue --me
[ -d "$R" ] || { echo "no results/$SESSION yet"; exit 0; }
echo "== references built:   $(ls "$R"/*.qpy 2>/dev/null | wc -l) / 26"
echo "== references run:     $(ls "$R"/raw/*.json 2>/dev/null | wc -l) / 26"
echo "== errors (should be 0): $(grep -c -E '"step": "(error|gave_up|recover_failed)"' "$R"/run_log.jsonl 2>/dev/null)"
echo "== calibration sets used:"; grep -o 'calibration_set_id": "[^"]*"' "$R"/run_log.jsonl 2>/dev/null | sort | uniq -c
echo "== last events:"; tail -n 3 "$R"/run_log.jsonl 2>/dev/null | cut -c1-160
grep -q session_finished "$R"/run_log.jsonl 2>/dev/null && echo "== SESSION FINISHED" && [ -f "$R/report.md" ] && echo "report: results/$SESSION/report.md"
