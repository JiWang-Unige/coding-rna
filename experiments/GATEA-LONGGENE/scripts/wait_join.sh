#!/bin/bash
# Mac-side waiter for run_join.sh on ont: returns when events.jsonl gains a line, an error appears in the stage logs, or heartbeat (s) elapses.
# usage: wait_join.sh [heartbeat_s=3000] [interval_s=120]
HB=${1:-3000}; IV=${2:-120}
probe() { ssh -o ConnectTimeout=20 ont 'cd /home/ji/coding-rna/outputs/GATEA-JOIN; wc -l < events.jsonl; cat logs/*.err 2>/dev/null | grep -cE "Traceback|Error|Killed|OOM"' 2>/dev/null | tr '\n' ' '; }
start=$(date +%s); p0=$(probe)
while :; do
  sleep $IV
  p=$(probe)
  if [ -n "$p" ] && [ "$p" != "$p0" ]; then echo "changed: $p0 -> $p"; break; fi
  if [ $(( $(date +%s) - start )) -ge $HB ]; then echo "heartbeat: $p"; break; fi
done
ssh -o ConnectTimeout=20 ont 'cd /home/ji/coding-rna/outputs/GATEA-JOIN; tail -3 events.jsonl; ls; nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader'
