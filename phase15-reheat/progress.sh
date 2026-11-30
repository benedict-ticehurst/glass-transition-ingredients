#!/bin/bash
# Phase 15 progress: windows done on the heating (_h) and cooling (_c) legs per running job.
cd "$(dirname "$0")"
n=0
for f in logs/log.*_Tr*; do
  [ -e "$f" ] || continue; o=${f#logs/log.}
  if [ -s data/glass_$o.data ]; then n=$((n+1)); continue; fi
  printf "%-24s heat %3s  cool %3s windows\n" "$o" "$(cat data/cool_${o}_h.dat 2>/dev/null | grep -vc "^#")" "$(cat data/cool_${o}_c.dat 2>/dev/null | grep -vc "^#")"
done
echo "done: $n/36   lmp running: $(pgrep -c lmp)"
