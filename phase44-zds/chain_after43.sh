#!/bin/bash
# Launch Phase 44 once Phase 43 is done and no lmp is running (never two queues at once).
until grep -q "^Done" /home/ticeh/md-project/06-thin-films/phase43-rate/logs/run_rate43.out && [ "$(pgrep -c -x lmp)" -eq 0 ]; do sleep 60; done
/home/ticeh/md-project/06-thin-films/phase44-zds/run_zds44.sh
