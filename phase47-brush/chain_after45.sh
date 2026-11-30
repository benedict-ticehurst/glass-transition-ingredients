#!/bin/bash
# Launch Phase 47 once Phase 45 is done and no lmp is running (never two queues at once).
until grep -q "^Done" /home/ticeh/md-project/06-thin-films/phase45-desorb/logs/run_desorb45.out && [ "$(pgrep -c -x lmp)" -eq 0 ]; do sleep 60; done
/home/ticeh/md-project/06-thin-films/phase47-brush/run_brush47.sh
