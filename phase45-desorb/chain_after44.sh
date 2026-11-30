#!/bin/bash
# Launch Phase 45 once Phase 44 is done and no lmp is running.
until grep -q "^Done" /home/ticeh/md-project/06-thin-films/phase44-zds/logs/run_zds44.out 2>/dev/null && [ "$(pgrep -c -x lmp)" -eq 0 ]; do sleep 60; done
/home/ticeh/md-project/06-thin-films/phase45-desorb/run_desorb45.sh
