#!/bin/bash
cd "$(dirname "$0")"; cat logs/run_brush47.out 2>/dev/null; echo "running lmp: $(pgrep -c -x lmp)"
echo "equilibrated: $(ls data/equil_g*.data 2>/dev/null | wc -l) / 48; brush coolings: $(ls data/glass_g*_[mf].data 2>/dev/null | wc -l) / 96; controls: $(ls data/glass_ctl_*.data 2>/dev/null | wc -l) / 12"
