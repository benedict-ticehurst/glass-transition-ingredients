#!/bin/bash
cd "$(dirname "$0")"
tail -n 3 logs/run_thin40.out 2>/dev/null
echo "h3 films equilibrated: $(ls data/equil_h3_s*.data 2>/dev/null | wc -l)/24"
echo "coolings done: $(ls data/glass_h*_s*.data 2>/dev/null | wc -l)/64"
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
