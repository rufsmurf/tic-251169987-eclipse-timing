#!/bin/sh
# Reproduce: download 15x15 TESScut cutouts, extract, fit, compare. Raw data kept in /tmp/tessrep.
set -e; W=/tmp/tessrep; C=$(dirname "$0"); mkdir -p $W/out
for s in 18 58 85 86; do mkdir -p $W/d$s; curl -sS -L -o $W/s$s.zip "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=15&x=15&sector=$s"; (cd $W/d$s && unzip -o -q ../s$s.zip); done
python3 -I $C/extract.py $W $W/out
python3 -I $C/fit_times.py $W/out $W/out/times_diff_gg.csv diff gg default
python3 -I $C/analyze.py $W/out/times_diff_gg.csv $C/../../input/tess-minima.csv v
# variants: aperture {c3x3,c1,diffw}, template trap, qmode strict, window half-width 0.22/0.40 d (see analyze output)
