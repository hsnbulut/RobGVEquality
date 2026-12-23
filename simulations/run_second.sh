#!/bin/zsh
# Second worker on two cores for the last three families. A cell that is running has a .lock folder; remove it if a run was interrupted.
export GVW="$(cd "$(dirname "$0")" && pwd)" GVNC=2 GVB=199 GVNS=100; cd "$GVW"
for f in exact stress dim; do nice -n 10 Rscript R/17_full.R $f >> results/full_second.log 2>&1; done
echo done > results/second.done
