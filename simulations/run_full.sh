#!/bin/zsh
# Full study of the adjusted permutation test. Finished cells are skipped, so the script can be restarted at any time.
export GVW="$(cd "$(dirname "$0")" && pwd)" GVNC=6 GVB=199 GVNS=100; cd "$GVW"
for f in arch contam ell extra drift cover groups dim exact stress; do Rscript R/17_full.R $f >> results/full.log 2>&1; done
echo done > results/full.done
