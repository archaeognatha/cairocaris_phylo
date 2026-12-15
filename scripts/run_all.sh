#!/bin/bash
# run_all.sh: runs every unfinished driver, simple models, at most N at once.
# A run counts as finished when logs/<driver name>.done exists (written by the
# driver after the MCMC and consensus trees complete), so rerunning this script
# after a crash skips finished runs.
#
# Launch from the project folder:
#   nohup caffeinate -i bash scripts/run_all.sh > logs/run_all.txt 2>&1 &

N=6   # how many runs at once: your computer's core count minus 1 or 2

mkdir -p logs

todo=""
for f in scripts/drivers/simple_*.Rev scripts/drivers/relaxed_*.Rev; do
  name=$(basename "$f" .Rev)
  if [ -e "logs/${name}.done" ]; then
    echo "skip (finished): $name"
  else
    todo="$todo $f"
  fi
done

echo "Runs to do: $(echo $todo | wc -w)"

# xargs starts runs in list order (simple first), keeping N going at a time.
# ">>" appends, so screen output from before a crash is kept.
printf '%s\n' $todo |
  xargs -P "$N" -I{} sh -c 'rb "$1" >> "logs/$(basename "$1" .Rev).txt" 2>&1 < /dev/null' _ {}

echo "All runs finished."
