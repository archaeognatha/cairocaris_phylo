#!/bin/bash
# pool_trees.sh: for each subset x model, pools the post-burn-in trees from all
# three chains into one file, then writes MAP and MCC trees from the pooled sample.
# Run from the scripts folder after all runs finish: bash scripts/pool_trees.sh

version="v9"
labels="all_full all_notent branch_full branch_notent"
burnin_div=4   # discard the first 1/4 of each chain (same as burnin=0.25)

rev="output/pool_trees.Rev"
: > "$rev"   # start an empty RevBayes script

for label in $labels; do
  for model in simple relaxed; do
    # thin = keep every Nth post-burn-in tree to save memory
    if [ "$model" = "simple" ]; then
      dir="output/simple";  prefix="mk_gamma_simple";         thin=1
    else
      dir="output/relaxed"; prefix="mk_gamma_relaxed"; thin=10
    fi

    # Only pool if all three chains exist
    missing=0
    for run in 1 2 3; do
      [ -e "${dir}/${prefix}_${version}_${label}_run${run}.trees" ] || missing=1
    done
    if [ $missing -eq 1 ]; then
      echo "skip ${model} ${label}: not all three chains present"
      continue
    fi

    pooled="${dir}/${prefix}_${version}_${label}_pooled.trees"
    head -1 "${dir}/${prefix}_${version}_${label}_run1.trees" > "$pooled"   # header row

    for run in 1 2 3; do
      f="${dir}/${prefix}_${version}_${label}_run${run}.trees"
      n=$(( $(wc -l < "$f") - 1 ))                    # number of sampled trees
      # keep the last 3/4, then every ${thin}th tree of those
      tail -n +$(( n / burnin_div + 2 )) "$f" | awk -v t="$thin" '(NR - 1) % t == 0' >> "$pooled"
      echo "${model} ${label} run${run}: ${n} trees, kept every ${thin}th of the last $(( n - n / burnin_div ))"
    done

    cat >> "$rev" <<EOF
print("Pooled: ${pooled}")
tt = readTreeTrace("${pooled}", burnin=0)
mapTree(trace=tt, file="${dir}/mapTree_${model}_${version}_${label}_pooled.tree")
mccTree(trace=tt, file="${dir}/mccTree_${model}_${version}_${label}_pooled.tree")
EOF
  done
done

echo 'q()' >> "$rev"
rb "$rev"
