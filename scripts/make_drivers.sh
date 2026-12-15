#!/bin/bash
# make_drivers.sh: writes one RevBayes driver per subset x model x chain.
# Run from the project folder:  bash make_drivers.sh
#

version="v9"

# label:matrix_file
subsets="all_full:data/v9_revised_matrices_Nov_2026/matrix_complete_updated.nex
all_notent:data/v9_revised_matrices_Nov_2026/matrix_notentative_updated.nex
branch_full:data/v9_revised_matrices_Nov_2026/matrix_branch_updated.nex
branch_notent:data/v9_revised_matrices_Nov_2026/matrix_notentativebranch_updated.nex"

mkdir -p scripts/drivers logs output/simple output/relaxed output/checkpoints

base=0
for pair in $subsets; do
  base=$((base + 100))                 # hundreds digit: subset (1-4)
  label=${pair%%:*}
  matrix=${pair#*:}
  for model in simple relaxed; do
    if [ "$model" = "simple" ]; then
      mcmc="scripts/mcmc_mk_shrimp.Rev";  mod=10                          # tens digit 1
    else
      mcmc="scripts/mcmc_mk_shrimp_discretized_multistate.Rev";  mod=20   # tens digit 2
    fi
    for run in 1 2 3; do               # ones digit: chain (1-3)
      name="${model}_${label}_run${run}"
      seed=$((base + mod + run))
      ckpt="output/checkpoints/${name}.state"

      # Resume if RevBayes has already written a checkpoint for this run
      if ls "${ckpt}"* >/dev/null 2>&1; then resume="true"; else resume="false"; fi

      cat > "scripts/drivers/${name}.Rev" <<EOF
seed(${seed})
matrix_file = "${matrix}"
extra = "_${version}_${label}_run${run}"
checkpoint_file = "${ckpt}"
resume = ${resume}
source("${mcmc}")
write("finished", filename="logs/${name}.done")
q()
EOF
    done
  done
done

echo "Wrote $(ls scripts/drivers/*.Rev | wc -l) driver files."
echo "Set to resume from a checkpoint: $(grep -l 'resume = true' scripts/drivers/*.Rev 2>/dev/null | wc -l)"
