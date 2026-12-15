#!/bin/bash
# make_tnt_runs.sh: writes one TNT script per matrix, reproducing the GUI
# settings (implied weighting k=3, New Technology search, symmetric resampling),
# plus run_all.run, which runs them one after another.
# Run from the project folder:  bash scripts/make_tnt_runs.sh
#
# Then, in Terminal from the project folder, start command-line TNT and type:
#   proc scripts/tnt/run_all.run;

# label:matrix:outgroup  (no spaces)
subsets="all_full:data/v9_revised_matrices_withHesslandona/matrix_complete_updated.tnt:Waptia_fieldensis
all_notent:data/v9_revised_matrices_withHesslandona/matrix_notentative_updated.tnt:Waptia_fieldensis
all_1foodgroove:data/v9_revised_matrices_withHesslandona/matrix_1foodgroove_updated.tnt:Waptia_fieldensis
branch_full:data/v9_revised_matrices_withHesslandona/matrix_branch_updated.tnt:Hutchinsoniella_macracantha
branch_notent:data/v9_revised_matrices_withHesslandona/matrix_notentativebranch_updated.tnt:Hutchinsoniella_macracantha"

outdir="output/parsimony"
mkdir -p scripts/tnt "$outdir"
: > scripts/tnt/run_all.run

for entry in $subsets; do
  label=$(echo "$entry" | cut -d: -f1)
  matrix=$(echo "$entry" | cut -d: -f2)
  outgroup=$(echo "$entry" | cut -d: -f3)

  # Hesslandona is deactivated in the all-taxa matrices (it isn't in the
  # branchiopod-only ones)
  case "$label" in
    all_*) deactivate="taxcode - Hesslandona_unisulcataia;" ;;
    *)     deactivate="" ;;
  esac

  cat > "scripts/tnt/${label}.run" <<EOF
mxram 1000;
log ${outdir}/${label}_tnt.log;
proc ${matrix};
taxname=;
${deactivate}
outgroup ${outgroup};

piwe=3;
hold 10000;
rseed 1;

xmult = replic 100 ratchet 10 drift 10 fuse 3;

nelsen*;
export - ${outdir}/${label}_mpts_and_strict.tre;

keep 0;
ttags =;
rseed 1;
resample sym probability 33 replications 1000 gc cut 10;
blength *;
ttags );
export - ${outdir}/${label}_GC.tre;
ttags -;

log/;
proc/;
EOF

  echo "proc scripts/tnt/${label}.run;" >> scripts/tnt/run_all.run
  echo "Wrote scripts/tnt/${label}.run"
done

echo "proc/;" >> scripts/tnt/run_all.run
echo "Wrote scripts/tnt/run_all.run"
