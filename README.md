# cairocaris_phylo

Morphological character matrices, analysis scripts, summary trees, and tree figures from the phylogenetic analyses in:

Frank TM, Waloszek D, González-Ramírez IS, Marshall CR, Tremblay S. *A new fairy-shrimp-like crustacean from the Middle Devonian with implications for early branchiopod evolution and establishment in continental habitats.* (In review.)

The sister-group summary analysis lives in a separate repository: **[ixchelgzlzr/shrimp_sister_groups](https://github.com/ixchelgzlzr/shrimp_sister_groups)** (see [Sister-group summary](#sister-group-summary) below).

---

## Quick start

| I want to… | Go to |
|---|---|
| See the trees reported in the paper | `figures/` (PDFs) or `output/` (Newick/NEXUS tree files) |
| Use or modify the character matrix | `data/` and `data/Character_descriptions.docx` |
| Rerun our analyses exactly | [Reproducing the analyses](#reproducing-the-analyses) |
| Add taxa, recode characters, or try new subsets | [Extending the analyses](#extending-the-analyses) |

All scripts assume you run them **from the repository root** (the folder containing `data/`, `scripts/`, and `output/`).

---

## Repository structure

```
cairocaris_phylo/
├── data/
│   ├── Character_descriptions.docx
│   ├── v9_revised_matrices/                  # main matrices (Bayesian analyses)
│   └── v9_revised_matrices_withHesslandona/  # matrices with Hesslandona unisulcata (parsimony analyses; taxon deactivated in-script)
├── scripts/
│   ├── make_drivers.sh, run_all.sh, pool_trees.sh   # RevBayes pipeline
│   ├── mcmc_mk_shrimp*.Rev, mk*_model_*.Rev         # RevBayes model definitions
│   ├── drivers/                                     # one RevBayes driver per subset × model × chain
│   ├── make_tnt_runs.sh                             # TNT pipeline
│   ├── tnt/                                         # one TNT script per matrix, plus run_all.run
│   └── plot_trees.R, plot_mirror.R                  # figures
├── output/
│   ├── simple/      # Mk + Γ summary trees
│   ├── relaxed/     # relaxed discretized-multistate summary trees
│   ├── parsimony/   # TNT MPTs, strict consensus, GC trees, and TNT logs
│   └── pool_trees.Rev
└── figures/
    ├── Bayesian/{simple,relaxed}/
    ├── Parsimony/
    └── Fig10_mirror_v9.pdf
```

### `data/`

`Character_descriptions.docx` describes all characters, states, and original sources (also provided as Appendix S1 in the paper supplement).

Matrices are given in NEXUS (`.nex`, for RevBayes) and TNT (`.tnt`) formats. Each matrix version supports either the main analysis or a sensitivity test:

| File stem | Taxa | Characters | Purpose |
|---|---|---|---|
| `matrix_complete_updated` | 26 | 82 | Main analysis: all taxa, all characters |
| `matrix_notentative_updated` | 26 | 82 | Characters whose coding in *Cairocaris triremis* is tentative (incl. distal limb lobes and maxillule) recoded as `?` for *C. triremis* |
| `matrix_1foodgroove_updated` | 26 | 81 | Food-groove characters collapsed into a single character; exploratory, not explicitly reported in paper (see note below) |
| `matrix_branch_updated` | 13 | 60 | Branchiopods plus outgroup (*Hutchinsoniella macracantha*) |
| `matrix_notentativebranch_updated` | 13 | 60 | Combines the `branch` and `notentative` reductions |

The two folders differ only in *Hesslandona unisulcata*:

- `v9_revised_matrices/` (26 or 13 taxa) has no *Hesslandona* and is read by the **RevBayes** drivers.
- `v9_revised_matrices_withHesslandona/` holds the three all-taxa matrices with *Hesslandona* included (27 taxa). The **TNT** scripts read these and deactivate *Hesslandona* (`taxcode - Hesslandona_unisulcataia;`) before searching, so the analysed taxon set is the same as in the Bayesian runs. To test the effect of including *Hesslandona*, delete that line from the relevant `.run` file (or the `deactivate` line in `make_tnt_runs.sh`).

**About `matrix_1foodgroove_updated`:** we ran an exploratory parsimony analysis on this matrix but did not report it in the paper beyond general discussion about coding one vs. multiple food groove characters (partially based on much earlier preliminary runs of the analyses only one food groove character), so no output from it is included here. The TNT pipeline still builds and runs it (`scripts/tnt/all_1foodgroove.run`, subset label `all_1foodgroove`), so anyone who wants to explore it can. It has no RevBayes driver; see [Extending the analyses](#extending-the-analyses) to add one.

### `output/`

Summary trees from each analysis.

**Bayesian** (`simple/`, `relaxed/`): file names follow `{mapTree|mccTree}_{model}_v9_{subset}_{run}.tree`, where
- `mapTree` = maximum *a posteriori* tree; `mccTree` = maximum clade credibility tree
- `{model}` = `simple` or `relaxed`
- `{subset}` = `all_full`, `all_notent`, `branch_full`, or `branch_notent` (see table below)
- `{run}` = `run1`–`run3` for each independent MCMC chain, or `pooled` for the combined post-burn-in sample from all three chains. **The `pooled` trees are the ones reported in the paper.**

**Parsimony** (`parsimony/`): for each subset, `{subset}_mpts_and_strict.tre` holds the most parsimonious trees followed by their strict consensus, and `{subset}_GC.tre` holds the consensus with groups present/contradicted (GC) support values as branch labels. `{subset}_tnt.log` is TNT's screen output for each run (tree scores, number of trees retained, and so on).

| Subset label | Matrix |
|---|---|
| `all_full` | `matrix_complete_updated` |
| `all_notent` | `matrix_notentative_updated` |
| `branch_full` | `matrix_branch_updated` |
| `branch_notent` | `matrix_notentativebranch_updated` |
| `all_1foodgroove` | `matrix_1foodgroove_updated` (TNT script only; no output included) |

MCMC log files (`.log`), sampled trees (`.trees`), and posterior samples (`.var`) are not included due to excessive filesize. Tanner Frank (tannermfrank@gmail.com) can provide them upon request, or you can regenerate them using these scripts.

### `figures/`

PDFs of every pooled Bayesian tree and every parsimony GC tree, drawn by `scripts/plot_trees.R`, plus `Fig10_mirror_v9.pdf` (Fig. 10 in the paper: the parsimony GC tree and Bayesian MCC tree for the full matrix, facing each other), drawn by `scripts/plot_mirror.R`.

---

## Reproducing the analyses

### Requirements

- [RevBayes](https://revbayes.github.io/) (command `rb` on your PATH)
- [TNT](https://www.lillo.org.ar/phylogeny/tnt/) v1.6, command-line version
- [R](https://www.r-project.org/) with the `ape` package (figures only)
- A Unix-like shell (macOS or Linux; on Windows, use WSL or run the analyses individually in RevBayes/TNT)

### Bayesian analyses (RevBayes)

We ran two models on each of four matrix subsets, with three independent chains each (24 runs total):

- **simple**: Mk model with Γ-distributed rate variation (`mcmc_mk_shrimp.Rev`; based on the [Revayes tutorial script by Wright et al.](https://revbayes.github.io/tutorials/morph_tree/multistate.html); 60,000 generations)
- **relaxed**: Mk model with discretized multistate rate heterogeneity (`mcmc_mk_shrimp_discretized_multistate.Rev`; based on the [Revayes tutorial script by Wright et al.](https://revbayes.github.io/tutorials/morph_tree/state_frequencies.html); 3,000,000 generations)

Each chain samples every 10 generations. The first 25% of each chain is discarded as burn-in.

**1. Write the driver scripts.** Each driver sets the matrix, random seed (unique per run), output name, and checkpoint file, then calls the model script.

```
bash scripts/make_drivers.sh
```

The drivers in `scripts/drivers/` are included in the repo, so you only need this step if you change the subsets or matrix paths.

**2. Run all chains.** `run_all.sh` runs every unfinished driver, `N` at a time (set `N` at the top of the script to your number of cores minus one or two). The relaxed runs take a long time.

```
mkdir -p logs
nohup bash scripts/run_all.sh > logs/run_all.txt 2>&1 &
```

If anything crashes, rerun `make_drivers.sh` and then `run_all.sh`; finished runs are skipped and interrupted runs resume from their checkpoint.

To run a single chain instead:

```
rb scripts/drivers/simple_all_full_run1.Rev
```

**3. Pool chains and summarize.** After all chains finish, combine the post-burn-in trees from the three chains for each subset × model and write the pooled MAP and MCC trees:

```
bash scripts/pool_trees.sh
```

Before pooling, check convergence and mixing of the `.log` files, e.g. in [Tracer](https://github.com/beast-dev/tracer).

### Parsimony analyses (TNT)

Settings: implied weighting with *k* = 3; New Technology search with 100 random addition sequences combined with the parsimony ratchet, sectorial searches, tree drifting, and tree fusing (`xmult = replic 100 ratchet 10 drift 10 fuse 3`); `rseed 1`. Clade support is given as GC values from 1,000 pseudoreplicates of symmetric resampling (change probability 33%; Goloboff et al. 2003). Outgroups are *Waptia fieldensis* (all-taxa matrices) and *Hutchinsoniella macracantha* (branchiopod matrices).

```
bash scripts/make_tnt_runs.sh     # only needed if you change matrices or settings
tnt                               # start command-line TNT from the repository root, then type:
proc scripts/tnt/run_all.run;
```

`run_all.run` runs all five TNT analyses, including the exploratory `all_1foodgroove` (written to `output/parsimony/all_1foodgroove_*`). To skip it, delete its line from `run_all.run`.

### Figures (R)

```
Rscript scripts/plot_trees.R      # every pooled Bayesian tree and every GC tree → figures/
Rscript scripts/plot_mirror.R     # Fig. 10
```

Display options (which trees to draw, tip order, support thresholds for dimming or collapsing nodes, branch direction) are set in the **Settings** block at the top of each script.

---

## Extending the analyses

The pipeline is designed so that most changes only require editing a matrix and one or two lines in a script.

- **Recode characters or add taxa.** Edit the `.nex` and `.tnt` matrices in `data/` (and keep them in sync with each other and with `Character_descriptions.docx`). If you add taxa, also add them to `tip_order` in `plot_trees.R` and `plot_mirror.R` (and to `fossil_taxa` in `plot_mirror.R` if extinct), or they will sink to the bottom of the figures.
- **Add a new matrix subset.** Add a `label:path` line to the `subsets` list in `make_drivers.sh` (Bayesian) and/or a `label:path:outgroup` line in `make_tnt_runs.sh` (TNT), add the label to `labels` in `pool_trees.sh`, then rerun the steps above. Seeds are assigned by position in the list, so adding a subset to the end leaves existing seeds unchanged.
- **Change the model or MCMC length.** Edit `cycs`, `printgen`, or the sourced model file in `mcmc_mk_shrimp.Rev` or `mcmc_mk_shrimp_discretized_multistate.Rev`. Bump `version` in the shell scripts if you want new outputs to sit alongside ours rather than overwrite them.
- **Change TNT settings.** Edit the heredoc template in `make_tnt_runs.sh` (e.g. `piwe=3` for the concavity constant, or the `xmult` and `resample` lines) and regenerate.
- **Posterior predictive checks.** The `_posterior.var` files written by each run record the full parameter state and can be used to simulate datasets under the fitted model (see the [RevBayes model adequacy tutorial](https://revbayes.github.io/tutorials/)).

---

## Sister-group summary

The summary of previously proposed sister groups of Branchiopoda (reported in the paper's Discussion and supplement) was based on González-Ramírez IS, Deanna R, Smith SD. Late Cretaceous origins for major nightshade lineages from total-evidence timetree analysis. Annals of Botany 2026; 137(6) 2025–2040. 

Data and code are at **[ixchelgzlzr/shrimp_sister_groups](https://github.com/ixchelgzlzr/shrimp_sister_groups)**.

---

## Citation and contact

If you use these data or scripts, please cite the paper above. Questions, requests for MCMC trace files, and bug reports: Tanner Frank (tannermfrank@gmail.com) or open an issue on this repository.

---

*This README was last updated on December 14, 2026.*
