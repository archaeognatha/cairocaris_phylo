# cairocaris_phylo

Morphological character matrices, analysis scripts, and summary trees from the phylogenetic analyses in:

Frank TM, Waloszek D, González-Ramírez IS, Marshall CR, Tremblay S. *A new fairy-shrimp-like crustacean from the Middle Devonian with implications for early branchiopod evolution and establishment in continental habitats.* (In review.)

## Repository structure

### `data/`
- `Character_descriptions.docx` — Document describing the characters used in the analyses and their original sources. Also provided in the paper supplement.

Morphological character matrices in NEXUS (`.nex`) and TNT (`.tnt`) formats. Multiple versions are provided to support the main analysis and sensitivity tests:

- `matrix_complete.*` — full 27-taxon, 82-character matrix
- `matrix_unambig.*` — full matrix with 4 characters (21,22,31,33) coded as '?' for *Cairocaris triremis* due to uncertainty
- `matrix_notergo.*` — full matrix with the tergopleural lobes character excluded
- `matrix_unambnoterg.*` — combines the `unambig` and `notergo` reductions
- `matrix_branch.*` — matrix pruned to branchiopods (plus outgroup) for the branchiopod-focused analyses
- `matrix_branch_noCairo.*` — branchiopod-only matrix with *C. triremis* excluded

### `scripts/`
RevBayes scripts for the Bayesian analyses:

- `mcmc_mk_shrimp.Rev` — driver for the simple Mk + Γ analysis
- `mcmc_mk_shrimp_discretized_multistate.Rev` — driver for the relaxed discretized-multistate analysis
- `mk_model_tree.Rev` — tree model
- `mk_model_gamma.Rev` — Mk substitution model with Γ-distributed rate variation
- `mkv_model_gamma_discretized_multistate_mvScale.Rev` — substitution model for relaxed analysis

### `output/`
Summary trees from each analysis. File names follow the pattern `{mapTree|mccTree}_v8_{matrix_version}_{run}.tree`, where `mapTree` is the maximum *a posteriori* topology, `mccTree` is the maximum clade credibility tree, and `_a` / `_b` denote independent MCMC replicates.

- `bayes_simple/` — simple Mk + Γ results
- `bayes_relaxed/` — relaxed discretized-multistate results
- `parsimony/` — TNT parsimony results (NEXUS files with embedded tree blocks); branch labels are GC support values

Trace files from our MCMC runs are not included in this repository due to prohibitive file size. Tanner Frank (tannermfrank@gmail.com) will provide them upon request.

## Reproducing the analyses

### Bayesian analyses (RevBayes)

The Bayesian analyses require [RevBayes](https://revbayes.github.io/). From the repository root:

```
rb scripts/mcmc_mk_shrimp.Rev
```

or

```
rb scripts/mcmc_mk_shrimp_discretized_multistate.Rev
```

Update the `setwd()` line at the top of each driver script to point to your local copy of the repository. Log files, tree samples, and summary trees will be written to `output/`.

### Parsimony analyses (TNT)

The parsimony analyses were run in TNT v1.6 (Goloboff 1993) using the `.tnt` matrices in `data/`, with the following settings:

- Implied character weighting with *k* = 3
- Tree search: 100 random addition sequences combined with parsimony ratchet, sectorial searches, tree drifting, and tree fusing
- Clade support: groups present/contradicted (GC) values from 1000 pseudoreplicates of symmetric resampling (change probability 33%; Goloboff et al. 2003)

---

*This readme was last updated on May 15, 2026.*