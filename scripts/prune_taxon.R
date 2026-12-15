# prune_taxon.R
# Removes one taxon from every sampled tree in the RevBayes .trees files, then
# has RevBayes rebuild per-chain and pooled MAP/MCC trees from the pruned
# samples, so clade posterior probabilities are recalculated without that taxon.
#
# Run from the project folder (the one containing output/), either:
#   Terminal:  Rscript scripts/prune_taxon.R Hesslandona_unisulcataia
#   RStudio:   setwd("path/to/cairocaris_phylo"); source("scripts/prune_taxon.R")
#              (uses the default taxon set below)
#
# Sampling mirrors the original pipeline:
#   - simple chains: every tree kept
#   - relaxed chains: every 10th tree kept (300,000 -> 30,000 per chain)
#   - per-chain MAP/MCC: first 25% of each chain discarded as burn-in
#   - pooled: first 25% of each chain discarded, the rest of all three combined
# Original files are never modified. Requires the 'ape' package.

library(ape)

# ---- Settings ---------------------------------------------------------------
args  <- commandArgs(trailingOnly = TRUE)
taxon <- if (length(args) >= 1) args[1] else "Hesslandona_unisulcataia"

version      <- "v9"
subsets      <- c("all_full", "all_notent", "branch_full", "branch_notent")
burnin_frac  <- 0.25
models <- list(
  simple  = list(dir = "output/simple",  prefix = "mk_gamma",         thin = 1),
  relaxed = list(dir = "output/relaxed", prefix = "mk_gamma_relaxed", thin = 10)
)

# RevBayes: use the copy on PATH, or the standard Mac install location
rb <- Sys.which("rb")
if (rb == "") rb <- "/Applications/RevBayes/bin/rb"

out_base  <- file.path("output", paste0("pruned_", taxon))
rev_lines <- character(0)   # RevBayes commands, collected as we go

# ---- Prune one .trees file --------------------------------------------------
# A RevBayes .trees file is a tab-separated table: a header row, then one row
# per sample with the tree (Newick) in the last column.
prune_file <- function(src, dst, thin) {
  lines  <- readLines(src)
  header <- lines[1]
  rows   <- lines[-1]
  rows   <- rows[seq(1, length(rows), by = thin)]          # thinning

  # Split each row into its columns; the tree is the last one
  cols  <- strsplit(rows, "\t", fixed = TRUE)
  trees <- vapply(cols, function(x) x[length(x)], "")
  trees <- gsub("\\[&index=[0-9]+\\]", "", trees)          # drop RevBayes node labels

  if (!all(grepl(taxon, trees, fixed = TRUE))) return(NULL)  # taxon absent

  phy <- read.tree(text = trees)
  if (inherits(phy, "phylo")) phy <- list(phy)             # single-tree edge case

  # drop.tip removes the taxon and joins the two branches left behind.
  # unroot restores the basal trichotomy RevBayes uses for unrooted trees, in
  # case the removed taxon was attached at the base.
  pruned <- lapply(phy, function(t) unroot(drop.tip(t, taxon)))
  new_trees <- vapply(pruned, function(t) write.tree(t, digits = 6), "")

  # Put the pruned tree back into each row, keeping the other columns
  new_rows <- mapply(function(x, t) paste(c(x[-length(x)], t), collapse = "\t"),
                     cols, new_trees, USE.NAMES = FALSE)
  writeLines(c(header, new_rows), dst)
  list(header = header, rows = new_rows)
}

# ---- Main loop --------------------------------------------------------------
for (model in names(models)) {
  m      <- models[[model]]
  outdir <- file.path(out_base, model)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  for (subset in subsets) {
    chains <- list()

    for (run in 1:3) {
      name <- sprintf("%s_%s_%s_run%d", m$prefix, version, subset, run)
      src  <- file.path(m$dir, paste0(name, ".trees"))
      dst  <- file.path(outdir, paste0(name, ".trees"))

      if (!file.exists(src)) { message("  missing, skipped: ", src); next }

      res <- prune_file(src, dst, m$thin)
      if (is.null(res)) { message("  ", taxon, " not in ", src, "; skipped"); next }

      message(sprintf("%s %s run%d: pruned %d trees -> %s",
                      model, subset, run, length(res$rows), dst))
      chains[[length(chains) + 1]] <- res

      rev_lines <- c(rev_lines,
        sprintf('tt = readTreeTrace("%s", burnin=%s)', dst, burnin_frac),
        sprintf('mapTree(trace=tt, file="%s/mapTree_%s_%s_run%d.tree")', outdir, version, subset, run),
        sprintf('mccTree(trace=tt, file="%s/mccTree_%s_%s_run%d.tree")', outdir, version, subset, run))
    }

    # Pool the three chains: drop the first 25% of each, combine the rest
    if (length(chains) == 3) {
      pooled <- file.path(outdir, sprintf("%s_%s_%s_pooled.trees", m$prefix, version, subset))
      keep <- unlist(lapply(chains, function(ch) {
        n <- length(ch$rows)
        ch$rows[(floor(n * burnin_frac) + 1):n]
      }))
      writeLines(c(chains[[1]]$header, keep), pooled)
      message(sprintf("%s %s: pooled %d post-burn-in trees -> %s",
                      model, subset, length(keep), pooled))

      rev_lines <- c(rev_lines,
        sprintf('print("Pooled: %s")', pooled),
        sprintf('tt = readTreeTrace("%s", burnin=0)', pooled),
        sprintf('mapTree(trace=tt, file="%s/mapTree_%s_%s_pooled.tree")', outdir, version, subset),
        sprintf('mccTree(trace=tt, file="%s/mccTree_%s_%s_pooled.tree")', outdir, version, subset))
    } else if (length(chains) > 0) {
      message(sprintf("  %s %s: only %d chain(s); no pooled trees", model, subset, length(chains)))
    }
  }
}

# ---- Build the consensus trees in RevBayes ----------------------------------
if (length(rev_lines) == 0) stop("Nothing to summarize.")

rev_file <- file.path(out_base, "summarize.Rev")
writeLines(c(rev_lines, "q()"), rev_file)
message("\nRunning RevBayes on ", rev_file, " ...")

if (file.exists(rb)) {
  system2(rb, rev_file)
  message("\nDone. Pruned trees and consensus trees are in ", out_base, "/")
} else {
  message("RevBayes not found. Run it yourself from the project folder:  rb ", rev_file)
}
