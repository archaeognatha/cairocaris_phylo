# plot_trees.R
# Draws RevBayes MAP/MCC trees in output/ (including pruned_* folders) and
# TNT GC trees in output/parsimony/ as PDFs in a consistent style.
#
# Run from the project folder (the one containing output/):
#   Terminal:  Rscript scripts/plot_trees.R
#   RStudio:   setwd("path/to/cairocaris_phylo"); source("scripts/plot_trees.R")
# Output: figures/Bayesian/relaxed/, figures/Bayesian/simple/, figures/Parsimony/

library(ape)

# ---- Settings ---------------------------------------------------------------
version  <- "v9"

# Which trees to draw: a file is drawn if its path matches ANY of these
# patterns. ".*" draws everything.
include <- "^output/(simple|relaxed)/.*_pooled\\.tree$" # all pooled trees 

# Which TNT trees to draw (files in output/parsimony/ ending in _GC.tre).
# ".*" draws all of them.
include_parsimony <- ".*"

# Outgroup: Hutchinsoniella for branchiopod-only subsets, Waptia otherwise
outgroup_for <- function(file) {
  if (grepl("branch_", basename(file))) "Hutchinsoniella_macracantha" else "Waptia_fieldensis"
}

# Rotation priority, top to bottom. At every node, the branch
# containing the taxon highest on this list is drawn on top. Since Daphnia is
# first, Branchiopoda is always on top. Taxa missing from a tree are ignored;
# unlisted taxa sink toward the bottom; the outgroup is always at the bottom.
tip_order <- c(
  "Daphnia_magna", "Cyclestheria_hislopi", "Eulimnadia_texana",
  "Lynceus_brachyurus", "Triops_cancriformis", "Almatium_gusevi",
  "Castracollis_wilsonae", "Eubranchipus_grubii", "Branchinecta_brushii",
  "Lepidocaris_rhyniensis", "Cairocaris_triremis", "Rehbachiella_kinnekullensis",
  "Vargula_hilgendorfi", "Manawa_staceyi", "Skara_anulata",
  "Derocheilocaris_typicus", "Labidocera_aestiva", "Hutchinsoniella_macracantha",
  "Bredocaris_admirabilis", "Pleomothra_apletocheles", "Pandalus_borealis",
  "Hemisquilla_ensigera", "Nebalia_brucei", "Nahecaris_stuertzi",
  "Hesslandona_unisulcataia", "Yicaris_dianensis", "Waptia_fieldensis"
)

bold_taxa   <- "Cairocaris_triremis"   # drawn in bold italic
direction   <- "rightwards"            # "leftwards" = root on the right, as in
                                       # the Bayesian half of Fig. 10
min_pp      <- 0                       # hide node labels below this posterior
dim_pp      <- 0.5                     # draw posteriors below this in dim_col
                                       # (0 = dim nothing)
collapse_below <- 0                   # collapse nodes with posterior below this
                                       # into polytomies (0 = collapse nothing)

# Parsimony (TNT) trees: GC values are 0-100
direction_parsimony <- "rightwards"    # root on the left, as in Fig. 10
min_gc            <- 0                 # hide GC labels below this
dim_gc            <- 50                # draw GC values below this in dim_col
collapse_below_gc <- 0                 # collapse nodes with GC below this
dim_col     <- "grey60"                # colour for weakly supported values
label_gap   <- 0.02                    # inches between a support label and branches
branch_lwd  <- 4                       # branch thickness
tip_cex     <- 1.0                     # tip label size
node_cex    <- 0.75                    # posterior label size
page_width  <- 8                       # inches; height scales with taxon count

# ---- Read a RevBayes tree, keeping posteriors as node labels ----------------
# RevBayes writes each internal node as  )[&index=..]:length[&posterior=..]
# This turns that into  )posterior:length , which ape reads as a node label,
# and strips all other [&...] annotations.
read_revbayes_tree <- function(file) {
  lines <- readLines(file, warn = FALSE)
  line  <- grep("^\\s*tree\\s", lines, value = TRUE, ignore.case = TRUE)[1]
  s <- sub("^\\s*tree\\s+\\S+\\s*=\\s*", "", line, ignore.case = TRUE)
  s <- gsub("\\[&[RU]\\]", "", s)

  pat <- "\\)(\\[&[^\\]]*\\])?(:[-0-9.eE]+)?(\\[&[^\\]]*\\])?"
  m <- gregexpr(pat, s, perl = TRUE)
  regmatches(s, m) <- list(vapply(regmatches(s, m)[[1]], function(tok) {
    pp <- regmatches(tok, regexpr("posterior=[0-9.eE+-]+", tok))
    bl <- regmatches(tok, regexpr(":[-0-9.eE]+", tok))
    paste0(")", if (length(pp)) sub("posterior=", "", pp) else "",
           if (length(bl)) bl else "")
  }, ""))
  s <- gsub("\\[&[^\\]]*\\]", "", s, perl = TRUE)   # remaining tip annotations

  read.tree(text = s)
}

# ---- Rotate and collapse ----------------------------------------------------
# Rewrites the tree from the root down. At each node:
#   - children with posterior < collapse_below are dissolved: their own children
#     attach to this node instead (a polytomy), and the dissolved branch's
#     length is added to theirs, so root-to-tip distances are unchanged
#   - children are ordered so the one containing the highest-priority taxon
#     (see tip_order) is drawn on top
rotate_and_collapse <- function(tr, outgroup, cutoff) {
  has_len <- !is.null(tr$edge.length)
  if (!has_len) tr$edge.length <- rep(0, nrow(tr$edge))
  n    <- Ntip(tr)
  root <- n + 1
  pp   <- suppressWarnings(as.numeric(tr$node.label))
  kids <- split(seq_len(nrow(tr$edge)), tr$edge[, 1])   # edge rows by parent node

  # Priority of each tip: position in tip_order; unlisted after; outgroup last
  rank <- match(tr$tip.label, tip_order)
  rank[is.na(rank)] <- length(tip_order) + 1
  rank[tr$tip.label == outgroup] <- Inf
  clade_rank <- function(v) {
    if (v <= n) return(rank[v])
    min(vapply(tr$edge[kids[[as.character(v)]], 2], clade_rank, 0))
  }

  # Children of node v after dissolving weakly supported internal children
  expand <- function(v, add) {
    out <- list()
    for (e in kids[[as.character(v)]]) {
      ch  <- tr$edge[e, 2]
      len <- tr$edge.length[e] + add
      weak <- ch > n && v != root && !is.na(pp[ch - n]) && pp[ch - n] < cutoff
      if (weak) out <- c(out, expand(ch, len))
      else      out <- c(out, list(list(node = ch, len = len)))
    }
    out
  }

  # Write node v (and everything below it) as Newick text
  write_node <- function(v, len) {
    len_txt <- if (is.null(len) || !has_len) "" else paste0(":", formatC(len, format = "g", digits = 8))
    if (v <= n) return(paste0(tr$tip.label[v], len_txt))
    ch <- expand(v, 0)
    r  <- vapply(ch, function(x) clade_rank(x$node), 0)
    ch <- ch[order(r, decreasing = TRUE)]   # ape draws the last child on top
    lab <- if (is.na(pp[v - n])) "" else tr$node.label[v - n]
    inner <- vapply(ch, function(x) write_node(x$node, x$len), "")
    paste0("(", paste(inner, collapse = ","), ")", lab, len_txt)
  }

  read.tree(text = paste0(write_node(root, NULL), ";"))
}

# ---- Root, rotate, tidy -----------------------------------------------------
# edgelabel = TRUE keeps each support value with its clade when the root moves.
# Trees already rooted on the outgroup (TNT output) are left as they are.
reroot <- function(tr, outgroup) {
  og <- which(tr$tip.label == outgroup)
  root_kids <- tr$edge[tr$edge[, 1] == Ntip(tr) + 1, 2]
  if (is.rooted(tr) && length(root_kids) == 2 && og %in% root_kids) return(tr)
  root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
}

prepare_tree <- function(tr, outgroup, cutoff) {
  if (!outgroup %in% tr$tip.label) stop("Outgroup ", outgroup, " not in tree")
  tr <- reroot(tr, outgroup)

  tr <- rotate_and_collapse(tr, outgroup, cutoff)

  # MAP/MCC branch lengths can come out very slightly negative; draw them as 0
  if (!is.null(tr$edge.length)) {
    neg <- tr$edge.length < 0
    if (any(neg)) message("    ", sum(neg), " negative branch length(s) drawn as 0")
    tr$edge.length[neg] <- 0
  }
  tr
}

# Map each node label to its clade, so labels survive rotation unambiguously
clade_labels <- function(tr) {
  pp <- suppressWarnings(as.numeric(tr$node.label))
  setNames(pp, vapply(prop.part(tr), function(x) paste(sort(tr$tip.label[x]), collapse = "|"), ""))
}

fmt_pp <- function(p) ifelse(p >= 0.995, ">0.99", sprintf("%.2f", p))
fmt_gc <- function(g) sprintf("%.0f", g)

# ---- Read a TNT tree, keeping GC values as node labels -----------------------
# TNT's export writes NEXUS with the GC tree first ("tree tagged_tree = [&U] (...);")
# and GC values as node labels, which ape reads directly. Only the first tree
# is used; TNT also writes an untagged copy after it.
read_tnt_tree <- function(file) {
  s <- paste(readLines(file, warn = FALSE), collapse = " ")
  s <- sub("^.*?\\btree\\s+\\S+\\s*=\\s*", "", s, perl = TRUE, ignore.case = TRUE)
  s <- gsub("\\[&[^\\]]*\\]", "", s, perl = TRUE)
  s <- sub(";.*$", ";", s)

  # With branch lengths, TNT writes each tag as "GC/length" (tips: "name /length",
  # root: ")/"). Turn that into standard Newick "GC:length".
  s <- gsub("\\s+", "", s)
  s <- sub("\\)/;$", ");", s)
  s <- gsub("/", ":", s, fixed = TRUE)
  read.tree(text = s)
}

# ---- Draw one tree ----------------------------------------------------------
draw_tree <- function(tr, pdf_file, title, outgroup, direction = "rightwards",
                      fmt = fmt_pp, min_label = 0, dim_below = 0) {
  cladogram <- is.null(tr$edge.length)   # TNT trees: no branch lengths
  n      <- length(tr$tip.label)
  height <- 0.32 * n + 1.2
  fonts  <- ifelse(tr$tip.label %in% bold_taxa, 4, 3)   # 3 italic, 4 bold italic
  shown  <- tr
  shown$tip.label <- gsub("_", " ", tr$tip.label)

  dir.create(dirname(pdf_file), recursive = TRUE, showWarnings = FALSE)
  pdf(pdf_file, width = page_width, height = height, family = "Helvetica",
      useDingbats = FALSE)
  par(mar = c(1, 1, 1.5, 1))

  # Leave room for the tip labels: measure the widest one (in inches) and
  # stretch the x axis so the tree takes up the rest of the page width
  depth  <- if (cladogram) max(node.depth(tr)) - 1 else max(node.depth.edgelength(tr))
  lab_in <- max(strwidth(shown$tip.label, units = "inches", cex = tip_cex, font = 4))
  frac   <- min(0.6, (lab_in + 0.25) / (page_width - 0.4))
  xlim   <- c(if (direction == "rightwards") -0.05 * depth else 0, depth / (1 - frac))

  plot.phylo(shown, direction = direction, edge.width = branch_lwd,
             use.edge.length = !cladogram,
             font = fonts, cex = tip_cex, align.tip.label = TRUE,
             label.offset = 0.01 * depth, x.lim = xlim,
             y.lim = c(-0.6, n + 0.3), no.margin = FALSE)

  # Support labels on internal nodes. Skipped: the root, and the node holding
  # everything except the outgroup (its support is always 100% once the tree
  # is rooted on the outgroup, so it says nothing).
  pp    <- suppressWarnings(as.numeric(tr$node.label))
  nodes <- (n + 1):(n + tr$Nnode)
  og    <- match(outgroup, tr$tip.label)
  root_kids <- tr$edge[tr$edge[, 1] == n + 1, 2]
  trivial <- if (length(root_kids) == 2 && og %in% root_kids) setdiff(root_kids, og) else 0
  keep  <- !is.na(pp) & pp >= min_label & nodes != n + 1 & nodes != trivial

  # Each label goes on the root side of its node, in the corner that has no
  # lines in it: above the incoming branch if the node is the upper (or a
  # middle) child, below it if the node is the lower child. Offsets are in
  # inches (half the branch width plus label_gap), converted to plot units.
  lp  <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  usr <- par("usr"); pin <- par("pin")
  off <- branch_lwd / 96 / 2 + label_gap
  dx  <- off * diff(usr[1:2]) / pin[1]
  dy  <- off * diff(usr[3:4]) / pin[2]
  away <- if (direction == "leftwards") 1 else -1      # toward the root
  for (v in nodes[keep]) {
    p      <- pp[v - n]
    parent <- tr$edge[tr$edge[, 2] == v, 1]
    sib_y  <- lp$yy[tr$edge[tr$edge[, 1] == parent, 2]]
    below  <- lp$yy[v] == min(sib_y) && lp$yy[v] != max(sib_y)
    text(lp$xx[v] + away * dx, lp$yy[v] + if (below) -dy else dy, fmt(p),
         adj = c(if (away < 0) 1 else 0, if (below) 1 else 0), cex = node_cex,
         col = if (p < dim_below) dim_col else "black")
  }

  # Scale bar below the bottom tip, at the root end of the tree
  if (!cladogram) {
    bar_x <- if (direction == "leftwards") xlim[2] - depth * 0.15 else 0
    add.scale.bar(x = bar_x, y = -0.2, lwd = 2, cex = 0.8)
  }
  mtext(title, side = 3, line = 0.2, adj = 0, cex = 0.7, col = "grey40")
  dev.off()
}

# ---- Check labels stayed with their clades ----------------------------------
check_labels <- function(tr0, tr, outgroup, f) {
  before <- clade_labels(reroot(tr0, outgroup))
  after  <- clade_labels(tr)
  common <- intersect(names(before), names(after))
  if (!isTRUE(all.equal(before[common], after[common])))
    warning("Support labels moved between clades in ", f, call. = FALSE)
}

# ---- Bayesian trees ----------------------------------------------------------
files <- list.files("output", recursive = TRUE, full.names = TRUE,
                    pattern = paste0("^(map|mcc)Tree_", version, "_.*\\.tree$"))
files <- files[Reduce(`|`, lapply(include, grepl, x = files))]
message("Bayesian: drawing ", length(files), " trees:\n  ", paste(files, collapse = "\n  "), "\n")

for (f in files) {
  message(f)
  og  <- outgroup_for(f)
  tr0 <- read_revbayes_tree(f)
  tr  <- prepare_tree(tr0, og, collapse_below)
  check_labels(tr0, tr, og, f)

  model <- if (grepl("/relaxed/", f)) "relaxed" else "simple"
  name  <- sub("\\.tree$", paste0("_", model, ".pdf"), basename(f))
  if (grepl("pruned_", f)) name <- sub("\\.pdf$", "_pruned.pdf", name)
  draw_tree(tr, file.path("figures", "Bayesian", model, name), name, og,
            direction = direction, fmt = fmt_pp, min_label = min_pp,
            dim_below = dim_pp)
}

# ---- Parsimony trees ---------------------------------------------------------
pfiles <- list.files("output/parsimony", full.names = TRUE, pattern = "_GC\\.tre$")
pfiles <- pfiles[Reduce(`|`, lapply(include_parsimony, grepl, x = pfiles))]
message("\nParsimony: drawing ", length(pfiles), " trees:\n  ", paste(pfiles, collapse = "\n  "), "\n")

for (f in pfiles) {
  message(f)
  og  <- outgroup_for(f)
  tr0 <- read_tnt_tree(f)
  tr  <- prepare_tree(tr0, og, collapse_below_gc)
  check_labels(tr0, tr, og, f)

  name <- sub("\\.tre$", ".pdf", basename(f))
  draw_tree(tr, file.path("figures", "Parsimony", name), name, og,
            direction = direction_parsimony, fmt = fmt_gc, min_label = min_gc,
            dim_below = dim_gc)
}

message("\nDone: ", length(files), " Bayesian and ", length(pfiles),
        " parsimony PDFs in figures/")
