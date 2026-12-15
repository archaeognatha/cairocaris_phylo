# plot_mirror.R
# Draws two consensus trees facing each other
#
# Both trees are rotated to the same tip order if possible
#
# Draws: branches, dotted leaders, tip names (daggers for fossils, bold for
# Cairocaris), clade support (weak values dimmed), and scale bar under each
#
# Run from the project folder
#   Terminal:  Rscript scripts/plot_mirror.R
#   RStudio:   setwd("path/to/cairocaris_phylo"); source("scripts/plot_mirror.R")

library(ape)

# ---- Settings ---------------------------------------------------------------
left_file  <- "output/parsimony/all_full_GC.tre"               # TNT GC tree
right_file <- "output/simple/mccTree_simple_v9_all_full_pooled.tree"  # RevBayes MCC tree
out_file   <- "figures/Fig10_mirror_v9.pdf"
outgroup   <- "Waptia_fieldensis"

# Starting priority for the shared tip order (top to bottom). The script keeps
# to this where both trees allow it and reorders only where it has to.
tip_order <- c(
  "Daphnia_magna", "Cyclestheria_hislopi", "Eulimnadia_texana",
  "Lynceus_brachyurus", "Triops_cancriformis", "Almatium_gusevi",
  "Castracollis_wilsonae", "Eubranchipus_grubii", "Branchinecta_brushii",
  "Lepidocaris_rhyniensis", "Cairocaris_triremis", "Rehbachiella_kinnekullensis",
  "Bredocaris_admirabilis", "Vargula_hilgendorfi", "Manawa_staceyi",
  "Skara_anulata", "Derocheilocaris_typicus", "Hutchinsoniella_macracantha",
  "Labidocera_aestiva", "Pleomothra_apletocheles", "Pandalus_borealis",
  "Hemisquilla_ensigera", "Nebalia_brucei", "Nahecaris_stuertzi",
  "Hesslandona_unisulcataia", "Yicaris_dianensis", "Waptia_fieldensis"
)

fossil_taxa <- c("Almatium_gusevi", "Castracollis_wilsonae", "Lepidocaris_rhyniensis",
                 "Cairocaris_triremis", "Rehbachiella_kinnekullensis", "Skara_anulata",
                 "Bredocaris_admirabilis", "Nahecaris_stuertzi",
                 "Yicaris_dianensis", "Waptia_fieldensis")   # get a dagger
bold_taxa   <- "Cairocaris_triremis"                       # bold italic
tip_suffix  <- c(Cairocaris_triremis = " gen. et sp. nov.") # bold, after the name

# Support labels
dim_left  <- 50      # GC values below this are dimmed (0 = dim nothing)
dim_right <- 0.5     # posteriors below this are dimmed
hide_left  <- -Inf   # GC values below this are not drawn at all
hide_right <- 0      # posteriors below this are not drawn at all
dim_col   <- "grey60"

# Scale bars: length in tree units (NULL = no bar)
scale_left  <- 5
scale_right <- 0.2

# ---- Layout (points, measured from Fig. 10 v4) ------------------------------
page_w <- 3951.69; page_h <- 3000
tip_top    <- 121.5          # y of the first tip (Daphnia)
tip_bottom <- 2810         # y of the last tip (Waptia)
extra_gap  <- c(Rehbachiella_kinnekullensis = 0.7)  # extra space below a taxon, in tip spacings
label_x    <- 1973.4         # centre of the tip-name column
left_root_x  <- 71.1;   left_tip_x  <- 1561   # left tree: root, farthest tip
right_root_x <- 3869.7; right_tip_x <- 2502   # right tree: root, farthest tip
scale_left_x  <- 225         # left end of the left scale bar
scale_right_x <- 3688        # right end of the right scale bar
scale_y       <- 761

tip_size     <- 63           # pt (Helvetica sized to match the current label widths)
support_size <- 45           # pt
branch_pt    <- 15           # stroke weights in pt
leader_pt    <- 3.5
scale_pt     <- 4
leader_lty   <- "13"         # dotted
leader_gap   <- 20           # pt between a leader and its tip name
support_gap  <- 6            # pt between a support label and the branches

# ---- Readers (same as plot_trees.R) -----------------------------------------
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
  s <- gsub("\\[&[^\\]]*\\]", "", s, perl = TRUE)
  read.tree(text = s)
}

read_tnt_tree <- function(file) {
  s <- paste(readLines(file, warn = FALSE), collapse = " ")
  s <- sub("^.*?\\btree\\s+\\S+\\s*=\\s*", "", s, perl = TRUE, ignore.case = TRUE)
  s <- gsub("\\[&[^\\]]*\\]", "", s, perl = TRUE)
  s <- sub(";.*$", ";", s)
  s <- gsub("\\s+", "", s)
  s <- sub("\\)/;$", ");", s)
  s <- gsub("/", ":", s, fixed = TRUE)
  read.tree(text = s)
}

# RevBayes files carry "posterior=" annotations; anything else is read as TNT
read_any <- function(file) {
  if (any(grepl("posterior=", readLines(file, warn = FALSE)))) read_revbayes_tree(file)
  else read_tnt_tree(file)
}

reroot <- function(tr, outgroup) {
  og <- which(tr$tip.label == outgroup)
  root_kids <- tr$edge[tr$edge[, 1] == Ntip(tr) + 1, 2]
  if (is.rooted(tr) && length(root_kids) == 2 && og %in% root_kids) return(tr)
  root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
}

prepare <- function(file) {
  tr <- reroot(read_any(file), outgroup)
  if (!is.null(tr$edge.length)) tr$edge.length[tr$edge.length < 0] <- 0
  tr
}

# ---- Shared tip order -------------------------------------------------------
# Tips top to bottom: at each node, children are sorted by summary(key) of
# their tips (min = follow the priority list; mean = follow another tree).
order_tips <- function(tr, key, summary) {
  n <- Ntip(tr)
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  rec <- function(v) {
    if (v <= n) return(v)
    ch <- lapply(kids[[as.character(v)]], rec)
    s  <- vapply(ch, function(t) summary(key[tr$tip.label[t]]), 0)
    unlist(ch[order(s)])
  }
  tr$tip.label[rec(n + 1)]
}

pos_key <- function(ord) {
  k <- setNames(seq_along(ord), ord)
  k[outgroup] <- Inf
  k
}

# Clades of tr that are split up in the order ord (empty = ord fits tr)
broken_clades <- function(tr, ord) {
  pos <- match(tr$tip.label, ord)
  bad <- character(0)
  for (p in prop.part(tr)) {
    if (length(p) < 2 || length(p) == Ntip(tr)) next
    r <- range(pos[p])
    if (diff(r) + 1 != length(p))
      bad <- c(bad, paste(sort(tr$tip.label[p]), collapse = ", "))
  }
  bad
}

# ---- Drawing ----------------------------------------------------------------
lwd_of <- function(pt) pt / 0.75         
cex_of <- function(pt) pt / 12

node_xy <- function(tr, tip_y, root_x, tip_x) {
  n <- Ntip(tr)
  if (is.null(tr$edge.length)) {          # no branch lengths: align the tips
    d <- node.depth(tr, method = 2) - 1
    depth <- max(d) - d
  } else depth <- node.depth.edgelength(tr)
  x <- root_x + depth * (tip_x - root_x) / max(depth)
  # tips sit on their rows; each node is midway (mean) between its children
  y <- numeric(n + tr$Nnode); y[1:n] <- tip_y[tr$tip.label]
  fill <- function(v) {
    if (v <= n) return(y[v])
    kids <- tr$edge[tr$edge[, 1] == v, 2]
    y[v] <<- mean(vapply(kids, fill, 0))
  }
  fill(n + 1)
  list(x = x, y = y, units_per_pt = max(depth) / abs(tip_x - root_x))
}

draw_half <- function(tr, tip_y, label_y, root_x, tip_x, label_edge,
                      fmt, dim_below, hide_below, scale_len, scale_x_end) {
  n  <- Ntip(tr)
  xy <- node_xy(tr, tip_y, root_x, tip_x)
  x <- xy$x; y <- xy$y
  away <- sign(root_x - tip_x)            # direction from the tips toward the root

  # branches: horizontals with flat ends, verticals with square ends to fill corners
  e <- tr$edge
  segments(x[e[, 1]], y[e[, 2]], x[e[, 2]], y[e[, 2]], lwd = lwd_of(branch_pt), lend = "butt")
  for (v in unique(e[, 1])) {
    ky <- y[e[e[, 1] == v, 2]]
    segments(x[v], min(ky), x[v], max(ky), lwd = lwd_of(branch_pt), lend = "square")
  }

  # dotted leaders from each tip to the edge of its name
  for (i in 1:n) {
    lab <- tr$tip.label[i]
    segments(x[i] - away * 4, y[i], label_edge[lab] + away * leader_gap, label_y[lab],
             lwd = lwd_of(leader_pt), lty = leader_lty, lend = "butt")
  }

  # support labels: on the root side of each node, above the branch if the node
  # is the upper (or a middle) child, below it if it is the lower child, so
  # the label sits in the empty corner rather than on a line
  val <- suppressWarnings(as.numeric(tr$node.label))
  root_kids <- e[e[, 1] == n + 1, 2]
  trivial <- if (length(root_kids) == 2 && match(outgroup, tr$tip.label) %in% root_kids)
    setdiff(root_kids, match(outgroup, tr$tip.label)) else integer(0)
  for (v in (n + 2):(n + tr$Nnode)) {
    p <- val[v - n]
    if (is.na(p) || v %in% trivial || p < hide_below) next
    parent <- e[e[, 2] == v, 1]
    sib_y  <- y[e[e[, 1] == parent, 2]]
    below  <- y[v] == max(sib_y) && y[v] != min(sib_y)   # page y grows downward
    dx <- branch_pt / 2 + support_gap
    dy <- branch_pt / 2 + support_gap
    text(x[v] + away * dx, y[v] + if (below) dy else -dy, fmt(p),
         adj = c(if (away < 0) 1 else 0, if (below) 1 else 0),
         cex = cex_of(support_size), col = if (p < dim_below) dim_col else "black")
  }

  # scale bar
  if (!is.null(scale_len)) {
    len_pt <- scale_len / xy$units_per_pt
    x0 <- scale_x_end; x1 <- scale_x_end + if (away < 0) len_pt else -len_pt
    segments(x0, scale_y, x1, scale_y, lwd = lwd_of(scale_pt), lend = "butt")
    text(mean(c(x0, x1)), scale_y + 18, format(scale_len), adj = c(0.5, 1),
         cex = cex_of(support_size))
  }
  invisible(list(x = x, y = y))
}

fmt_pp <- function(p) ifelse(p >= 0.995, ">0.99", sprintf("%.2f", p))
fmt_gc <- function(g) sprintf("%.0f", g)

# ---- Main -------------------------------------------------------------------
L <- prepare(left_file)
R <- prepare(right_file)
if (!setequal(L$tip.label, R$tip.label))
  stop("The two trees have different taxa: ",
       paste(union(setdiff(L$tip.label, R$tip.label), setdiff(R$tip.label, L$tip.label)), collapse = ", "))

key0 <- setNames(match(L$tip.label, tip_order), L$tip.label)
key0[is.na(key0)] <- length(tip_order) + 1
key0[outgroup] <- Inf
ord <- order_tips(L, key0, min)
for (i in 1:25) {                         # alternate until both trees agree
  r_ord <- order_tips(R, pos_key(ord), mean)
  l_ord <- order_tips(L, pos_key(r_ord), mean)
  if (identical(l_ord, r_ord) || identical(l_ord, ord)) { ord <- l_ord; break }
  ord <- l_ord
}
r_ord <- order_tips(R, pos_key(ord), mean)
shared <- identical(r_ord, ord)
if (!shared) {
  warning("No single tip order fits both trees. Right-hand leaders will be angled.\n",
          "Clades of the right tree split by the shared order:\n  ",
          paste(broken_clades(R, ord), collapse = "\n  "), call. = FALSE)
}
message("Tip order (top to bottom):\n  ", paste(ord, collapse = "\n  "))

# tip rows, with extra space after the taxa in extra_gap
gaps <- c(0, cumsum(ifelse(ord[-length(ord)] %in% names(extra_gap),
                           extra_gap[ord[-length(ord)]], 0)))
steps <- (seq_along(ord) - 1) + gaps
row_y <- tip_top + steps * (tip_bottom - tip_top) / max(steps)
label_y <- setNames(row_y, ord)
right_tip_y <- setNames(row_y, r_ord)    # same as label_y when the order is shared

# tip names
shown <- gsub("_", " ", ord)
shown <- ifelse(ord %in% fossil_taxa, paste0("\u2020", shown), shown)
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
pdf(out_file, width = page_w / 72, height = page_h / 72, family = "Helvetica",
    encoding = "WinAnsi.enc", useDingbats = FALSE)
par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", ps = 12)
plot.new()
plot.window(xlim = c(0, page_w), ylim = c(page_h, 0))

fonts <- ifelse(ord %in% bold_taxa, 4, 3)
suffix <- ifelse(ord %in% names(tip_suffix), tip_suffix[ord], "")
w_name <- mapply(function(s, f) strwidth(s, cex = cex_of(tip_size), font = f), shown, fonts)
w_suf  <- ifelse(suffix == "", 0, strwidth(suffix, cex = cex_of(tip_size), font = 2))
x0 <- label_x - (w_name + w_suf) / 2
text(x0, row_y, shown, adj = c(0, 0.5), cex = cex_of(tip_size), font = fonts)
has_suf <- suffix != ""
if (any(has_suf))
  text(x0[has_suf] + w_name[has_suf], row_y[has_suf], suffix[has_suf],
       adj = c(0, 0.5), cex = cex_of(tip_size), font = 2)
left_edge  <- setNames(x0, ord)
right_edge <- setNames(x0 + w_name + w_suf, ord)

draw_half(L, label_y, label_y, left_root_x, left_tip_x, left_edge,
          fmt_gc, dim_left, hide_left, scale_left, scale_left_x)
draw_half(R, right_tip_y, label_y, right_root_x, right_tip_x, right_edge,
          fmt_pp, dim_right, hide_right, scale_right, scale_right_x)

dev.off()
message("\nWrote ", out_file, if (shared) " (tip order shared by both trees)" else "")
