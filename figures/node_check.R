suppressPackageStartupMessages({
  library(dowser)
  library(ape)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(parallel)
})

# ---- arguments ---------------------------------------------------------------

parse_node_args <- function(args){
  opts <- list(
    truth_tree = ".../.../all_simplified_trees.nex",
    truth_internal = ".../.../all_internal_nodes_airr.tsv",
    truth_tips = ".../.../all_samples_airr.tsv",
    hl = ".../.../collapse_off/HL_refit_uca_hlclones.rds",
    h = ".../.../collapse_off/H_refit_uca_hclones.rds",
    l = ".../.../collapse_off/L_refit_uca_lclones.rds",
    out = ".../.../node_check/results", nproc = 1L,
    plot_only = FALSE)
  
  if("--plot-only" %in% args){
    opts$plot_only <- TRUE
    args <- args[args != "--plot-only"]
  }
  
  i <- 1
  while(i <= length(args)){
    key <- args[i]
    val <- args[i + 1]
    
    if(is.na(val)) stop("missing value for ", key)
    
    switch(key,
           "--truth-tree" = opts$truth_tree <- val,
           "--truth-internal" = opts$truth_internal <- val,
           "--truth-tips" = opts$truth_tips <- val,
           "--hl" = opts$hl <- val,
           "--h" = opts$h <- val,
           "--l" = opts$l <- val,
           "--out" = opts$out <- val,
           "--nproc" = opts$nproc <- as.integer(val),
           stop("unknown argument ", key))
    
    i <- i + 2
  }
  opts
}

strip_chain <- function(x) sub("_(heavy|light)$", "", x)

chain_of <- function(x) sub("^.*_(heavy|light)$", "\\1", x)

true_clone_of <- function(x) sub("_.*$", "", x)

recon_chains <- list(H = "heavy", L = "light", HL = c("heavy", "light"))

hamming <- function(recon, truth){
  if(length(recon) == 0 || length(truth) == 0 || is.na(recon) || is.na(truth)){
    return(c(hamming = NA_integer_, seq_length = NA_integer_))
  }
  n <- max(nchar(recon), nchar(truth))
  recon <- toupper(alakazam::padSeqEnds(recon, len = n, pad_char = "N", mod3 = FALSE))
  truth <- toupper(alakazam::padSeqEnds(truth, len = n, pad_char = "N", mod3 = FALSE))
  a <- strsplit(recon, "")[[1]]
  b <- strsplit(truth, "")[[1]]
  ok <- a %in% c("A", "C", "G", "T") & b %in% c("A", "C", "G", "T")
  # mismatches at sites that are A/C/G/T in both; normalized by the full
  # (padded) aligned sequence length
  c(hamming = sum(a[ok] != b[ok]), seq_length = n)
}

name_chains <- function(s, recon_chain){
  s <- unlist(s)
  if(length(s) == 0) return(NULL)
  if(recon_chain == "H") return(c(heavy = unname(s[1])))
  if(recon_chain == "L") return(c(light = unname(s[1])))
  if(!is.null(names(s)) && "IGH" %in% names(s) && length(s) == 2){
    return(c(heavy = unname(s["IGH"]), light = unname(s[names(s) != "IGH"])))
  }
  if(length(s) == 2) return(c(heavy = unname(s[1]), light = unname(s[2])))
  warning("could not split HL node sequence into heavy/light")
  NULL
}

node_seq <- function(clones, tree, node, recon_chain){
  s <- tryCatch(getNodeSeq(clones, node = node, tree = tree, gaps = TRUE),
                error = function(e){
                  warning(tree$name, " node ", node, ": ", conditionMessage(e))
                  NULL
                })
  name_chains(s, recon_chain)
}

tip_descendants <- function(tree){
  ntip <- length(tree$tip.label)
  desc <- vector("list", ntip + tree$Nnode)
  for(i in seq_len(ntip)) desc[[i]] <- i
  po <- reorder(tree, "postorder")$edge
  for (k in seq_len(nrow(po))){
    desc[[po[k, 1]]] <- c(desc[[po[k, 1]]], desc[[po[k, 2]]])
  }
  desc
}

jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

read_true_trees <- function(tree_path){
  lines <- readLines(tree_path)
  lines <- grep("^\\s*tree\\s", lines, ignore.case = TRUE, value = TRUE)
  newick <- sub("^[^=]*=\\s*", "", gsub("\\[&[^]]*\\]", "", lines))
  trees <- lapply(newick, function(x) ape::read.tree(text = x))
  ids <- sapply(trees, function(t){ 
    id <- unique(true_clone_of(t$tip.label))
    if(length(id) != 1) stop("a true tree has tips from more than one clone")
    id
  })
  if(anyDuplicated(ids)) stop("more than one true tree per clone")
  setNames(trees, ids)
}

read_truth <- function(tree_path, internal_path, tips_path){
  internal <- read.delim(internal_path, quote = "", stringsAsFactors = FALSE,
                         colClasses = "character")
  tips <- read.delim(tips_path, quote = "", stringsAsFactors = FALSE,
                     colClasses = "character")
  internal$chain <- chain_of(internal$sequence_id)
  tips$chain <- chain_of(tips$sequence_id)
  
  # IMGT-gapped internal sequences, named by "<cell_id>|<chain>"
  seqs <- c(setNames(internal$sequence_alignment,
                     paste(internal$cell_id, internal$chain, sep = "|")),
            setNames(tips$sequence_alignment,
                     paste(tips$cell_id, tips$chain, sep = "|")))
  
  trees <- read_true_trees(tree_path)
  labels <- unlist(lapply(trees, function(t) t$node.label))
  missing <- sum(!paste(labels, "heavy", sep = "|") %in% names(seqs))
  if(missing > 0){ 
    warning(missing, " true tree internal nodes have no sequence in ",
            internal_path)
  }
  message("true trees: ", length(trees), "  internal nodes: ", length(labels),
          ". Without sequences: ", missing)
  list(seqs = seqs, trees = trees)
}

get_truth <- function(truth, cell, ch){
  s <- truth$seqs[paste(cell, ch, sep = "|")]
  if(is.na(s)) NA_character_ else unname(s)
}

read_recon <- function(path, recon_chain){
  clones <- readRDS(path.expand(path))
  ids <- sapply(clones$trees, function(t){ 
    id <- unique(true_clone_of(setdiff(t$tip.label, "Germline")))
    if(length(id) != 1) stop(path, ": a tree has tips from more than one clone")
    id
  })
  if(anyDuplicated(ids)) stop(path, ": more than one tree per true clone")
  message(recon_chain, ": ", nrow(clones), " clones from ", path)
  list(clones = clones, chain = recon_chain, ids = ids)
}

check_tips <- function(pc, truth){
  rows <- list()
  for(nm in names(pc$recon)){
    rc <- pc$recon[[nm]]
    for(i in which(rc$tree$tip.label != "Germline")){
      cell <- strip_chain(rc$tree$tip.label[i])
      seqs <- node_seq(rc$clones, rc$tree, i, rc$chain)
      for(ch in recon_chains[[rc$chain]]){
        h <- hamming(seqs[ch], get_truth(truth, cell, ch))
        rows[[length(rows) + 1]] <- data.frame(
          clone_id = pc$clone, reconstruction = nm, tip = cell, chain = ch,
          hamming = h[["hamming"]], seq_length = h[["seq_length"]],
          stringsAsFactors = FALSE)
      }
    }
  }
  bind_rows(rows)
}

# Depth (edges from the root) of every node.
node_depths <- function(tree){
  d <- integer(length(tree$tip.label) + tree$Nnode)
  pre <- reorder(tree, "cladewise")$edge
  for(k in seq_len(nrow(pre))) d[pre[k, 2]] <- d[pre[k, 1]] + 1L
  d
}

# Cells (tip labels without the chain suffix) in a reconstructed tree.
recon_cells <- function(tree) strip_chain(setdiff(tree$tip.label, "Germline"))

score_clone_nodes <- function(clone, truth, recon){
  tt <- truth$trees[[clone]]
  if(is.null(tt)) stop("clone ", clone, " not in the true tree file")
  r <- lapply(recon, function(rc){
    i <- match(clone, rc$ids)
    if(is.na(i)) stop("clone ", clone, " missing from ", rc$chain)
    x <- list(clones = rc$clones[i, ], tree = rc$clones$trees[[i]], chain = rc$chain)
    d <- x$clones$data[[1]]@data
    if("collapse_count" %in% names(d) && any(as.integer(d$collapse_count) > 1)){
      warning("clone ", clone, " ", rc$chain, ": collapse_count > 1, ",
              "some cells were collapsed into other tips")
    }
    x$desc <- tip_descendants(x$tree)
    # cell_id -> tip label
    x$map <- setNames(x$tree$tip.label, strip_chain(x$tree$tip.label))
    x$map <- x$map[names(x$map) != "Germline"]
    x
  })
  
  # 1) cells in all three reconstructions and in the true tree; prune
  in_recon <- lapply(r, function(x) recon_cells(x$tree))
  keep <- Reduce(intersect, c(in_recon, list(tt$tip.label)))
  
  if(length(keep) < 3) stop("clone ", clone, ": fewer than 3 cells shared by all trees")
  pt <- ape::keep.tip(tt, keep)
  
  if(is.null(pt$node.label) || any(pt$node.label == "")){
    stop("clone ", clone, ": pruned true tree has unlabelled internal nodes")
  }
  
  pntip <- length(pt$tip.label)
  pdesc <- tip_descendants(pt)
  depth <- node_depths(pt)
  true_root_id <- tt$node.label[1]
  
  # 2) every internal node of the pruned tree
  node_rows <- list()
  score_rows <- list()
  for(n in (pntip + 1):(pntip + pt$Nnode)){
    id <- pt$node.label[n - pntip]
    cells <- pt$tip.label[pdesc[[n]]]
    # pruning must keep the node labels on the right nodes
    check <- tt$node.label[ape::getMRCA(tt, cells) - length(tt$tip.label)]
    if(!identical(check, id)) stop("clone ", clone, ": pruned node ", id,
                                   " is not the true MRCA of its cells (", check, ")")
    is_root <- n == pntip + 1
    exact <- c()
    for(nm in names(r)){
      rc <- r[[nm]]
      node <- ape::getMRCA(rc$tree, unname(rc$map[cells]))
      r_cells <- intersect(strip_chain(rc$tree$tip.label[rc$desc[[node]]]), keep)
      exact[nm] <- setequal(r_cells, cells)
      seqs <- node_seq(rc$clones, rc$tree, node, rc$chain)
      for(ch in recon_chains[[rc$chain]]){
        h <- hamming(seqs[ch], get_truth(truth, id, ch))
        score_rows[[length(score_rows) + 1]] <- data.frame(
          clone_id = clone, true_node_id = id, is_root = is_root,
          n_cells = length(cells), depth = depth[n], reconstruction = nm,
          chain = ch, recon_node = node, recon_clade_n = length(r_cells),
          clade_exact = exact[[nm]], clade_jaccard = jaccard(cells, r_cells),
          hamming = h[["hamming"]], seq_length = h[["seq_length"]],
          stringsAsFactors = FALSE)
      }
    }
    node_rows[[length(node_rows) + 1]] <- data.frame(
      clone_id = clone, true_node_id = id, is_root = is_root,
      is_true_root = id == true_root_id, n_cells = length(cells),
      depth = depth[n], exact_H = exact[["H"]], exact_L = exact[["L"]],
      exact_HL = exact[["HL"]], cells = paste(sort(cells), collapse = ";"),
      stringsAsFactors = FALSE)
  }
  
  # tip check: reconstructed tips vs true tips
  pc <- list(clone = clone, recon = r)
  list(nodes = bind_rows(node_rows), scores = bind_rows(score_rows),
       tips = check_tips(pc, truth),
       cells = data.frame(clone_id = clone, n_true_tips = length(tt$tip.label),
                          n_H = length(in_recon$H), n_L = length(in_recon$L),
                          n_HL = length(in_recon$HL), n_kept = length(keep),
                          n_scored_nodes = pt$Nnode - 1L))
}

# ---- statistics and plots ----------------------------------------------------

# Per node x chain: normalized Hamming for unpaired and paired sequences
node_pairs <- function(scores){
  scores %>%
    filter(!is_root, !is.na(hamming), seq_length > 0) %>%
    mutate(value = hamming / seq_length,
           pairing = ifelse(reconstruction == "HL", "paired", "unpaired")) %>%
    select(clone_id, true_node_id, n_cells, chain, pairing, value, clade_exact) %>%
    pivot_wider(names_from = pairing, values_from = c(value, clade_exact)) %>%
    filter(!is.na(value_paired), !is.na(value_unpaired)) %>%
    mutate(both_exact = clade_exact_paired & clade_exact_unpaired)
}

# The node groups (rows of the figure): every node goes into "All nodes", and
# into "Clades recovered" if its clade is recovered exactly in both the
# unpaired (H or L) and the paired (HL) tree.
group_lv <- c("All nodes", "Clades recovered")
node_groups <- function(np){
  bind_rows(
    np %>% mutate(group = group_lv[1]),
    np %>% filter(both_exact) %>% mutate(group = group_lv[2]))
}

# One mean per clone x group x chain (id = the clone).
group_means <- function(np){
  node_groups(np) %>%
    group_by(group, clone_id, chain) %>%
    summarise(n_nodes = n(), mean_unpaired = mean(value_unpaired),
              mean_paired = mean(value_paired), .groups = "drop") %>%
    mutate(id = clone_id, diff = mean_paired - mean_unpaired)
}

# ---- panel A -----------------------------------------------------------------
# Violins of the clone means, unpaired vs paired (HL), rows = chain (own y
# scale per row), columns = node group; paired Wilcoxon signed-rank p-values. All text panel_a_pt
# points in panel_a_font. Facets panel_a_aspect (height / width) and as large
# as fit in panel_a_max_width x panel_a_max_height inches; the pdf is sized to
# fit. The means are not drawn; they and the p-values go to
# node_hamming_violin_panel_a_stats.txt.
panel_a_font <- "Helvetica"
panel_a_max_width <- 3.8676
panel_a_max_height <- 3.0235
panel_a_pt <- 9
panel_a_aspect <- 1

# Save a pdf with R's pdf() device. Helvetica is a standard PDF font, so the
# text stays real, editable text (e.g. in Illustrator); useDingbats = FALSE
# keeps the points as circles rather than font glyphs.
save_font_pdf <- function(f, p, width, height){
  ggsave(f, p, width = width, height = height, device = pdf,
         useDingbats = FALSE)
}

# Size (inches) of `p` with every panel `aspect` (height / width), as large as
# fits in max_w x max_h. nrow / ncol: panels down / across.
fit_panels <- function(p, max_w, max_h, nrow, ncol, aspect = 1){
  g <- ggplotGrob(p)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fixed <- function(u, conv){
    u <- u[!grid::unitType(u) %in% "null"]
    sum(conv(u, "in", valueOnly = TRUE))
  }
  fw <- fixed(g$widths, grid::convertWidth)
  fh <- fixed(g$heights, grid::convertHeight)
  pw <- min((max_w - fw) / ncol, (max_h - fh) / nrow / aspect)
  c(panel_w = pw, panel_h = pw * aspect,
    width = fw + ncol * pw, height = fh + nrow * pw * aspect)
}

plot_panel_a <- function(cm, outdir, violin_jitter = 0.15, line_alpha = 0.3){
  lv <- c("unpaired", "paired (HL)")
  pal <- c("#F0AE00", "#007FC8")
  pt <- panel_a_pt
  family <- panel_a_font
  cm <- cm %>%
    mutate(group = factor(group, levels = group_lv),
           chain = factor(chain, levels = c("heavy", "light"),
                          labels = c("Heavy chain", "Light chain")))
  
  tests <- cm %>%
    group_by(group, chain) %>%
    summarise(n = n(),
              # p before the means: summarise would overwrite the columns
              p = suppressWarnings(
                wilcox.test(mean_paired, mean_unpaired, paired = TRUE)$p.value),
              mean_unpaired = mean(mean_unpaired), mean_paired = mean(mean_paired),
              .groups = "drop")
  
  # same point order in both pairings, so the paired tests line them up
  long <- cm %>%
    arrange(group, chain, as.numeric(clone_id), id) %>%
    rename(!!lv[1] := mean_unpaired, !!lv[2] := mean_paired) %>%
    pivot_longer(all_of(lv), names_to = "pairing", values_to = "value") %>%
    mutate(pairing = factor(pairing, levels = lv))
  # horizontal jitter, drawn once per point
  set.seed(28)
  long$jit <- runif(nrow(long), -1, 1) * violin_jitter
  txt <- pt / .pt   # geom text size is in mm
  
  # room above each facet's largest value for its p-value bracket (each row
  # has its own y range, set by its largest facet)
  head <- 1.4
  tops <- long %>%
    group_by(group, chain) %>%
    summarise(top = max(value), .groups = "drop") %>%
    left_join(select(tests, group, chain, p), by = c("group", "chain")) %>%
    mutate(label = sapply(signif(p, 2), format),
           bracket = top * 1.1, tick = top * 1.05)
  
  p <- ggplot(long, aes(x = pairing, y = value, fill = pairing)) +
    geom_blank(data = tops, aes(x = 1, y = top * head), inherit.aes = FALSE) +
    geom_violin(scale = "width", trim = TRUE) +
    # x = category + a fixed per-row offset, so each line ends on its points
    geom_line(aes(x = as.numeric(pairing) + jit, group = id),
              color = "gray50", alpha = line_alpha, linewidth = 0.2) +
    geom_point(aes(x = as.numeric(pairing) + jit, group = id),
               size = 0.3, alpha = 0.8) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.5,
                 fill = "white") +
    # p-value bracket (the paired Wilcoxon test in `tests`)
    geom_segment(data = tops, aes(x = 1, xend = 2, y = bracket, yend = bracket),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = tops, aes(x = 1, xend = 1, y = tick, yend = bracket),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = tops, aes(x = 2, xend = 2, y = tick, yend = bracket),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = tops, aes(x = 1.5, y = bracket, label = label),
              inherit.aes = FALSE, vjust = -0.4, size = txt, family = family) +
    scale_fill_manual(values = pal) +
    # flat x labels, alternately raised and lowered so they don't overlap
    scale_x_discrete(guide = guide_axis(n.dodge = 2)) +
    # ticks only up to the data (the space above is for the p-values)
    scale_y_continuous(limits = c(0, NA),
                       breaks = function(l){
                         b <- scales::breaks_extended(3)(l)
                         b[b <= l[2] / head]
                       },
                       expand = expansion(mult = c(0.05, 0.05))) +
    # rows = chain (each row its own y scale), columns = node group
    facet_grid(chain ~ group, scales = "free_y") +
    labs(x = NULL, y = "Mean normalized reconstruction error") +
    theme_bw(base_size = pt, base_family = family) +
    theme(legend.position = "none",
          aspect.ratio = panel_a_aspect,
          text = element_text(size = pt, family = family),
          axis.text = element_text(size = pt, family = family),
          axis.title = element_text(size = pt, family = family),
          strip.text = element_text(size = pt, family = family,
                                    margin = margin(1, 1, 1, 1)),
          plot.margin = margin(2, 2, 2, 2))
  
  size <- fit_panels(p, panel_a_max_width, panel_a_max_height,
                     nrow = 2, ncol = 2, aspect = panel_a_aspect)
  save_font_pdf(file.path(outdir, "node_hamming_violin_panel_a.pdf"), p,
                width = size[["width"]], height = size[["height"]])
  message(sprintf("panel A: %.2f x %.2f in, facets %.2f wide x %.2f tall",
                  size[["width"]], size[["height"]], size[["panel_w"]],
                  size[["panel_h"]]))
  
  # the means and p-values the figure leaves out, for the text
  writeLines(c(
    "Panel A: one point per clone (mean over its nodes); paired Wilcoxon signed-rank test",
    "Clades recovered = nodes whose clade is recovered exactly in both the unpaired (H or L) and the paired (HL) tree",
    sprintf("%s, %s: unpaired mean = %.4f, paired (HL) mean = %.4f, p = %s (n = %d clones)",
            tests$chain, tests$group, tests$mean_unpaired, tests$mean_paired,
            sapply(signif(tests$p, 2), format), tests$n)),
    file.path(outdir, "node_hamming_violin_panel_a_stats.txt"))
  tests
}

summarise_and_plot <- function(scores, outdir){
  cm <- group_means(node_pairs(scores))
  tests <- plot_panel_a(cm, outdir)
  print(as.data.frame(tests), digits = 3)
}

# ---- main --------------------------------------------------------------------

node_main <- function(){
  opts <- parse_node_args(commandArgs(trailingOnly = TRUE))
  opts$out <- path.expand(opts$out)
  dir.create(opts$out, showWarnings = FALSE, recursive = TRUE)
  wt <- function(x, f) write.table(x, file.path(opts$out, f), sep = "\t",
                                   quote = FALSE, row.names = FALSE)
  rd <- function(f) read.delim(file.path(opts$out, f), stringsAsFactors = FALSE,
                               colClasses = c(clone_id = "character"))
  
  if(opts$plot_only){
    summarise_and_plot(rd("node_scores.tsv"), opts$out)
    return(invisible())
  }
  
  message("reading truth")
  truth <- read_truth(opts$truth_tree, opts$truth_internal, opts$truth_tips)
  recon <- list(H = read_recon(opts$h, "H"),
                L = read_recon(opts$l, "L"),
                HL = read_recon(opts$hl, "HL"))
  clones <- Reduce(intersect, lapply(recon, `[[`, "ids"))
  clones <- clones[order(as.integer(clones))]
  message("scoring every true internal node in ", length(clones), " clones")
  
  res <- mclapply(clones, function(cl){
    tryCatch(score_clone_nodes(cl, truth, recon), error = function(e){
      warning("clone ", cl, ": ", conditionMessage(e))
      NULL
    })
  }, mc.cores = opts$nproc)
  failed <- clones[sapply(res, is.null)]
  if(length(failed)) message("WARNING: clones not scored: ", paste(failed, collapse = ", "))
  
  nodes <- bind_rows(lapply(res, `[[`, "nodes"))
  scores <- bind_rows(lapply(res, `[[`, "scores"))
  tips <- bind_rows(lapply(res, `[[`, "tips"))
  cells <- bind_rows(lapply(res, `[[`, "cells"))
  wt(nodes, "nodes.tsv")
  wt(scores, "node_scores.tsv")
  wt(tips, "tips_check.tsv")
  wt(cells, "cells_per_clone.tsv")
  
  recovery <- nodes %>%
    filter(!is_root) %>%
    summarise(nodes = n(), exact_H = mean(exact_H), exact_L = mean(exact_L),
              exact_HL = mean(exact_HL))
  wt(recovery, "clade_recovery.tsv")
  
  message("clones: ", nrow(cells), "  cells kept: ", sum(cells$n_kept),
          " of ", sum(cells$n_true_tips), " true tips  scored nodes: ",
          sum(!nodes$is_root), "  pruned root = true root in ",
          sum(nodes$is_root & nodes$is_true_root), " clones")
  
  message(sprintf("clades recovered exactly: H %.1f%%, L %.1f%%, HL %.1f%%",
                  100 * recovery$exact_H, 100 * recovery$exact_L,
                  100 * recovery$exact_HL))
  bad_tips <- sum(tips$hamming > 0, na.rm = TRUE)
  if(bad_tips > 0){
    message("WARNING: ", bad_tips, " of ", nrow(tips), " reconstructed tip ",
            "sequences differ from the true tip sequences (see tips_check.tsv)")
  }
  summarise_and_plot(scores, opts$out)
  message("done")
}

if(sys.nframe() == 0) node_main()

