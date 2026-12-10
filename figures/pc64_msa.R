library(dowser)
library(dplyr)
library(alakazam)
library(stringr)
library(ggtree)
library(cowplot)

figdir = ".../.../pc64_msa"

getSeqPath = function(data, node, tree = NULL, clone = NULL, gaps = TRUE, translate=FALSE,
                      rm_x_aa=TRUE, dot_notation=FALSE, verbose=FALSE){
  tree <- dplyr::filter(data, !!rlang::sym("clone_id") == clone)$trees[[1]]
  edges <- tree$edge
  if(class(node) == "character"){
    target_node <- which(tree$tip.label == node)
  }else{
    target_node <- node
  }
  seq <- getNodeSeq(data, target_node, tree, clone, gaps)
  seq[["id"]] <- node
  seq[["node"]] <- target_node
  result <- dplyr::bind_rows(seq)
  parent <- edges[edges[,2] == target_node,1]
  while(length(parent) > 0){
    if(verbose)print(parent)
    seq <- getNodeSeq(data, parent, tree, clone, gaps)
    seq[["id"]] <- parent
    seq["node"] <- parent
    result <- dplyr::bind_rows(seq,result)
    parent <- edges[edges[,2] == parent,1]
  }
  loci <- names(result)[!names(result) %in% c("node","id")]
  result <- result[,c("id", "node", names(result)[!names(result) %in% c("node","id")])]
  if(translate){
    for(locus in loci){
      result[[locus]] <- sapply(result[[locus]],function(x)alakazam::translateDNA(x))
    }
  }
  if(rm_x_aa && translate){
    for(locus in loci){
      temp <- strsplit(result[[locus]], split="")
      names(temp) <- NULL
      result[[locus]] <- sapply(temp, function(x){
        paste(x[temp[[1]] != "X"], collapse="")
      })
    }
  }
  if(dot_notation){
    for(locus in loci){
      temp <- strsplit(result[[locus]], split="")
      names(temp) <- NULL
      end <- length(temp[[1]])
      result[[locus]] <- sapply(1:length(temp), function(x){
        if(x==1){
          return(paste0(paste0(temp[[x]], collapse="")))
        }else{
          seq <- sapply(1:length(temp[[1]]), function(y){
            if(temp[[x]][y] == temp[[1]][y]){
              return(".")
            }else if(translate && temp[[x]][y] == "X"){
              return("?")
            }else if(!translate && !temp[[x]][y] %in% c("A","C","G","T")){
              return("?")
            }else{
              return(temp[[x]][y])
            }
          })
          return(paste0(seq, collapse=""))
        }
      })
    }
  }
  return(result)
}

aapalette = c(
  "H"="#a6cee3","K"="#a6cee3","R"="#a6cee3",
  "D"="#fb9a99","E"="#fb9a99","P"="#fb9a99","G"="#fb9a99",
  "S"="#1f78b4","T"="#1f78b4","N"="#1f78b4","Q"="#1f78b4",
  "A"="white","V"="white","L"="white","I"="white","M"="white",
  "F"="#cab2d6","Y"="#cab2d6","W"="#cab2d6",
  "C"="#fdbf6f","B"="grey","Z"="grey","X"="grey",
  "."="lightgrey","?"="lightgrey")

# set the UCA as the germline
ot = readRDS(file.path(figdir, "pc64_paired_uca.rds"))
uca = ape::getMRCA(ot$trees[[1]], tip=ot$trees[[1]]$tip.label)
ot$data[[1]]@hlgermline = ot$trees[[1]]$nodes[[uca]]$sequence

# re-fit
t = getTrees(ot, build="igphyml", partition="hl", dir=file.path(figdir, "pc64_refit"),
             rm_temp=FALSE, asrc=0.51,
             exec=".../.../igphyml/src/igphyml")
saveRDS(t, file.path(figdir, "pc64_asrc051.rds"))

# pick the tip with the fewest ambiguous sites in both chains
hn = sapply(t$data[[1]]@data$sequence, function(x) str_count(x, "N")); names(hn) = NULL
ln = sapply(t$data[[1]]@data$lsequence, function(x) str_count(x, "N")); names(ln) = NULL
comb = hn^2 + ln^2
node = t$data[[1]]@data$sequence_id[order(comb)[1]]

results = getSeqPath(t, node, clone=t$clone_id[1])

h = sapply(results$IGH, function(x) translateDNA(x)); names(h) = NULL
l = sapply(results$IGK, function(x) translateDNA(x)); names(l) = NULL

hs = strsplit(h, split="")
end = length(hs)
hdiffs = which(sapply(1:length(hs[[1]]), function(x) hs[[1]][x] != "X"))

ls = strsplit(l, split="")
end = length(ls)
ldiffs = which(sapply(1:length(ls[[1]]), function(x) ls[[1]][x] != "X"))

imgtRegions = function(aa){
  len = length(aa)
  m = regexpr("[FW]G.G", paste(aa[105:len], collapse=""))
  fr4 = if(m > 0) 104 + m else 118
  out = rep("FWR4", len)
  out[1:26] = "FWR1"
  out[27:38] = "CDR1"
  out[39:55] = "FWR2"
  out[56:65] = "CDR2"
  out[66:104] = "FWR3"
  out[105:(fr4-1)] = "CDR3"
  out
}
hregions = imgtRegions(hs[[1]])
lregions = imgtRegions(ls[[1]])

results$IGH_diff = sapply(1:end, function(x){
  if(x==1){
    return(paste0(hs[[x]][hdiffs], collapse=""))
  }else{
    seq = sapply(hdiffs, function(y){
      if(hs[[x]][y] == hs[[1]][y]) return(".")
      else if(hs[[x]][y] == "X") return("?")
      else return(hs[[x]][y])
    })
    return(paste0(seq, collapse=""))
  }
})

results$IGK_diff = sapply(1:end, function(x){
  if(x==1){
    return(paste0(ls[[x]][ldiffs], collapse=""))
  }else{
    seq = sapply(ldiffs, function(y){
      if(ls[[x]][y] == ls[[1]][y]) return(".")
      else if(ls[[x]][y] == "X") return("?")
      else return(ls[[x]][y])
    })
    return(paste0(seq, collapse=""))
  }
})

nodekey = as.character(1:nrow(results))
names(nodekey) = as.character(results$node)

ylabels = unname(nodekey)
names(ylabels) = unname(nodekey)
ylabels["1"] = "UCA"
ylabels[as.character(nrow(results))] = results$id[nrow(results)]

treekey = nodekey
treekey[as.character(results$node[1])] = "UCA"

label_idx = seq(1, nrow(results), by=5)
label_nodes = results$node[label_idx]

aas = tibble()
hsplit = strsplit(results$IGH_diff, split="")
lsplit = strsplit(results$IGK_diff, split="")
for(i in 1:nrow(results)){
  aas = bind_rows(aas,
                  bind_cols(position=1:length(hsplit[[i]]), imgt=hdiffs, AA=hsplit[[i]],
                            region=hregions[hdiffs], locus="IGH", node=nodekey[results$node[i]], id=results$id[i]),
                  bind_cols(position=1:length(lsplit[[i]]), imgt=ldiffs, AA=lsplit[[i]],
                            region=lregions[ldiffs], locus="IGK", node=nodekey[results$node[i]], id=results$id[i]))
}
aas$node = factor(aas$node, levels=as.character(sort(unique(as.numeric(aas$node)))))
aas$region = factor(aas$region, levels=c("FWR1","CDR1","FWR2","CDR2","FWR3","CDR3","FWR4"))

# panel 1: tree
treeplot = plotTrees(t, scale=0.1, title=FALSE)[[1]] +
  geom_tree(aes(color = node %in% results$node)) +
  scale_color_manual(values=c("TRUE"="red", "FALSE"="black"), guide="none") +
  geom_tiplab(aes(subset = node == results$node[nrow(results)]),
              size=8/.pt, offset=0.007) +
  geom_label2(data = function(d) d[d$node %in% label_nodes, ],
              aes(label = treekey[as.character(node)]),
              color="blue", size=8/.pt)

# standalone tree keeps its right padding; the combined figure uses a tight x-axis
treeplot_comb = treeplot +
  scale_x_continuous(expand=expansion(mult=c(0.06, 0.01))) +
  coord_cartesian(clip="off")
treeplot = treeplot + hexpand(0.15)

# panel 2: variable sites MSA
changed = aas %>%
  filter(node != "1", !AA %in% c(".", "?")) %>%
  distinct(locus, imgt)

aas_var = semi_join(aas, changed, by=c("locus", "imgt"))
aas_var$imgt = factor(aas_var$imgt, levels=as.character(sort(unique(aas_var$imgt))))

varwidth = 5.75
varheight = 4.35
varfont = 8
varaa = 8
varaspect = 4.5
vargap = 2

ighd = filter(aas_var, locus == "IGH")
igkd = filter(aas_var, locus == "IGK")
varsites = max(n_distinct(ighd$imgt), n_distinct(igkd$imgt))
varrows = nlevels(aas_var$node)

inW = function(u) sum(as.numeric(grid::convertWidth(u, "in")))
inH = function(u) sum(as.numeric(grid::convertHeight(u, "in")))

mkVarTable = function(d, cell, xtitle=""){
  d = droplevels(d)
  ggplot(d, aes(x=imgt, y=node, fill=AA, label=AA)) +
    geom_tile() +
    geom_text(size=varaa/.pt) +
    theme_bw() + theme(legend.position="none") + xlab(if(xtitle == "") NULL else xtitle) + ylab("") +
    facet_grid(locus ~ region, scales="free_x", space="free_x") +
    scale_x_discrete(expand=c(0,0)) +
    theme(text=element_text(size=varfont), axis.text=element_text(size=varfont),
          axis.text.x=element_text(size=varfont, angle=90, vjust=0.5),
          strip.text.x=element_text(size=varfont, angle=90, margin=margin(1,0,1,0)),
          strip.text.y=element_text(size=varfont, margin=margin(0,1,0,1)),
          strip.clip="off", panel.spacing=grid::unit(2,"pt"),
          plot.margin=if(xtitle == "") margin(5.5, 5.5, vargap, 5.5, "pt") else margin(0, 5.5, 5.5, 5.5, "pt"),
          plot.background=element_rect(fill="transparent", colour=NA),
          panel.background=element_rect(fill="transparent", colour=NA)) +
    scale_fill_manual(values=aapalette) +
    scale_y_discrete(limits=rev, labels=function(x) ylabels[x])
}

fixVarTable = function(p, d, cellw, cellh=cellw){
  g = ggplotGrob(p)
  pan = g$layout[grep("^panel", g$layout$name), ]
  pan = pan[order(pan$l), ]
  nsites = as.numeric(table(droplevels(distinct(d, imgt, region)$region)))
  g$widths[pan$l] = grid::unit(nsites * cellw, "in")
  g$heights[unique(pan$t)] = grid::unit(varrows * cellh, "in")
  g
}

pdf(NULL)
vartrial = 0.18
trialh = fixVarTable(mkVarTable(ighd, vartrial), ighd, vartrial)
trialk = fixVarTable(mkVarTable(igkd, vartrial, "Variable sites"), igkd, vartrial)
wover = inW(trialh$widths) - varsites * vartrial
hover = inH(trialh$heights) + inH(trialk$heights) - 2 * varrows * vartrial
varcellw = (varwidth - wover) / varsites
varcellh = min(varcellw * varaspect, (varheight - hover) / (2 * varrows))

ighg = fixVarTable(mkVarTable(ighd, varcellw), ighd, varcellw, varcellh)
igkg = fixVarTable(mkVarTable(igkd, varcellw, "Variable sites"), igkd, varcellw, varcellh)

padw = inW(ighg$widths) - inW(igkg$widths)
if(padw > 0){
  igkg = gtable::gtable_add_cols(igkg, grid::unit(padw/2, "in"), pos=0)
  igkg = gtable::gtable_add_cols(igkg, grid::unit(padw/2, "in"), pos=-1)
}
ighh = inH(ighg$heights)
igkh = inH(igkg$heights)
msaw = max(inW(ighg$widths), inW(igkg$widths))
dev.off()

msaplot_var = plot_grid(ighg, igkg, ncol=1, rel_heights=c(ighh, igkh))

totalwidth = 7.5
treeoverlap = 0.55
treew = totalwidth - msaw
combined_var = ggdraw() +
  draw_plot(treeplot_comb + theme(plot.margin = margin(5.5, 0, 5.5, 5.5, "pt")),
            x=0, y=0, width=(treew + treeoverlap)/totalwidth, height=1) +
  draw_plot(plot_grid(msaplot_var) + theme(plot.margin = margin(0, 0, 0, 0, "pt")),
            x=treew/totalwidth, y=0, width=msaw/totalwidth, height=1)

pdf(file.path(figdir, "pc64_tree.pdf"), width=3.3189, height=4.7364)
print(treeplot)
dev.off()

pdf(file.path(figdir, "pc64_msa_variable.pdf"), width=varwidth, 
    height=varheight, bg="transparent")
print(msaplot_var)
dev.off()

pdf(file.path(figdir, "pc64_msatree_var.pdf"), width=totalwidth, height=varheight)
print(combined_var)
dev.off()

