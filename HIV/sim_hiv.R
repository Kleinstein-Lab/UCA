library(alakazam)
library(dowser)
library(dplyr)
library(ggplot2)
library(seqinr)
library(shazam)

args = commandArgs(trailingOnly=TRUE)
nproc = as.numeric(args[1])
resolve = as.logical(args[2])
checkGenes = as.logical(args[3])

message('resolve:', resolve, ' check_genes:', checkGenes)

references <- readIMGT(".../.../imgt/human/vdj")
model_folder_base <- ".../.../default_models"
outdir <- ".../.../hiv_sims"
exec <- ".../.../igphyml_new/igphyml/src/igphyml"

message('reading in the data')
all_igdata <- airr::read_rearrangement(".../.../HIV/bcr_phylo_time_combined_hiv.tsv")
all_igdata$v_germline_length <- as.numeric(all_igdata$v_germline_length)
all_igdata$d_germline_length <- as.numeric(all_igdata$d_germline_length)
all_igdata$j_germline_length <- as.numeric(all_igdata$j_germline_length)

all_igdata <- all_igdata %>%
  group_by(clone_id, junction_length) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(clone_id) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  select(-n) %>%
  inner_join(all_igdata, by = c("clone_id", "junction_length"))

message('making clones')
hclones <- formatClones(all_igdata, nproc = nproc)

remove_bad_germs <- function(clones, nproc){
  bad_germs <- unlist(parallel::mclapply(1:nrow(clones), function(x){
    phylo_seq <- clones$data[[x]]@phylo_seq
    if(phylo_seq == "sequence"){
      germ <- clones$data[[x]]@germline
    } else if(phylo_seq == "hlsequence"){
      germ <- clones$data[[x]]@hlgermline
    } else{
      germ <- clones$data[[x]]@lgermline
    }
    test <- strsplit(translateDNA(germ), "")[[1]]
    if("*" %in% test){
      return(clones$clone_id[x])
    }
  }, mc.cores = nproc))
  clones <- filter(clones, !clone_id %in% bad_germs)
  return(clones)
}

message('removing bad germline clones -- rare if any')
hclones <- remove_bad_germs(hclones, nproc)

if(!dir.exists(outdir)){
  dir.create(outdir)
}

message('saving the clones')
saveRDS(hclones, file.path(outdir, "clones.rds"))



if(resolve){
  base_id <- "resolved"
} else{
  base_id <- "standard"
}

if(checkGenes){
  base_id <- paste0(base_id, "_constrained")
} else{
  base_id <- paste0(base_id, "_unconstrained")
}


message('starting the UCA')
UCA_clones <- getTreesAndUCAs(hclones, 
                              all_igdata, 
                              quiet = 5, 
                              chain = "H",
                              dir = outdir,  
                              exec = exec, 
                              nproc = nproc,
                              id = base_id,
                              resolve_germ = resolve, 
                              check_genes = checkGenes,
                              references = references, 
                              rm_temp = FALSE,
                              model_folder = file.path(model_folder_base, "human_B_heavy"))
message('saving hclone UCAs')
saveRDS(UCA_clones, file.path(outdir, paste0(base_id, "_uca_hclones.rds")))
saveRDS(UCA_clones, file.path('.../.../HIV', paste0(base_id, "_uca_hclones.rds")))

message('done')
