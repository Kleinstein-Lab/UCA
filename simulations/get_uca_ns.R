library(alakazam)
library(dowser)
library(dplyr)
library(ggplot2)
library(seqinr)
library(shazam)

args = commandArgs(trailingOnly=TRUE)
nproc = as.numeric(args[1])
dataset = as.character(args[2])
resolve = as.logical(args[3])
checkGenes = as.logical(args[4])

message('\n\n\n\nresolve:', resolve, '\ncheck_genes:', checkGenes, '\ndataset:', dataset, '\n\n\n\n')

references <- readIMGT(".../.../imgt/human/vdj")
model_folder_base <- ".../.../default_models"
outdir <- ".../.../neutral"
exec <- ".../.../igphyml/src/igphyml"

message('reading the ', dataset, ' data')
if(dataset == "simble"){
  all_igdata <- airr::read_rearrangement(".../.../neutral/ns_cg_igblast.tsv")
  all_igdata <- filter(all_igdata, sample_time != 50)
  all_igdata <- filter(all_igdata, endsWith(all_igdata$clone_subgroup_id, "_1"))
} else{
  all_igdata <- airr::read_rearrangement(".../.../neutral/bcr_phylo_igblast_data_cg.tsv")
}

all_igdata$v_germline_length <- as.numeric(all_igdata$v_germline_length)
all_igdata$d_germline_length <- as.numeric(all_igdata$d_germline_length)
all_igdata$j_germline_length <- as.numeric(all_igdata$j_germline_length)

message('making clones')
if(dataset == "simble"){
  message("hlclones")
  hlclones <- formatClones(all_igdata, nproc = nproc, chain = "HL", split_light = TRUE)
  
  collapse_seqs <- unlist(parallel::mclapply(1:nrow(hlclones), function(x){
    hlclones$data[[x]]@data$sequence_id
  }, mc.cores = nproc))
  cell_ids <- unlist(parallel::mclapply(collapse_seqs, function(x){
    all_igdata$cell_id[which(all_igdata$sequence_id == x)]
  }, mc.cores = nproc))
  
  tmp_data <- filter(all_igdata, cell_id %in% cell_ids)
  
  message("hclones")
  hclones <- formatClones(tmp_data, nproc = nproc, chain = "H")
  message("lclones")
  lclones <- formatClones(tmp_data, nproc = nproc, chain = "L")
  rm(tmp_data)
} else{
  hclones <- formatClones(all_igdata, nproc = nproc)
}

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
saveRDS(hclones, file.path(outdir, paste0(dataset, "_hclones.rds")))
if(dataset == "simble"){
  hlclones <- remove_bad_germs(hlclones, nproc)
  lclones <- remove_bad_germs(lclones, nproc)
  saveRDS(hlclones, file.path(outdir, paste0(dataset, "_hlclones.rds")))
  saveRDS(lclones, file.path(outdir, paste0(dataset, "_lclones.rds")))
}

if(resolve){
  base_id <- paste0(dataset, "_resolved")
} else{
  base_id <- paste0(dataset, "_standard")
}

if(checkGenes){
  base_id <- paste0(base_id, "_constrained")
} else{
  base_id <- paste0(base_id, "_unconstrained")
}

message('starting the UCA')
if(dataset == "simble"){
  message("lclones")
  UCA_clones <- getTreesAndUCAs(lclones, all_igdata, quiet = 5, chain = "L",
                                dir = outdir,  exec = exec, nproc = nproc,
                                id = paste0(base_id, "_light"),
                                resolve_germ = resolve, check_genes = checkGenes,
                                references = references, rm_temp = FALSE,
                                model_folder = file.path(model_folder_base, "human_B_heavy"),
                                model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                                model_folder_igl = file.path(model_folder_base, "human_B_lambda"))
  message('saving lclone UCAs')
  saveRDS(UCA_clones, file.path(outdir, paste0(base_id, "_uca_lclones.rds")))
  
  message('hlclones')
  UCA_clones <- getTreesAndUCAs(hlclones, all_igdata, quiet = 5, chain = "HL",
                                dir = outdir,  exec = exec, nproc = nproc,
                                id = paste0(base_id, "_paired"),
                                resolve_germ = resolve, check_genes = checkGenes,
                                clone = "clone_subgroup_id", partition = "hl",
                                references = references, rm_temp = FALSE,
                                model_folder = file.path(model_folder_base, "human_B_heavy"),
                                model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                                model_folder_igl = file.path(model_folder_base, "human_B_lambda"))
  message('saving hlclone UCAs')
  saveRDS(UCA_clones, file.path(outdir, paste0(base_id, "_uca_hlclones.rds")))
}

message('hclones')
UCA_clones <- getTreesAndUCAs(hclones, all_igdata, quiet = 5, chain = "H",
                              dir = outdir,  exec = exec, nproc = nproc,
                              id = paste0(base_id, "_heavy"),
                              resolve_germ = resolve, check_genes = checkGenes,
                              references = references, rm_temp = FALSE,
                              model_folder = file.path(model_folder_base, "human_B_heavy"))
message('saving hclone UCAs')
saveRDS(UCA_clones, file.path(outdir, paste0(base_id, "_uca_hclones.rds")))

message('done')
