library(dowser)
library(dplyr)
library(shazam)

args = commandArgs(trailingOnly=TRUE)
subsampling_size = as.numeric(args[1])
dataset = as.character(args[2])
search = as.character(args[3])
chain = as.character(args[4])
resolved = as.logical(args[5])
ss_method = as.character(args[6])
nproc <- 12

message("\n\n\n\ndataset: ", dataset, "\nsubsample size: ", subsampling_size, 
        "\nsearch space: ", search, "\nchain: ", chain, "\nresolved: ", resolved, "\n\n\n\n")

# --- Base inputs --- #
references <- readIMGT(".../.../imgt/human/vdj")
model_folder_base <- ".../.../default_models"
exec <- ".../.../igphyml/src/igphyml"

message('reading in data')
if(dataset == "simble"){
  data <- airr::read_rearrangement('.../.../test_simble/normal_cg_igblast.tsv')
  data$v_germline_length <- as.numeric(data$v_germline_length)
  data$d_germline_length <- as.numeric(data$d_germline_length)
  data$j_germline_length <- as.numeric(data$j_germline_length)
  
  if(chain == "H"){
    data <- filter(data, locus == "IGH")
    data <- createGermlines(data, references, nproc = nproc, trim_lengths = TRUE)
  } else if(chain == "L"){
    data <- filter(data, locus != "IGH")
    data <- createGermlines(data, references, nproc = nproc, trim_lengths = TRUE)
  } else{
    data <- createGermlines(data, references, nproc = nproc, trim_lengths = TRUE,
                            clone = "clone_subgroup_id")
  }
  
  data <- observedMutations(data,
                            sequenceColumn="sequence_alignment",
                            germlineColumn="germline_alignment_d_mask",
                            regionDefinition=IMGT_V,
                            frequency=TRUE,
                            combine=TRUE,
                            nproc=nproc)
}else{
  # bcr-phylo
  data <- airr::read_rearrangement('.../.../normal_sims/bcr_phylo_igblast_data_cg.tsv')
  data$v_germline_length <- as.numeric(data$v_germline_length)
  data$d_germline_length <- as.numeric(data$d_germline_length)
  data$j_germline_length <- as.numeric(data$j_germline_length)
  
  data <- createGermlines(data, references, nproc = nproc, trim_lengths = TRUE)
  data <- observedMutations(data,
                            sequenceColumn="sequence_alignment",
                            germlineColumn="germline_alignment_d_mask",
                            regionDefinition=IMGT_V,
                            frequency=TRUE,
                            combine=TRUE,
                            nproc=nproc)
}

message('formatting clones')
if(dataset == "simble"){
  if(chain == "HL"){
    clones <- formatClones(data, nproc = nproc, chain = chain, split_light = TRUE, 
                           traits = "mu_freq")
  } else{
    clones <- formatClones(data, nproc = nproc, chain = chain, traits = "mu_freq")
  }
} else{
  clones <- formatClones(data, nproc = nproc, chain = chain, traits = "mu_freq")
}


message('starting UCA process')
dir_path <- file.path('/vast/palmer/scratch/kleinstein/cj448/subsampling', dataset,
                      ss_method, subsampling_size)

id <- if(resolved) 'resolved' else "standard"
id <- paste0(id, "_", chain)

partition <- if(chain == "HL") "hl" else "single"
split_l <- if(chain == "HL") TRUE else FALSE

UCA_clones <- getTreesAndUCAs(clones, data, 
                              quiet = 5, 
                              chain = chain,
                              dir = dir_path,
                              exec = exec,
                              subsampling_method = ss_method,
                              model_folder = file.path(model_folder_base, "human_B_heavy"),
                              model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                              model_folder_igl = file.path(model_folder_base, "human_B_lambda"),
                              nproc = nproc, 
                              references = references,
                              rm_temp = FALSE, 
                              subsample_size = subsampling_size, 
                              search = search, 
                              resolve_germ = resolved, 
                              id = id, 
                              partition = partition, 
                              split_light = split_l)

UCA_clones$subsample_size <- subsampling_size
saveRDS(UCA_clones, file.path(dir_path, paste0(id, "_uca_clones.rds")))

message('done')