library(dowser)
library(dplyr)

args = commandArgs(trailingOnly=TRUE)
subsampling_size = as.numeric(args[1])
nproc = as.numeric(args[2])

# this is to test the speed of the uca process with various nproc and seq amount
references <- readIMGT(".../.../imgt/human/vdj")
model_folder_base <- ".../.../default_models"

print('reading in clones')
clones <- readRDS(file.path(".../.../speed", 
                    paste0(subsampling_size, "_clones.rds")))
data <- airr::read_rearrangement(".../.../normal_sims/bcr_phylo_igblast_data_cg.tsv")
data <- filter(data, clone_id %in% clones$clone_id)
data$v_germline_length <- as.numeric(data$v_germline_length)
data$d_germline_length <- as.numeric(data$d_germline_length)
data$j_germline_length <- as.numeric(data$j_germline_length)


print('starting UCA process')
timing <- system.time({
  UCA_clones <- getTreesAndUCAs(clones, data, quiet = 5, chain = "H",
                                dir = file.path(".../.../speed_table/uca", subsampling_size, nproc),
                                exec = ".../.../igphyml/src/igphyml",
                                model_folder = file.path(model_folder_base, "human_B_heavy"), 
                                references = references, rm_temp = FALSE, nproc = nproc, 
                                fill_gaps = FALSE)
})
sink(file.path(".../.../speed_table/uca", subsampling_size, nproc, "timing.txt"))
print(timing["elapsed"])
sink()

# save the UCA data 
UCA_clones$subsample_size <- subsampling_size
saveRDS(UCA_clones, file.path(".../.../speed_table/uca",
                              paste0(subsampling_size, "_", nproc, "_uca_clones.rds")))
print('done')