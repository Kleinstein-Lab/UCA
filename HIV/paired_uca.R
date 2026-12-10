
library(alakazam)
library(dowser)
library(dplyr)
library(ggplot2)
library(seqinr)
library(shazam)

nproc <- 15
base_name <- ".../.../HIV/vrc01"
references <- readIMGT(".../.../programs/imgt/human/vdj")
model_folder_base <- ".../.../default_models"
exec <- ".../.../programs/igphyml_new/igphyml/src/igphyml"

print('reading in and preparing data')
lh_data <- airr::read_rearrangement(file.path(base_name, "linearham", "vrc01.tsv"))
lh_data$clone_id <- lh_data$junction_length
lh_data$cell_id <- lh_data$sequence_id
lh_data <- createGermlines(lh_data, references)

paired_data <- airr::read_rearrangement(file.path(base_name, "paired", "processed", "updated_data.tsv"))
paired_data <- paired_data[-54,]
paired_data <- createGermlines(paired_data, references)

print('starting all comb')
comb <- rbind(lh_data, paired_data)
comb <- resolveLightChains(comb, nproc = nproc)
comb <- createGermlines(comb, references, nproc = nproc, trim_lengths = TRUE, 
                        clone = "clone_subgroup_id")

saveRDS(comb, file.path(base_name, "paired", "combined_comb.rds"))

print('formatting HL clone')
clones <- formatClones(comb, nproc = nproc, chain = "HL", split_light = TRUE)

print('uca starting')
start <- proc.time()
UCA_clones <- getTreesAndUCAs(clones, comb, dir = file.path(base_name, "paired", "HL"),
                              clone = "clone_subgroup_id",
                              exec = exec, rm_temp = FALSE, quiet = 5,
                              model_folder = file.path(model_folder_base, "human_B_heavy"),
                              model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                              model_folder_igl = file.path(model_folder_base, "human_B_lambda"),
                              nproc = nproc, references = references, 
                              chain = "HL", partition = "hl")
end <- proc.time() 
saveRDS(UCA_clones, file.path(base_name, "paired", "comb_uca_hlclones.rds"))
elapsed_time <- end - start
elapsed_time <- elapsed_time[3]
sink(file.path(base_name, "paired", "comb_paired_time.txt"))
cat(elapsed_time)
sink()
print('done with HL comb')

# this is for the H chain only 
print("formatting H clone")
comb <- createGermlines(comb, references, nproc = nproc, trim_lengths = TRUE, 
                        clone = "clone_id")
saveRDS(comb, file.path(base_name, "paired", "combined_hcomb.rds"))
clones <- formatClones(comb, nproc = nproc, chain = "H")

print('uca starting')
start <- proc.time()
UCA_clones <- getTreesAndUCAs(clones, comb, dir = file.path(base_name, "paired", "H"),
                              exec = exec, rm_temp = FALSE, quiet = 5,
                              model_folder = file.path(model_folder_base, "human_B_heavy"),
                              nproc = nproc, references = references, 
                              chain = "H")
end <- proc.time() 
saveRDS(UCA_clones, file.path(base_name, "paired", "comb_uca_hclones.rds"))
elapsed_time <- end - start
elapsed_time <- elapsed_time[3]
sink(file.path(base_name, "paired", "hcomb_paired_time.txt"))
cat(elapsed_time)
sink()

print('done with H comb')