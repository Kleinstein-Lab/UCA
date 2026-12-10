library(alakazam)
library(dowser)
library(dplyr)
library(ggplot2)
library(seqinr)
library(shazam)

args = commandArgs(trailingOnly=TRUE)
nproc_test = as.numeric(args[1])

nproc <- 10
base_name <- ".../.../HIV/vrc01"
references <- readIMGT(".../.../imgt/human/vdj")
igblast <- '.../.../ncbi-igblast-1.22.0'
model_folder_base <- ".../.../default_models"
exec = ".../.../igphyml/src/igphyml"
source(file.path(base_name, "igblast_funcs.R"))

print('LH comp started')
lh_data <- assignGenes(file = file.path(base_name, "linearham","vrc01.fasta"), 
                       igblast=igblast,
                       refs=file.path(igblast, "database"),
                       outfile=file.path(base_name, "linearham", "vrc01.tsv"),
                       nproc = nproc)
lh_data <- addGaps(lh_data, gapdb=".../.../imgt",
                   organism="human", locus="Ig")
lh_data <- filter(lh_data, !is.na(junction))
airr::write_rearrangement(lh_data, file.path(base_name, "linearham", "vrc01.tsv"))
lh_data$clone_id <- lh_data$junction_length
lh_data$cell_id <- lh_data$sequence_id

lh_data <- createGermlines(lh_data, references, nproc = nproc, trim_lengths = TRUE)
clones <- formatClones(lh_data, nproc = nproc)


start <- proc.time()
UCA_clones <- getTreesAndUCAs(clones, lh_data, dir = file.path(base_name, "linearham"),
                              build = "igphyml", exec = exec,
                              rm_temp = FALSE, 
                              model_folder = file.path(model_folder_base, "human_B_heavy"),
                              model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                              model_folder_igl = file.path(model_folder_base, "human_B_lambda"),
                              references = references, quiet = 5,
                              igblast = igblast,
                              igblast_database = file.path(igblast, "database"),
                              ref_path = ".../.../imgt", nproc = nproc_test)
end <- proc.time()
saveRDS(UCA_clones, file.path(base_name, "linearham", "vrc01_uca_clones.rds"))
elapsed_time <- end - start
elapsed_time <- elapsed_time[3]
sink(file.path(base_name, "linearham", "lh_time_vrc01.txt"))
cat(elapsed_time)
sink()

print('LH comp done')
print('pc64 started')

lh_data <- assignGenes(file = file.path(base_name, "linearham","pc64.fasta"), 
                       igblast=igblast,
                       refs=file.path(igblast, "database"),
                       outfile=file.path(base_name, "linearham", "pc64.tsv"),
                       nproc = nproc)
lh_data <- addGaps(lh_data, gapdb="/.../.../imgt",
                   organism="human", locus="Ig")
lh_data <- filter(lh_data, !is.na(junction))
airr::write_rearrangement(lh_data, file.path(base_name, "linearham", "pc64.tsv"))
lh_data$clone_id <- lh_data$junction_length
lh_data$cell_id <- lh_data$sequence_id

lh_data <- createGermlines(lh_data, references, nproc = nproc, trim_lengths = TRUE)
clones <- formatClones(lh_data, nproc = nproc)
start <- proc.time()
UCA_clones <- getTreesAndUCAs(clones, lh_data, dir = file.path(base_name, "linearham"),
                              build = "igphyml", exec = exec,
                              rm_temp = FALSE, 
                              model_folder = file.path(model_folder_base, "human_B_heavy"),
                              model_folder_igk = file.path(model_folder_base, "human_B_kappa"),
                              model_folder_igl = file.path(model_folder_base, "human_B_lambda"),
                              nproc = nproc_test, references = references, quiet = 5,
                              igblast = igblast,
                              igblast_database = file.path(igblast, "database"),
                              ref_path = ".../.../imgt")
end <- proc.time()
saveRDS(UCA_clones, file.path(base_name, "linearham", "pc64_uca_clones.rds"))
elapsed_time <- end - start
elapsed_time <- elapsed_time[3]
sink(file.path(base_name, "linearham", "lh_time_pc64.txt"))
cat(elapsed_time)
sink()

print('pc64 comp done')