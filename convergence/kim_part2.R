library(dowser)
library(dplyr)
library(ggplot2)
library(scoper)
library(shazam)
library(tidyverse)

imgt_dir <- '.../.../imgt'
int_dir <- ".../.../intermedidates/runs_dir"
model_folder_base <- ".../.../default_models"
model_folder = file.path(model_folder_base, "human_B_heavy")
model_folder_igk = file.path(model_folder_base, "human_B_kappa")
model_folder_igl = file.path(model_folder_base, "human_B_lambda")
nproc <- 15
references <- readIMGT(file.path(imgt_dir, "human", "vdj"))

args = commandArgs(trailingOnly=TRUE)
group_num = as.numeric(args[1])

print(group_num)
# ------------------------------------------------------------------------------
# --- 1. Subset the data -------------------------------------------------------
# ------------------------------------------------------------------------------
df <- readRDS(".../.../intermedidates/kim_data_grouped.rds")
df <- filter(df, group == group_num)

# ------------------------------------------------------------------------------
# --- 2. Create the germlines --------------------------------------------------
# ------------------------------------------------------------------------------
print('resolving light chains')
df <- resolveLightChains(df, nproc = nproc)

print('Creating germlines')
df <- createGermlines(data = df, references = references, trim_lengths = TRUE,
                      nproc = nproc, clone = "clone_subgroup_id")
saveRDS(df, file.path(int_dir, paste0(group_num, "_data_kim.rds")))

# --- Make sure the traits have non NA values
df$isotype[is.na(df$isotype)] <- "unknown"
# --- Make sure the lengths are actually numbers
df$v_germline_length <- as.numeric(df$v_germline_length)
df$d_germline_length <- as.numeric(df$d_germline_length)
df$j_germline_length <- as.numeric(df$j_germline_length)
saveRDS(df, file.path(int_dir, paste0(group_num, "_data_kim.rds")))

# ------------------------------------------------------------------------------
# --- 3. Format Clones ---------------------------------------------------------
# ------------------------------------------------------------------------------
print('Formatting clones')
traits = c("convergent_clone_id", "isotype", "gex_anno", "timepoint", "tissue", "elisa", "compartment")
clones <- formatClones(df, traits = traits, nproc = nproc, chain = "HL", split_light = TRUE)
df$clone_id <- df$clone_subgroup_id

# ------------------------------------------------------------------------------
# --- 4. Find the UCAs ---------------------------------------------------------
# ------------------------------------------------------------------------------
print('Starting UCA analysis')
clones <- getTreesAndUCAs(clones = clones, data = df, quiet = 5, chain = "HL",
                          partition = "hl", subsample_size = 25, id = group_num,
                          clone = 'clone_subgroup_id',
                          exec = ".../.../igphyml/src/igphyml",
                          nproc = nproc, references = references,
                          model_folder = model_folder,
                          model_folder_igk = model_folder_igk,
                          model_folder_igl = model_folder_igl,
                          dir = int_dir, 
                          rm_temp = F)
saveRDS(clones, file.path(int_dir, paste0("UCA_clones_kim_", group_num, ".rds")))
print('DONE')