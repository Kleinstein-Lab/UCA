library(dowser)
library(dplyr)
library(ggplot2)
library(scoper)
library(shazam)
library(tidyverse)
igblast_dir <- '.../.../igblast/ncbi-igblast-1.22.0'
imgt_dir <- '.../.../imgt'
int_dir <- '.../.../intermediates'
model_folder_base <- ".../.../default_models"
model_folder = file.path(model_folder_base, "human_B_heavy")
model_folder_igk = file.path(model_folder_base, "human_B_kappa")
model_folder_igl = file.path(model_folder_base, "human_B_lambda")
nproc <- 25

source(file.path('.../.../intermediates', 'igblast_funcs.R'))

add_missing_cols <- function(df, cols) {
  missing <- setdiff(cols, names(df))
  for (col in missing) {
    df[[col]] <- NA
  }
  df
}

rerunClustering <- function(heavy, light, subject_id, int_dir, imgt_dir, nproc = 1){
  # --- subset the data  ------------------------------------------------------
  print(paste('Data for', subject_id, "subsetting"))
  heavy_tmp <- filter(heavy, donor == subject_id)
  light_tmp <- filter(light, donor == subject_id)
  
  all_cols <- union(names(heavy_tmp), names(light_tmp))
  heavy_tmp <- add_missing_cols(heavy_tmp, all_cols)
  light_tmp <- add_missing_cols(light_tmp, all_cols)  
  
  data <- dplyr::bind_rows(heavy_tmp[, all_cols], light_tmp[, all_cols])
  
  # --- redo the igblasting ----------------------------------------------------
  print(paste0('Doing IgBLAST for', subject_id))
  data$sequence_alignment <- gsub("\\.", "", data$sequence_alignment)
  data$sequence_alignment <- gsub("-", "", data$sequence_alignment)
  
  dfToFasta(data, file.path(int_dir, paste0(subject_id, ".fasta")),
            seq = "sequence_alignment")
  
  data <- assignGenes(file.path(int_dir, paste0(subject_id, ".fasta")), 
                      igblast=igblast_dir,
                      refs=file.path(igblast_dir, "database"),
                      outfile=file.path(int_dir, paste0(subject_id, "_igblast.tsv")), 
                      nproc = nproc)
  data <- addGaps(data, gapdb = imgt_dir, organism = 'human', locus = 'Ig', nproc = nproc)
  data <- filter(data, !is.na(junction))
  data <- airr::write_rearrangement(data, file.path(int_dir, paste0(subject_id, "_igblast.tsv")))
  
  # --- remove the really short sequences --------------------------------------
  print(paste0('Performing additional QC for ', subject_id))
  # under 285 informative sites 
  data <- data %>%
    mutate(informative_sites = stringr::str_count(sequence_alignment, "[ACGT]")) %>%
    filter(locus != "IGH" | informative_sites >= 285)
  
  # use slideWindowsDb and remove any potential pcr-chimeras
  rm_seq <- slideWindowDb(data, sequenceColumn = "sequence_alignment", 
                          germlineColumn = "germline_alignment", mutThresh = 6, 
                          windowSize = 10, nproc = nproc)
  data <- data[!rm_seq,]
  data <- airr::write_rearrangement(data, file.path(int_dir, paste0(subject_id, "_igblast.tsv")))
  
  # -- add back in the info from the publication -------------------------------
  # Get extra cols from either tmp df (they have the same cols, so just use one)
  extra_cols <- setdiff(colnames(heavy_tmp), c(colnames(data), "clone_id"))
  
  # Combine heavy and light tmp, keeping only sequence_id + extra cols
  tmp_combined <- rbind(heavy_tmp[, c("sequence_id", extra_cols)],
                        light_tmp[, c("sequence_id", extra_cols)])
  
  # Single merge
  data <- merge(data, tmp_combined, by = "sequence_id", all.x = TRUE)
  
  # --- redo the clonal identification -----------------------------------------
  print(paste0('Doing clonal identification for', subject_id))
  
  # determine the threshold
  data <- distToNearest(data, model = "ham", normalize = "len", 
                        cellIdColumn = "cell_id", nproc = nproc)
  threshold <- findThreshold(data$dist_nearest, method = "density")
  thr <- round(threshold@threshold, 2)
  if(is.na(thr)){
    thr <- 0.1
  }
  data <- hierarchicalClones(data, threshold=thr, nproc = nproc, cell_id = "cell_id")
  data$clone_id <- paste0(subject_id, "_", data$clone_id)
  
  # add subject_id
  data$subject_id <- subject_id
  data <- airr::write_rearrangement(data, file.path(int_dir, paste0(subject_id, "_igblast.tsv")))
  
  # --- return data ------------------------------------------------------------
  return(data)
}

heavy <- airr::read_rearrangement('.../.../kim_data/WU368_kim_et_al_nature_2022_bcr_heavy.tsv')
heavy$cell_id[is.na(heavy$cell_id)] <- heavy$sequence_id[is.na(heavy$cell_id)]
light <- airr::read_rearrangement('.../.../kim_data/WU368_kim_et_al_nature_2022_bcr_light.tsv')
light <- filter(light, cell_id %in% heavy$cell_id)

# ------------------------------------------------------------------------------
# --- 1. Get the data ----------------------------------------------------------
# ------------------------------------------------------------------------------
print('Prepare the data')
df <- do.call(rbind, lapply(unique(heavy$donor), function(x){
  print(x)
  rerunClustering(heavy, light, x, int_dir, imgt_dir, nproc = nproc)
}))

df$elisa[is.na(df$elisa)] <- "untested"
df$compartment[is.na(df$compartment)] <- "Unknown"
df$gex_anno[is.na(df$gex_anno)] <- "Unknown"
saveRDS(df, ".../.../data_kim.rds")

# ------------------------------------------------------------------------------
# --- 2. Get the convergent clone ids ------------------------------------------
# ------------------------------------------------------------------------------
print('Find convergent clones')

df <- hierarchicalClones(df, threshold=0.2, method="aa", linkage="single",
                         normalize="len", junction="junction", v_call="v_call",
                         j_call="j_call", clone="convergent_clone_id",
                         fields=NULL, cell_id="cell_id", locus="locus",
                         only_heavy=TRUE, split_light=FALSE, first=FALSE,
                         cdr3=FALSE, mod3=FALSE, max_n=0, nproc=nproc,
                         verbose=F, log=NULL, summarize_clones=FALSE)
saveRDS(df, ".../.../data_kim.rds")

# ------------------------------------------------------------------------------
# --- 3. Prepare the data for UCA analysis -------------------------------------
# ------------------------------------------------------------------------------
# --- Filter down to only convergent clones
print('filtering down to only convergent clones')
df <- df %>%
  group_by(convergent_clone_id) %>%
  filter(n_distinct(subject_id) >= 2) %>%
  ungroup()

# --- Filter down to the sequence alignments such that they don't have stop codons
# --- These won't pass tree building so remove for QC and fair comparison
print('Removing sequences with stop codons')
aa_seqs <- unlist(parallel::mclapply(df$sequence_alignment, function(x){
  alakazam::translateDNA(x)
}, mc.cores = nproc))
has_stop <- grepl("\\*", aa_seqs)
stop_seqs <- df$sequence_id[has_stop]
df <- df[!has_stop, ]

# --- Get the groups --- #
# 1. count IGH per clone
clone_counts <- df %>%
  filter(locus == "IGH") %>%
  count(clone_id, name = "n_IGH")

# 2. sort clones descending (important for balance quality)
clone_counts <- clone_counts %>%
  arrange(desc(n_IGH))

# 3. initialize bins
k <- 10
bin_loads <- rep(0, k)

# 4. assign each clone to least-loaded bin
clone_counts$group <- NA_integer_

for (i in seq_len(nrow(clone_counts))) {
  b <- which.min(bin_loads)
  clone_counts$group[i] <- b
  bin_loads[b] <- bin_loads[b] + clone_counts$n_IGH[i]
}

# 5. join back to full df
df_grouped <- df %>%
  left_join(clone_counts %>% select(clone_id, group), by = "clone_id")

df_groups <- filter(df_group, !is.na(group))

saveRDS(df_grouped, ".../.../data_kim.rds")
saveRDS(df_grouped, ".../.../intermediates/kim_data_grouped.rds")
print('done')


