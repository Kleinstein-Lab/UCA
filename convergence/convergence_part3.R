library(dplyr)
library(dowser)
library(shazam)

# --- paths --------------------------------------------------------------------
base_dir <- "convergence"
out_dir <- base_dir
int_dir <- ".../.../convergence/intermediates_kim/runs_dir"

nproc <- 15

# ------------------------------------------------------------------------------
# --- 1. Combine the subsetted data  -------------------------------------------
# ------------------------------------------------------------------------------
uca_path <- file.path(base_dir, "UCA_clones_kim_full.rds")

if(file.exists(uca_path)){
  UCA_clones <- readRDS(uca_path)
} else {
  UCA_clones <- do.call(rbind, parallel::mclapply(1:10, function(x){
    readRDS(file.path(int_dir, paste0("UCA_clones_kim_", x, ".rds")))
  }, mc.cores = nproc))
  saveRDS(UCA_clones, uca_path)
}

# ------------------------------------------------------------------------------
# --- 2. Find the shared mutations ---------------------------------------------
# ------------------------------------------------------------------------------
callMutations <- function(clones, data, nproc = 1, kd_values = NULL){
  per_clone_results <- parallel::mclapply(1:nrow(clones), function(x){
    sub_data <- data[data$clone_subgroup_id == clones$clone_id[x],]
    if(nrow(sub_data) == 0) return(NULL)
    
    loci <- unique(sub_data$locus)
    
    # --- per-locus analysis ---
    per_locus_results <- lapply(loci, function(loc){
      loc_data <- sub_data[sub_data$locus == loc, ]
      if(nrow(loc_data) == 0) return(NULL)
      
      regions <- as.character(setRegionBoundaries(
        unique(loc_data$junction_length),
        loc_data$germline_alignment_d_mask[1],
        IMGT_VDJ_BY_REGIONS)@boundaries)
      
      if(loc == "IGH"){
        uca <- clones$UCA[[x]]$gapped[1]
      } else{
        uca <- clones$UCA[[x]]$gapped[2]
      }
      
      if(nchar(uca) != length(regions)){
        diff <- abs(length(regions) - nchar(uca))
        if(nchar(uca) < length(regions)){
          uca <- paste0(uca, paste(rep("N", diff), collapse = ""))
        } else{
          regions <- append(regions, rep("fwr4", diff))
        }
      }
      
      regions_aa <- regions[seq(1, length(regions), by = 3)]
      uca_aa <- strsplit(alakazam::translateDNA(uca), "")[[1]]
      
      mut_list <- vector("list", nrow(loc_data))
      counter <- 1
      
      for(i in seq_len(nrow(loc_data))){
        seq_nt <- loc_data$sequence_alignment[i]
        seq_nt <- alakazam::padSeqEnds(seq_nt)
        seq_aa <- strsplit(alakazam::translateDNA(seq_nt), "")[[1]]
        
        n_aa <- min(length(uca_aa), length(seq_aa))
        uca_cmp <- uca_aa[seq_len(n_aa)]
        seq_cmp <- seq_aa[seq_len(n_aa)]
        
        muts <- which(uca_cmp != seq_cmp & uca_cmp != "X" & seq_cmp != "X")
        if(length(muts) == 0) next
        
        elisa_val <- loc_data$elisa[i]
        mab_seq <- if(elisa_val == "untested") NA_character_ else loc_data$sequence_id[i]
        
        kd <- NA_real_
        if(!is.null(kd_values)){
          id_col <- if(loc == "IGH") "h_id" else "l_id"
          match_row <- which(kd_values[[id_col]] == loc_data$sequence_id[i])
          if(length(match_row) > 1){
            cell <- loc_data$cell_id[i]
            alt_id_col <- if(loc == "IGH") "l_id" else "h_id"
            alt_seq_id <- sub_data$sequence_id[sub_data$cell_id == cell]
            alt_seq_id <- alt_seq_id[alt_seq_id != loc_data$sequence_id[i]]
            match_row_alt <- which(kd_values[[alt_id_col]] == alt_seq_id)
            match_row <- intersect(match_row, match_row_alt)
          }
          if(length(match_row) == 1) kd <- kd_values$K_D_nM[match_row]
          if(length(match_row) == 1) mab_seq <- loc_data$sequence_id[i]
        }
        
        mut_list[[counter]] <- tibble(
          clone_subgroup_id = loc_data$clone_subgroup_id[i],
          convergent_clone_id = loc_data$convergent_clone_id[i],
          sequence_id = loc_data$sequence_id[i],
          donor = loc_data$subject_id[i],
          mab_sequence = mab_seq,
          kd = kd,
          locus = loc,
          position = muts,
          region = regions_aa[muts],
          uca_aa = uca_aa[muts],
          seq_aa = seq_aa[muts])
        counter <- counter + 1
      }
      
      mut_df <- bind_rows(mut_list)
      if(nrow(mut_df) == 0) return(NULL)
      
      # --- within-clone filtering (per locus) ---
      clone_size <- nrow(loc_data)
      
      mut_df %>%
        group_by(clone_subgroup_id, convergent_clone_id, donor, locus, position, region, uca_aa, seq_aa) %>%
        summarise(count = n(),
                  mab_sequence = {
                    seqs <- unique(mab_sequence[!is.na(mab_sequence)])
                    if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
                  },
                  kd = {
                    vals <- unique(kd[!is.na(kd)])
                    if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
                  }, 
                  .groups = "drop") %>%
        mutate(mab_sequence = if_else(mab_sequence == "", NA_character_, mab_sequence),
               clone_size = clone_size,
               freq = count / clone_size)
    })
    
    bind_rows(per_locus_results)
    
  }, mc.cores = nproc)
  
  mut_df_all <- bind_rows(per_clone_results)
  if(nrow(mut_df_all) == 0) return(NULL)
  
  mut_df_all
}

summariseMutations <- function(mut_df_all, clones, data){
  group_sizes <- data %>%
    filter(clone_subgroup_id %in% clones$clone_id) %>%
    filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    distinct(convergent_clone_id, locus, clone_subgroup_id) %>%
    count(convergent_clone_id, locus, name = "total_clones")
  
  total_seq_sizes <- data %>%
    filter(clone_subgroup_id %in% clones$clone_id) %>%
    filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    distinct(convergent_clone_id, locus, sequence_id) %>%
    count(convergent_clone_id, locus, name = "total_count")
  
  total_donor_sizes <- data %>%
    filter(clone_subgroup_id %in% clones$clone_id) %>%
    filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    distinct(convergent_clone_id, locus, subject_id) %>%
    count(convergent_clone_id, locus, name = "total_donors")
  
  grouped <- mut_df_all %>%
    group_by(convergent_clone_id, locus, position, region, seq_aa) %>%
    summarise(
      n_donors = n_distinct(donor),
      n_clones = n_distinct(clone_subgroup_id),
      uca_aa = paste(unique(uca_aa), collapse = ","),
      donor = paste(unique(donor), collapse = ","),
      clone_subgroup_id = paste(unique(clone_subgroup_id), collapse = ","),
      mab_sequence = {
        seqs <- unique(unlist(strsplit(mab_sequence[!is.na(mab_sequence)], ",")))
        if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
      },
      kd = {
        vals <- unique(unlist(strsplit(kd[!is.na(kd)], ",")))
        if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
      },
      observed_count = sum(count),
      .groups = "drop") %>%
    left_join(group_sizes, by = c("convergent_clone_id", "locus")) %>%
    left_join(total_seq_sizes, by = c("convergent_clone_id", "locus")) %>%
    left_join(total_donor_sizes, by = c("convergent_clone_id", "locus")) %>%
    mutate(
      freq_across_donors = n_donors / total_donors,
      freq_across_clones = n_clones / total_clones,
      mut_freq = observed_count / total_count)
  
  list(convergent     = filter(grouped, n_donors > 1),
       donor_specific = filter(grouped, n_donors == 1))
}


df <- readRDS(file.path(base_dir, "data_kim_full.rds"))
kd_values <- readxl::read_excel(file.path(base_dir, "2022-12-05_ed_table_6.xlsx"))

mut_calls <- callMutations(clones = UCA_clones, data = df,
                           nproc = nproc, kd_values = kd_values)
res <- summariseMutations(mut_calls, clones = UCA_clones, data = df)

saveRDS(mut_calls, file.path(out_dir, "within_clone_mutations_kim.rds"))
saveRDS(res$convergent, file.path(out_dir, "across_clone_shared_mutations_kim.rds"))
saveRDS(res$donor_specific, file.path(out_dir, "across_clone_single_mutations_kim.rds"))
print("Done!")