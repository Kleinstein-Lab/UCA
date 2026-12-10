library(dowser)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(purrr)
library(scales)
library(scoper)
library(shazam)
library(stringr)
library(tidyr)
library(tidyverse)

int_dir <- ".../.../intermediates/runs_dir"
nproc <- 15

# ------------------------------------------------------------------------------
# --- 1. Combine the subsetted data  -------------------------------------------
# ------------------------------------------------------------------------------
UCA_clones <- do.call(rbind, parallel::mclapply(1:10, function(x){
  readRDS(file.path(int_dir, paste0("UCA_clones_kim_", x, ".rds")))
}, mc.cores = nproc))
saveRDS(UCA_clones, file.path(".../...", "UCA_clones_kim.rds"))

# ------------------------------------------------------------------------------
# --- 2. Find the shared mutations ---------------------------------------------
# ------------------------------------------------------------------------------

find_shared_mutations <- function(clones, data, threshold = 0, nproc = 1, kd_values = NULL){
  per_clone_results <- parallel::mclapply(1:nrow(clones), function(x){
    sub_data <- data[data$clone_subgroup_id == clones$clone_id[x],]
    if(nrow(sub_data) == 0) return(NULL)
    
    loci <- unique(sub_data$locus)
    
    # --- per-locus analysis ---
    per_locus_results <- lapply(loci, function(loc){
      loc_data <- sub_data[sub_data$locus == loc, ]
      if(nrow(loc_data) == 0) return(NULL)
      
      regions <- as.character(shazam::setRegionBoundaries(
        unique(loc_data$junction_length),
        loc_data$germline_alignment_d_mask[1],
        shazam::IMGT_VDJ_BY_REGIONS)@boundaries)
      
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
        
        if("*" %in% seq_aa) print(loc_data$sequence_id[i])
        
        muts <- which(uca_aa != seq_aa & uca_aa != "X" & seq_aa != "X")
        if(length(muts) == 0) next
        
        # bnabs by elisa testing 
        elisa_val <- loc_data$elisa[i]
        mab <- elisa_val == TRUE
        mab_seq <- if(elisa_val == "untested") NA_character_ else loc_data$sequence_id[i]
        
        # bnabs by kd testing 
        # --- KD lookup ---
        kd <- NA_real_
        if(!is.null(kd_values)){
          id_col <- if(loc == "IGH") "h_id" else "l_id"
          match_row <- which(kd_values[[id_col]] == loc_data$sequence_id[i])
          if(length(match_row) > 1){
            # reduce down to just 1 -- find matching cell and indx
            cell <- loc_data$cell_id[i]
            alt_id_col <- if(loc == "IGH") "l_id" else "h_id"
            alt_seq_id <- sub_data$sequence_id[sub_data$cell_id == cell]
            alt_seq_id <- alt_seq_id[alt_seq_id != loc_data$sequence_id[i]]
            match_row_alt <- which(kd_values[[alt_id_col]] == alt_seq_id)
            match_row <- intersect(match_row, match_row_alt)
          }
          if(length(match_row) == 1) kd <- kd_values$K_D_nM[match_row]
          if(length(match_row) == 1) mab <- TRUE
          if(length(match_row) == 1) mab_seq <- loc_data$sequence_id[i]
        }
        
        mut_list[[counter]] <- dplyr::tibble(
          clone_id = loc_data$clone_id[i],
          convergent_clone_id = loc_data$convergent_clone_id[i],
          sequence_id = loc_data$sequence_id[i],
          donor = loc_data$subject_id[i],
          mab = mab,
          mab_sequence = mab_seq,
          kd = kd,
          locus = loc,
          position = muts,
          region = regions_aa[muts],
          uca_aa = uca_aa[muts],
          seq_aa = seq_aa[muts])
        counter <- counter + 1
      }
      
      mut_df <- dplyr::bind_rows(mut_list)
      if(nrow(mut_df) == 0) return(NULL)
      
      # --- within-clone filtering (per locus) ---
      clone_size <- nrow(loc_data)
      
      mut_df %>%
        dplyr::group_by(clone_id, convergent_clone_id, donor, locus, position, region, uca_aa, seq_aa) %>%
        dplyr::summarise(count = dplyr::n(),
                         mab = any(mab, na.rm = TRUE),
                         mab_sequence = {
                           seqs <- unique(mab_sequence[!is.na(mab_sequence)])
                           if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
                         },
                         kd = {
                           vals <- unique(kd[!is.na(kd)])
                           if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
                         }, 
                         .groups = "drop") %>%
        dplyr::mutate(mab_sequence = dplyr::if_else(mab_sequence == "", NA_character_, mab_sequence),
                      clone_size = clone_size,
                      freq = count / clone_size) %>%
        dplyr::filter(freq >= threshold)
    })
    
    dplyr::bind_rows(per_locus_results)
    
  }, mc.cores = nproc)
  
  # combine across all clones
  mut_df_all <- dplyr::bind_rows(per_clone_results)
  if(nrow(mut_df_all) == 0) return(NULL)
  
  # ----------------------------------------------------------------------------
  # --- convergent clone analysis (locus-aware) ---
  # ----------------------------------------------------------------------------
  group_sizes <- data %>%
    dplyr::filter(clone_subgroup_id %in% clones$clone_id) %>%
    dplyr::filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    dplyr::distinct(convergent_clone_id, locus, clone_subgroup_id) %>%
    dplyr::count(convergent_clone_id, locus, name = "total_clones")
  
  total_seq_sizes <- data %>%
    dplyr::filter(clone_subgroup_id %in% clones$clone_id) %>%
    dplyr::filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    dplyr::distinct(convergent_clone_id, locus, sequence_id) %>%
    dplyr::count(convergent_clone_id, locus, name = "total_count")
  
  public_shared <- mut_df_all %>%
    dplyr::group_by(convergent_clone_id, locus, position, region, seq_aa) %>%
    dplyr::summarise(
      uca_aa = paste(unique(uca_aa), collapse = ","),
      donor = paste(unique(donor), collapse = ","),
      mab = any(mab, na.rm = TRUE),
      mab_sequence = {
        seqs <- unique(unlist(strsplit(mab_sequence[!is.na(mab_sequence)], ",")))
        if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
      },
      kd = {
        vals <- unique(unlist(strsplit(kd[!is.na(kd)], ",")))
        if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
      },
      n_clones = dplyr::n_distinct(clone_id),
      observed_count = sum(count),
      .groups = "drop") %>%
    dplyr::left_join(group_sizes, by = c("convergent_clone_id", "locus")) %>%
    dplyr::left_join(total_seq_sizes, by = c("convergent_clone_id", "locus")) %>%
    dplyr::mutate(
      freq_across_clones = n_clones / total_clones,
      total_freq = observed_count / total_count)
  
  return(list(within_clone = mut_df_all, across_clones = public_shared))
}

find_unique_mutations <- function(clones, data, threshold = 0, nproc = 1, kd_values = NULL){
  per_clone_results <- parallel::mclapply(1:nrow(clones), function(x){
    sub_data <- data[data$clone_subgroup_id == clones$clone_id[x],]
    if(nrow(sub_data) == 0) return(NULL)

    loci <- unique(sub_data$locus)

    per_locus_results <- lapply(loci, function(loc){
      loc_data <- sub_data[sub_data$locus == loc, ]
      if(nrow(loc_data) == 0) return(NULL)

      regions <- as.character(shazam::setRegionBoundaries(
        unique(loc_data$junction_length),
        loc_data$germline_alignment_d_mask[1],
        shazam::IMGT_VDJ_BY_REGIONS)@boundaries)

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

        if("*" %in% seq_aa) print(loc_data$sequence_id[i])

        muts <- which(uca_aa != seq_aa & uca_aa != "X" & seq_aa != "X")
        if(length(muts) == 0) next

        elisa_val <- loc_data$elisa[i]
        mab <- elisa_val == TRUE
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
          if(length(match_row) == 1) mab <- TRUE
          if(length(match_row) == 1) mab_seq <- loc_data$sequence_id[i]
        }

        mut_list[[counter]] <- dplyr::tibble(
          clone_id = loc_data$clone_id[i],
          convergent_clone_id = loc_data$convergent_clone_id[i],
          sequence_id = loc_data$sequence_id[i],
          donor = loc_data$subject_id[i],
          mab = mab,
          mab_sequence = mab_seq,
          kd = kd,
          locus = loc,
          position = muts,
          region = regions_aa[muts],
          uca_aa = uca_aa[muts],
          seq_aa = seq_aa[muts])
        counter <- counter + 1
      }

      mut_df <- dplyr::bind_rows(mut_list)
      if(nrow(mut_df) == 0) return(NULL)

      clone_size <- nrow(loc_data)

      mut_df %>%
        dplyr::group_by(clone_id, convergent_clone_id, donor, locus, position, region, uca_aa, seq_aa) %>%
        dplyr::summarise(count = dplyr::n(),
                         mab = any(mab, na.rm = TRUE),
                         mab_sequence = {
                           seqs <- unique(mab_sequence[!is.na(mab_sequence)])
                           if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
                         },
                         kd = {
                           vals <- unique(kd[!is.na(kd)])
                           if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
                         },
                         .groups = "drop") %>%
        dplyr::mutate(mab_sequence = dplyr::if_else(mab_sequence == "", NA_character_, mab_sequence),
                      clone_size = clone_size,
                      freq = count / clone_size) %>%
        dplyr::filter(freq >= threshold)
    })

    dplyr::bind_rows(per_locus_results)

  }, mc.cores = nproc)

  mut_df_all <- dplyr::bind_rows(per_clone_results)
  if(nrow(mut_df_all) == 0) return(NULL)

  # ---------------------------------------------------------------------------
  # --- unique mutation analysis: mutations private to a single clone ---
  # ---------------------------------------------------------------------------
  group_sizes <- data %>%
    dplyr::filter(clone_subgroup_id %in% clones$clone_id) %>%
    dplyr::filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    dplyr::distinct(convergent_clone_id, locus, clone_subgroup_id) %>%
    dplyr::count(convergent_clone_id, locus, name = "total_clones")

  total_seq_sizes <- data %>%
    dplyr::filter(clone_subgroup_id %in% clones$clone_id) %>%
    dplyr::filter(convergent_clone_id %in% mut_df_all$convergent_clone_id) %>%
    dplyr::distinct(convergent_clone_id, locus, sequence_id) %>%
    dplyr::count(convergent_clone_id, locus, name = "total_count")

  private_unique <- mut_df_all %>%
    dplyr::group_by(convergent_clone_id, locus, position, region, seq_aa) %>%
    dplyr::summarise(
      uca_aa = paste(unique(uca_aa), collapse = ","),
      donor = paste(unique(donor), collapse = ","),
      mab = any(mab, na.rm = TRUE),
      mab_sequence = {
        seqs <- unique(unlist(strsplit(mab_sequence[!is.na(mab_sequence)], ",")))
        if(length(seqs) == 0) NA_character_ else paste(seqs, collapse = ",")
      },
      kd = {
        vals <- unique(unlist(strsplit(kd[!is.na(kd)], ",")))
        if(length(vals) == 0) NA_character_ else paste(vals, collapse = ",")
      },
      n_clones = dplyr::n_distinct(clone_id),
      clone_id = paste(unique(clone_id), collapse = ","),
      observed_count = sum(count),
      .groups = "drop") %>%
    dplyr::filter(n_clones == 1) %>%          # <-- unique: only one clone carries it
    dplyr::left_join(group_sizes, by = c("convergent_clone_id", "locus")) %>%
    dplyr::left_join(total_seq_sizes, by = c("convergent_clone_id", "locus")) %>%
    dplyr::mutate(
      freq_within_group = observed_count / total_count)

  return(list(within_clone = mut_df_all, unique_mutations = private_unique))
}


df <- readRDS(".../.../data_kim.rds")
kd_values <- read.csv(".../.../2022-12-05_ed_table_6.csv")

res <- find_shared_mutations(clones = UCA_clones, data = df, 
                             threshold = 0, nproc = nproc, kd_values = kd_values)

across <- res$across_clones
within <- res$within_clone

saveRDS(within, 
        file.path('.../.../', 
                  "within_clone_shared_mutations_kim.rds"))
saveRDS(across, 
        file.path('.../.../',
                  "across_clone_shared_mutations_kim.rds"))

uniq_res <- find_unique_mutations(clones = UCA_clones, data = df, threshold = 0, 
                                  nproc = nproc, kd_values = kd_values)
                                  
                                  across <- res$across_clones
across <- uniq_res$unique_mutations
within <- uniq_res$within_clone

saveRDS(within, 
        file.path('.../.../', 
                  "within_clone_single_mutations_kim.rds"))
saveRDS(across, 
        file.path('.../.../',
                  "across_clone_single_mutations_kim.rds"))
