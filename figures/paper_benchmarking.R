library(alakazam)
library(ape)
library(cowplot)
library(dowser)
library(dplyr)
library(ggbeeswarm)  
library(ggplot2)
library(ggpubr)
library(grid)
library(gridExtra)
library(gtable)
library(knitr)
library(kableExtra)
library(paletteer)
library(patchwork)
library(RColorBrewer)
library(shazam)
library(tidyr)
library(tidyverse)
library(ggtext)
library(ggh4x)

# 0. Base inputs and helper functions ------------------------------------------
nproc <- 15

splitDatasetLabel <- function(df, col = "dataset_label"){
  lab <- as.character(df[[col]])
  ds <- ifelse(grepl("^SimBLE", lab), "SimBLE", lab)
  df$sim_dataset <- factor(ds, levels = c(setdiff(unique(ds), "SimBLE"), "SimBLE"))
  df$sim_chain <- factor(ifelse(grepl("Light$", lab), "Light chain", "Heavy chain"),
                         levels = c("Heavy chain", "Light chain"))
  df
}

upperWhisker <- function(x){
  x <- x[!is.na(x)]
  q <- quantile(x, c(0.25, 0.75))
  max(x[x <= q[2] + 1.5 * diff(q)])
}

get_UCAs <- function(clone_id, clones){
  indx <- which(clones$clone_id == clone_id)
  germline_node <- ape::getMRCA(clones$trees[[indx]], clones$trees[[indx]]$tip.label)
  uca <- getNodeSeq(clones, node = germline_node, tree = clones$trees[[indx]])
  return(uca)
}

get_regions <- function(og_germ, junction_length){
  regions <- shazam::setRegionBoundaries(junction_length, 
                                         og_germ, 
                                         shazam::IMGT_VDJ_BY_REGIONS)@boundaries
  return(regions)
}

pad_germ <- function(og_germ){
  padding <- nchar(og_germ) %% 3
  if(padding > 0){
    padding <- 3 - padding
    og_germ <- paste0(og_germ, paste0(rep("N", padding), collapse = ""))
  }
  return(og_germ)
}

extra_codon <- function(og_germ, uca){
  if(nchar(og_germ) != nchar(uca)){
    diff <- nchar(og_germ) - nchar(uca)
    uca <- paste0(uca, paste(rep("N", diff), collapse = ""))
  }
  return(uca)
}

find_cuts <- function(regions){
  v_stop <- sum(regions %in% c("cdr1", "fwr1", "cdr2", "fwr2", "fwr3")) - 3
  junc_stop <- sum(regions %in% "cdr3") + 6
  return(c(v_stop, junc_stop))
}

get_junction <- function(og_germ, v_stop, junc_stop){
  og_junc <- substring(og_germ, v_stop + 1, v_stop + junc_stop)
  return(og_junc)
}

get_ham <- function(og_germ, uca, aa=FALSE){
  if(aa){
    value <- alakazam::seqDist(uca, og_germ, dist_mat = getAAMatrix())
  }else{
    value <- alakazam::seqDist(uca, og_germ)
  }
  return(value)
}

insert_dots <- function(x, dot_pos) {
  x_chars <- strsplit(x, "")[[1]]
  dot_pos <- as.integer(dot_pos)
  
  final_len <- length(x_chars)+length(dot_pos)
  result <- rep("", final_len)
  
  result[dot_pos] <- "."
  # fill remaining positions
  result[result == ""] <- x_chars
  paste(result, collapse = "")
}

cloneResults <- function(dataset, sim_type, chain = "H", resolved = FALSE, 
                         check_genes = TRUE, naive_data = NULL, nproc = 1){
  
  run_type <- if(resolved) "resolved" else "standard"
  constrained <- if(check_genes) "constrained" else "unconstrained"
  
  UCA_clones <- readRDS(file.path(".../.../final_uca_sims", 
                                  dataset, sim_type, "uca_outputs",
                                  paste0(dataset, "_", run_type, "_", constrained, 
                                         "_uca_", tolower(chain), "clones.rds")))
  
  junc_results <- do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x){
    print(x)
    tmp <- strsplit(x, "_")[[1]]
    
    if(dataset == "simble"){
      time <- as.numeric(tmp[1])
      clone <- as.numeric(tmp[2])
    } else{
      time <- as.numeric(tmp[2])
      clone <- as.numeric(tmp[1])
    }

    
    if(UCA_clones$data[[which(UCA_clones$clone_id == x)]]@phylo_seq == "hlsequence"){
      loci <- c("heavy", "light")
    } else{
      loci <- "heavy"
    } 
    
    loci_res <- c()
    
    for(i in loci){
      if(i == "heavy"){
        uca <- get_UCAs(x, UCA_clones)[[1]]
      } else{
        uca <- get_UCAs(x, UCA_clones)[[2]]
      }
      
      if(dataset != "simble"){
        naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
        naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
        naive_name <- sub("_leaf.*$", "", naive_name)
        og_germ <- naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
        junc_length <- naive_data$junction_length[naive_data$sequence_id == naive_name]
      }else{
        tmp <- filter(naive_data, sample_time == time & clone_id == clone)
        if(chain == "H" | chain == "HL" && i == "heavy"){
          og_germ <- tmp$germline_alignment[tmp$locus == "IGH"][1]
          junc_length <- tmp$junction_length[tmp$locus == "IGH"][1]
        } else if(chain == "L" | chain == "HL" && i == "light"){
          og_germ <- tmp$germline_alignment[tmp$locus != "IGH"][1]
          junc_length <- tmp$junction_length[tmp$locus != "IGH"][1]
        }
      }
      
      if(length(og_germ) == 0){
        return(NULL)
      }
      
      regions <- get_regions(og_germ, junc_length)
      og_germ <- pad_germ(og_germ)
      uca <- extra_codon(og_germ, uca)
      cuts <- find_cuts(regions)
      
      v_stop <- cuts[1]
      junc_stop <- cuts[2]
      
      og_junc <- get_junction(og_germ, v_stop, junc_stop)
      uca_junc <- get_junction(uca, v_stop, junc_stop)
      
      og_germ_aa <- alakazam::translateDNA(og_germ)
      og_junc_aa <- alakazam::translateDNA(og_junc)
      
      uca_full_ham <- get_ham(og_germ, uca)
      uca_junction_ham <- get_ham(og_junc, uca_junc)
      
      uca_aa <- alakazam::translateDNA(uca)
      uca_junc_aa <- alakazam::translateDNA(uca_junc)
      
      uca_ham_aa <- get_ham(og_germ_aa, uca_aa, aa = TRUE)
      uca_junc_ham_aa <- get_ham(og_junc_aa, uca_junc_aa, aa = TRUE)
      
      if(chain %in% c("H", "L")){
        method_tail <- ""
      } else{
        method_tail <- paste0("_", i)
      }
      
      # put it all together 
      temp <- data.frame(clone_id = x, og_germline = og_germ, uca = uca, 
                         og_junction = og_junc, uca_junction = uca_junc, 
                         uca_full_ham = uca_full_ham, uca_junction_ham = uca_junction_ham, 
                         og_germ_aa = og_germ_aa, uca_aa = uca_aa, 
                         og_junc_aa = og_junc_aa, uca_junc_aa = uca_junc_aa, 
                         uca_ham_aa = uca_ham_aa, uca_junc_ham_aa = uca_junc_ham_aa,
                         time = time, method = paste0("dowser_", chain, method_tail), 
                         iterations = NA)
      loci_res <- rbind(loci_res, temp)
    }
    
    return(loci_res)
    
  }, mc.cores = nproc))
  
  return(junc_results)
}

treeResults <- function(dataset, sim_type, chain = "H", resolved = FALSE, 
                        check_genes = TRUE, naive_data = NULL, nproc = 1){
  
  run_type <- if(resolved) "resolved" else "standard"
  constrained <- if(check_genes) "constrained" else "unconstrained"
  folder_tail <- if(chain == "H") "_heavy" else if(chain == "HL") "_paired" else "_light"
  
  UCA_clones <- readRDS(file.path(".../.../final_uca_sims", 
                                  dataset, sim_type, "uca_outputs",
                                  paste0(dataset, "_", run_type, "_", constrained, 
                                         "_uca_", tolower(chain), "clones.rds")))
  
  results <- do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x){
    
    tmp <- strsplit(x, "_")[[1]]
    
    if(dataset == "simble"){
      time <- as.numeric(tmp[1])
      clone <- as.numeric(tmp[2])
    } else{
      time <- as.numeric(tmp[2])
      clone <- as.numeric(tmp[1])
    }
   
    tree_table <- read.table(file.path(".../.../final_uca_sims",
                                       dataset, sim_type, "uca_outputs", 
                                       paste0("all_", dataset, "_", run_type, "_",
                                              constrained, folder_tail),
                                       paste0(dataset, "_", run_type, "_", 
                                              constrained, folder_tail, "_", x), 
                                       "sample", "sample_recon_sample", 
                                       paste0(x, ".fasta_igphyml_rootprobs_hlp.txt")))
    colnames(tree_table) = c("site", "codon", "partial_likelihood", "log_likelihood_site",
                             "upper_partial_log_likelihood", "upper_partial_likelihood",
                             "equilibrium")
    tree_table$value <- tree_table$partial_likelihood + log(tree_table$equilibrium)
    
    if(UCA_clones$data[[which(UCA_clones$clone_id == x)]]@phylo_seq == "hlsequence"){
      loci <- c("heavy", "light")
    } else{
      loci <- "heavy"
    } 
    
    loci_res <- c()
    
    for(i in loci){
      numbers <- UCA_clones$data[[which(UCA_clones$clone_id ==x)]]@numbers
      
      if(chain == "HL" && i == "heavy"){
        nsite_heavy <- nchar(UCA_clones$data[[which(UCA_clones$clone_id == x)]]@germline)/3
        tree_table_loci <- tree_table[tree_table$site < nsite_heavy,]
        numbers <- numbers[1:(nsite_heavy*3)]
      } else if(chain == "HL" && i == "light"){
        nsite_heavy <- nchar(UCA_clones$data[[which(UCA_clones$clone_id == x)]]@germline)/3
        tree_table_loci <- tree_table[tree_table$site >= nsite_heavy,]
        tree_table_loci$site <- tree_table_loci$site - nsite_heavy
        numbers <- numbers[((nsite_heavy*3) + 1): length(numbers)]
      } else{
        tree_table_loci <- tree_table
      }
      
      tree_seq <- strsplit(paste0(unlist(lapply(unique(tree_table_loci$site), function(x){
        sub <- tree_table_loci[tree_table_loci$site == x,]
        sub_indx <- which(sub$value == max(sub$value))[1]
        sub$codon[sub_indx]
      })), collapse = ""), "")[[1]]
      
      uca <- rep(".", max(numbers))
      uca[numbers] <- tree_seq
      uca <- paste0(uca, collapse = "")
      
      if(dataset != "simble"){
        naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
        naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
        naive_name <- sub("_leaf.*$", "", naive_name)
        og_germ <- naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
        junc_length <- naive_data$junction_length[naive_data$sequence_id == naive_name]
      }else{
        tmp <- filter(naive_data, sample_time == time & clone_id == clone)
        if(chain == "H" | chain == "HL" && i == "heavy"){
          og_germ <- tmp$germline_alignment[tmp$locus == "IGH"][1]
          junc_length <- tmp$junction_length[tmp$locus == "IGH"][1]
        } else if(chain == "L" | chain == "HL" && i == "light"){
          og_germ <- tmp$germline_alignment[tmp$locus != "IGH"][1]
          junc_length <- tmp$junction_length[tmp$locus != "IGH"][1]
        }
      }
      
      regions <- get_regions(og_germ, junc_length)
      og_germ <- pad_germ(og_germ)
      uca <- extra_codon(og_germ, uca)
      
      cuts <- find_cuts(regions)
      v_stop <- cuts[1]
      junc_stop <- cuts[2]
      
      og_junc <- get_junction(og_germ, v_stop, junc_stop)
      uca_junc <- get_junction(uca, v_stop, junc_stop)
      
      og_germ_aa <- alakazam::translateDNA(og_germ)
      og_junc_aa <- alakazam::translateDNA(og_junc)
      
      uca_full_ham <- get_ham(og_germ, uca)
      uca_junction_ham <- get_ham(og_junc, uca_junc)
      
      uca_aa <- alakazam::translateDNA(uca)
      uca_junc_aa <- alakazam::translateDNA(uca_junc)
      
      uca_ham_aa <- get_ham(og_germ_aa, uca_aa, aa = TRUE)
      uca_junc_ham_aa <- get_ham(og_junc_aa, uca_junc_aa, aa = TRUE)
      
      if(chain %in% c("H", "L")){
        method_tail <- ""
      } else{
        method_tail <- paste0("_", i)
      }
      
      temp <- data.frame(clone_id = x, og_germline = og_germ, uca = uca, 
                         og_junction = og_junc, uca_junction = uca_junc, 
                         uca_full_ham = uca_full_ham, uca_junction_ham = uca_junction_ham, 
                         og_germ_aa = og_germ_aa, uca_aa = uca_aa, 
                         og_junc_aa = og_junc_aa, uca_junc_aa = uca_junc_aa, 
                         uca_ham_aa = uca_ham_aa, uca_junc_ham_aa = uca_junc_ham_aa,
                         time = time, method = paste0("tree_", chain, method_tail),
                         iterations = NA)
      loci_res <- rbind(loci_res, temp)
    }
    
    return(loci_res)
  }, mc.cores = nproc))
  return(results)
}

partisResults <- function(dataset, sim_type, chain = "H", naive_data = NULL, nproc = 1){
  
  UCA_clones <- readRDS(file.path(".../.../final_uca_sims", 
                                  dataset, sim_type, "uca_outputs",
                                  paste0(dataset, "_standard_constrained_uca_", 
                                         tolower(chain), "clones.rds")))
  
  base_path <- ".../.../final_uca_sims/linearham"
  
  results <- do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x){

    tmp <- strsplit(x, "_")[[1]]
    
    if(dataset == "simble"){
      time <- as.numeric(tmp[1])
      clone <- as.numeric(tmp[2]) - 1
      clone_value <- tmp[2]
    } else{
      time <- as.numeric(tmp[2])
      clone <- as.numeric(tmp[1])
    }
    
    loci <- if(chain == "H") "heavy" else "light"
    
    if(dataset == "simble"){
      file_path <- file.path(base_path, dataset,  sim_type, time, clone, loci, 
                             10000, "cluster-0", "cluster_seqs.fasta")
    } else{
      file_path <- file.path(base_path, dataset,  sim_type, time, clone, 
                             10000, "cluster-0", "cluster_seqs.fasta")
    }

    
    if(file.exists(file_path)){
      partis <- readFasta(file_path)
    } else{
      return(NULL)
    }
    
    partis <- sub("^N+", "", partis[[1]])
    partis <- strsplit(partis, "")[[1]]
    
    if(dataset != "simble"){
      naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
      naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
      naive_name <- sub("_leaf.*$", "", naive_name)
      og_germ <- naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
      junc_length <- naive_data$junction_length[naive_data$sequence_id == naive_name]
    }else{
      tmp <- filter(naive_data, sample_time == time & clone_id == clone_value)
      if(chain == "H" | chain == "HL" && i == "heavy"){
        og_germ <- tmp$germline_alignment[tmp$locus == "IGH"][1]
        junc_length <- tmp$junction_length[tmp$locus == "IGH"][1]
      } else if(chain == "L" | chain == "HL" && i == "light"){
        og_germ <- tmp$germline_alignment[tmp$locus != "IGH"][1]
        junc_length <- tmp$junction_length[tmp$locus != "IGH"][1]
      }
    }
    
    uca <- rep(".", nchar(og_germ))
    p_indx <- which(strsplit(og_germ, "")[[1]] != ".")
    
    if(length(partis) > length(p_indx)) {
      extra <- length(partis) - length(p_indx)
      uca <- c(uca, rep(".", extra))
      p_indx <- c(p_indx, (length(uca) - extra + 1):length(uca))
    }
    
    uca[p_indx] <- partis
    uca <- paste0(uca, collapse = "")
    
    regions <- get_regions(og_germ, junc_length)
    og_germ <- pad_germ(og_germ)
    
    if(nchar(uca) > nchar(og_germ)){
      og_germ <- extra_codon(uca, og_germ)
    }
    
    uca <- extra_codon(og_germ, uca)
    
    cuts <- find_cuts(regions)
    v_stop <- cuts[1]
    junc_stop <- cuts[2]
    
    og_junc <- get_junction(og_germ, v_stop, junc_stop)
    uca_junc <- get_junction(uca, v_stop, junc_stop)
    
    og_germ_aa <- alakazam::translateDNA(og_germ)
    og_junc_aa <- alakazam::translateDNA(og_junc)
    
    uca_full_ham <- get_ham(og_germ, uca)
    uca_junction_ham <- get_ham(og_junc, uca_junc)
    
    uca_aa <- alakazam::translateDNA(uca)
    uca_junc_aa <- alakazam::translateDNA(uca_junc)
    
    uca_ham_aa <- get_ham(og_germ_aa, uca_aa, aa = TRUE)
    uca_junc_ham_aa <- get_ham(og_junc_aa, uca_junc_aa, aa = TRUE)

    temp <- data.frame(clone_id = x, og_germline = og_germ, uca = uca, 
                       og_junction = og_junc, uca_junction = uca_junc, 
                       uca_full_ham = uca_full_ham, uca_junction_ham = uca_junction_ham, 
                       og_germ_aa = og_germ_aa, uca_aa = uca_aa, 
                       og_junc_aa = og_junc_aa, uca_junc_aa = uca_junc_aa, 
                       uca_ham_aa = uca_ham_aa, uca_junc_ham_aa = uca_junc_ham_aa,
                       time = time, method = paste0("partis_", loci), iterations = NA)
    return(temp)
  }, mc.cores = nproc))
  
  return(results)
}

linearhamResults <- function(dataset, sim_type, chain = "H", naive_data = NULL, nproc = 1){
  
  UCA_clones <- readRDS(file.path(".../.../final_uca_sims", 
                                  dataset, sim_type, "uca_outputs",
                                  paste0(dataset, "_standard_constrained_uca_", 
                                         tolower(chain), "clones.rds")))
  
  base_path <- ".../.../final_uca_sims/linearham"
  
  loci <- if(chain == "H") "heavy" else "light"
  
  results <- do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x){
    print(x)

    tmp <- strsplit(x, "_")[[1]]
    
    if(dataset == "simble"){
      time <- as.numeric(tmp[1])
      clone <- as.numeric(tmp[2]) - 1
      clone_value <- tmp[2]
    } else{
      time <- as.numeric(tmp[2])
      clone <- as.numeric(tmp[1])
    }
    
    if(dataset != "simble"){
      naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
      naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
      naive_name <- sub("_leaf.*$", "", naive_name)
      og_germ <- naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
      junc_length <- naive_data$junction_length[naive_data$sequence_id == naive_name]
    }else{
      tmp <- filter(naive_data, sample_time == time & clone_id == clone_value)
      if(chain == "H" | chain == "HL" && i == "heavy"){
        og_germ <- tmp$germline_alignment[tmp$locus == "IGH"][1]
        junc_length <- tmp$junction_length[tmp$locus == "IGH"][1]
      } else if(chain == "L" | chain == "HL" && i == "light"){
        og_germ <- tmp$germline_alignment[tmp$locus != "IGH"][1]
        junc_length <- tmp$junction_length[tmp$locus != "IGH"][1]
      }
    }
    
    regions <- get_regions(og_germ, junc_length)
    og_germ <- pad_germ(og_germ)
    
    sub_list <- lapply(c(10000, 50000), function(z){
      og_germ_temp <- og_germ
      
      if(dataset == "simble"){
        file_path <- file.path(base_path, dataset, sim_type, time, clone, loci, z,
                               "cluster-0", paste0("mcmciter", z, 
                                                   "_mcmcthin10_tuneiter5000_tunethin100_numrates4_rngseed0"),
                               "burninfrac0.1_subsampfrac0.05", "aa_naive_seqs.dnamap")
      } else{
        file_path <- file.path(base_path, dataset, sim_type, time, clone, z,
                               "cluster-0", paste0("mcmciter", z, 
                                                   "_mcmcthin10_tuneiter5000_tunethin100_numrates4_rngseed0"),
                               "burninfrac0.1_subsampfrac0.05", "aa_naive_seqs.dnamap")
      }

      
      if(file.exists(file_path)){
        linearham <- readLines(file_path)
      } else{
        return(NULL)
      }
      
      linearham <- strsplit(linearham[2], ",")[[1]][2]
      linearham <- sub("^N+", "", linearham)
      
      dot_pos <- gregexpr("\\.", og_germ_temp)[[1]]
      dot_pos <- as.integer(dot_pos)
      uca <- insert_dots(linearham, dot_pos)
      
      if(nchar(uca) > nchar(og_germ_temp)){
        og_germ_temp <- extra_codon(uca, og_germ_temp)
      }
      
      uca <- extra_codon(og_germ_temp, uca)
      
      cuts <- find_cuts(regions)
      v_stop <- cuts[1]
      junc_stop <- cuts[2]
      
      og_junc <- get_junction(og_germ_temp, v_stop, junc_stop)
      uca_junc <- get_junction(uca, v_stop, junc_stop)
      
      og_germ_aa <- alakazam::translateDNA(og_germ_temp)
      og_junc_aa <- alakazam::translateDNA(og_junc)
      
      uca_full_ham <- get_ham(og_germ_temp, uca)
      uca_junction_ham <- get_ham(og_junc, uca_junc)
      
      uca_aa <- alakazam::translateDNA(uca)
      uca_junc_aa <- alakazam::translateDNA(uca_junc)
      
      uca_ham_aa <- get_ham(og_germ_aa, uca_aa, aa = TRUE)
      uca_junc_ham_aa <- get_ham(og_junc_aa, uca_junc_aa, aa = TRUE)
      
      temp <- data.frame(clone_id = x, og_germline = og_germ_temp, uca = uca, 
                         og_junction = og_junc, uca_junction = uca_junc, 
                         uca_full_ham = uca_full_ham, uca_junction_ham = uca_junction_ham, 
                         og_germ_aa = og_germ_aa, uca_aa = uca_aa, 
                         og_junc_aa = og_junc_aa, uca_junc_aa = uca_junc_aa, 
                         uca_ham_aa = uca_ham_aa, uca_junc_ham_aa = uca_junc_ham_aa,
                         time = time, method = paste0("linearham_", loci), iterations = z)
      return(temp)
    })
    
    sub <- do.call(rbind, Filter(Negate(is.null), sub_list))
    
    if(!is.null(sub) && nrow(sub) > 0){
      return(sub)
    }
    
  }, mc.cores = nproc))
  return(results)
}

getSubsampleResult <- function(subsample_size, dataset, search = 'codon', resolved = FALSE, 
                               ss_method = 'random', naive_data = NULL, chain = "H", nproc = 1,
                               by_method = FALSE){
  if(is.null(naive_data)){
    if(dataset == "bcr_phylo"){
      naive_data <- suppressWarnings(
        airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
    } else{
      naive_data <- suppressWarnings(
        airr::read_rearrangement(file.path(".../.../final_uca_sims", 
                                           dataset, "normal", "all_samples_airr.tsv")))
    }
  }
  
  run_type <- if(resolved) "resolved_" else "standard_"
  # bcr_phylo has a legacy layout (bcr_phylo/<search>/<size>) used by the codon vs nt
  # comparison; per-method runs live at bcr_phylo/<ss_method>/<size>/<search> like simble
  if(dataset == "bcr_phylo" && !by_method){
    UCA_clones <- readRDS(file.path(".../.../final_uca_sims/subsampling", 
                                    dataset, search, subsample_size,
                                    paste0(run_type, chain, "_uca_clones.rds")))
  } else{
    UCA_clones <- readRDS(file.path(".../.../final_uca_sims/subsampling", 
                                    dataset, ss_method, subsample_size, search,
                                    paste0(run_type, chain, "_uca_clones.rds")))
  }
  
  
  process_one <- function(x, locus_filter = NA) {
    tmp <- strsplit(x, "_")[[1]]
    
    if (dataset == "simble") {
      time  <- as.numeric(tmp[1])
      clone <- as.numeric(tmp[2])
    } else {
      time  <- as.numeric(tmp[2])
      clone <- as.numeric(tmp[1])
    }
    
    if(locus_filter == "heavy"){
      uca <- get_UCAs(x, UCA_clones)[[1]]
    } else{
      if(length(strsplit(UCA_clones$locus[UCA_clones$clone_id == x], ",")[[1]]) > 1){
        uca <- get_UCAs(x, UCA_clones)[[2]]
      } else{
        if(UCA_clones$locus[UCA_clones$clone_id == x] != "IGH"){
          uca <- get_UCAs(x, UCA_clones)[[1]]
        } else{
          return(NULL)
        }
      }
    }
    
    if (dataset != "simble") {
      naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
      naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
      naive_name <- sub("_leaf.*$",       "", naive_name)
      og_germ <- naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
      junc_length <- naive_data$junction_length[naive_data$sequence_id == naive_name]
      locus_out <- "heavy"  
    } else {
      tmp_naive <- filter(naive_data, sample_time == time & clone_id == clone)
      # For HL, locus_filter tells us which arm to extract; for H/L it is NA and we use chain
      use_heavy <- if (!is.na(locus_filter)) locus_filter == "heavy" else chain != "L"
      if (use_heavy) {
        og_germ <- tmp_naive$germline_alignment[tmp_naive$locus == "IGH"][1]
        junc_length <- tmp_naive$junction_length[tmp_naive$locus == "IGH"][1]
        locus_out <- "heavy"
      } else {
        og_germ <- tmp_naive$germline_alignment[tmp_naive$locus != "IGH"][1]
        junc_length <- tmp_naive$junction_length[tmp_naive$locus != "IGH"][1]
        locus_out <- "light"
      }
    }
    
    regions <- get_regions(og_germ, junc_length)
    og_germ <- pad_germ(og_germ)
    uca <- extra_codon(og_germ, uca)
    cuts <- find_cuts(regions)
    
    v_stop <- cuts[1]
    junc_stop <- cuts[2]
    
    og_junc <- get_junction(og_germ, v_stop, junc_stop)
    uca_junc <- get_junction(uca,     v_stop, junc_stop)
    
    og_germ_aa <- alakazam::translateDNA(og_germ)
    og_junc_aa <- alakazam::translateDNA(og_junc)
    uca_aa <- alakazam::translateDNA(uca)
    uca_junc_aa <- alakazam::translateDNA(uca_junc)
    
    uca_full_ham <- get_ham(og_germ,   uca)
    uca_junction_ham <- get_ham(og_junc, uca_junc)
    uca_ham_aa <- get_ham(og_germ_aa, uca_aa, aa = TRUE)
    uca_junc_ham_aa <- get_ham(og_junc_aa, uca_junc_aa, aa = TRUE)
    
    data.frame(clone_id = x,
                og_germline = og_germ,
                uca = uca,
                og_junction = og_junc,
                uca_junction = uca_junc,
                uca_full_ham = uca_full_ham,
                uca_junction_ham = uca_junction_ham,
                og_germ_aa = og_germ_aa,
                uca_aa = uca_aa,
                og_junc_aa = og_junc_aa,
                uca_junc_aa = uca_junc_aa,
                uca_ham_aa = uca_ham_aa,
                uca_junc_ham_aa  = uca_junc_ham_aa,
                time = time,
                method = subsample_size,
                iterations = NA,
                locus = locus_out)
  }
  
  junc_results <- if(chain == "HL" && dataset == "simble"){
    do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x) {
      rbind(process_one(x, "heavy"), process_one(x, "light"))
    }, mc.cores = nproc))
  } else{
    loc_val <- if(chain == "H") "heavy" else "light"
    do.call(rbind, parallel::mclapply(UCA_clones$clone_id, function(x){
      process_one(x, loc_val)
    }, mc.cores = nproc))
  }
  
  return(junc_results)
}

allSubsampleResults <- function(dataset, search, resolved = FALSE, chain = "H", 
                                ss_method = 'random', nproc = 1){
  
  if(dataset == "bcr_phylo"){
    naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
  } else{
    naive_data <- suppressWarnings(
      airr::read_rearrangement(file.path(".../.../final_uca_sims", 
                                         dataset, "normal", "all_samples_airr.tsv")))
  }
  
  res <- do.call(rbind, lapply(c(1, 2, 5, seq(10,50,10)), function(x){
    getSubsampleResult(x, dataset, search, resolved, ss_method, naive_data, chain, nproc,
                       by_method = TRUE)
  }))
  
  return(res)
}

make_time_plot <- function(data, y_var, y_lab, title = NULL, show_x = TRUE) {
  p <- ggplot(data, aes(x = time, y = .data[[y_var]], color = method)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    facet_wrap(~ dataset_label, nrow = 1,
               labeller = labeller(dataset_label = dataset_labeller))+
    scale_color_manual(values = ss_palette, drop = FALSE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = if (show_x) x_label else NULL, y = y_lab, color = "Subsample size") +
    guides(color = guide_legend(ncol = 1)) + 
    base_theme
  if (!show_x)
    p <- p + theme(axis.text.x  = element_blank(),
                   axis.ticks.x = element_blank())
  if (!is.null(title))
    p <- p + ggtitle(title) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  p
}

compareSubsampleMethods <- function(datasets = c("bcr_phylo", "simble"), resolved = FALSE,
                                    search = "codon", nproc = 1){

  ss_methods <- c("random", "lm", "ratio")
  method_labeller <- c("lm" = "Least Mutated", "ratio" = "Weighted", "random" = "Random")
  dataset_labels <- c("bcr_phylo" = "*bcr-phylo*", "simble" = "SimBLE Heavy")

  all_res <- do.call(rbind, lapply(datasets, function(ds){
    do.call(rbind, lapply(ss_methods, function(m){
      res <- allSubsampleResults(dataset = ds,
                                 search = search,
                                 resolved = resolved,
                                 chain = "H",
                                 ss_method = m,
                                 nproc = nproc)
      res$ss_method <- m
      res$dataset_label <- dataset_labels[[ds]]
      res
    }))
  }))

  all_res$time <- as.numeric(all_res$time)
  all_res <- filter(all_res, time > 50)
  all_res$sample_size <- as.numeric(all_res$method)
  all_res$ss_method <- factor(all_res$ss_method, levels = ss_methods)

  results_by_time <- all_res %>%
    group_by(dataset_label, time, sample_size, ss_method) %>%
    summarise(mean_uca_junction_ham = mean(uca_junction_ham, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(dataset_label = factor(dataset_label, levels = unname(dataset_labels[datasets]))) %>%
    splitDatasetLabel()

  # x ticks show mean SHM frequency at times 100, 200, 300, 400
  p <- ggplot(results_by_time, aes(x = time, y = mean_uca_junction_ham,
                                   color = sample_size, group = sample_size)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_grid(sim_dataset + sim_chain ~ ss_method, scales = "free_y",
               labeller = labeller(ss_method = method_labeller)) +
    scale_color_viridis_c(name = "Down-sampled\nclone size", limits = c(1, 50)) +
    scale_x_continuous(breaks = c(100, 200, 300, 400),
                       labels = c("0.045", "0.070", "0.088", "0.101")) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Mean SHM frequency", y = "NT reconstruction error") +
    theme_bw() +
    theme(aspect.ratio = 1,
          strip.background = element_rect(fill = "grey92"),
          strip.text.y = element_markdown(margin = margin(2, 2, 2, 2)),
          legend.position = "right",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 9))

  pdf(file.path(".../.../figures/subsampling",
                paste0("ss_method_comparison_", search, "_", resolved, ".pdf")),
      width = 7.5, height = 5)
  print(p)
  dev.off()

  invisible(all_res)
}

compareSearchSpace <- function(resolved = FALSE, nproc = 1){
  datasets <- c("bcr_phylo", "simble")
  dataset_labeller <- c("bcr_phylo" = "BCR Phylo", "simble" = "SimBLE")
  
  # bcr_phylo only has H chain data; simble has both H and L
  row_specs <- list(
    list(dataset = "bcr_phylo", chain = "H"),
    list(dataset = "simble", chain = "H")
  )
  
  all_res <- lapply(row_specs, function(spec){
    print(spec)
    dataset <- spec$dataset
    chain <- spec$chain
    
    if (dataset == "bcr_phylo") {
      naive_data <- suppressWarnings(airr::read_rearrangement(
        ".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
    } else {
      naive_data <- suppressWarnings(airr::read_rearrangement(
        file.path(".../.../final_uca_sims", dataset, "normal", "all_samples_airr.tsv")))
    }
    
    codon_res <- getSubsampleResult(subsample_size = 50, dataset = dataset, 
                                    search = "codon", resolved = resolved, 
                                    naive_data = naive_data, chain = chain, nproc = nproc)
    codon_res$method <- "Codon"
    
    nt_res <- getSubsampleResult(subsample_size = 50, dataset = dataset, 
                                 search = "nt", resolved = resolved, 
                                 naive_data = naive_data, chain = chain, nproc = nproc)
    nt_res$method <- "NT"
    
    res <- rbind(codon_res, nt_res)
    
    res$dataset_label <- dataset
    res$chain_label <- chain
    res
  }) %>% bind_rows()
  
  results_summary <- all_res %>%
    group_by(time, method, dataset_label, chain_label) %>%
    summarise(mean_uca_full_ham = mean(uca_full_ham, na.rm = TRUE),
              mean_uca_junction_ham = mean(uca_junction_ham, na.rm = TRUE),
              .groups = "drop")
  
  base_theme <- theme_bw() +
    theme(strip.text = element_text(face = "bold"),
          strip.background = element_rect(fill = "grey92"),
          legend.position  = "bottom",
          legend.direction = "horizontal",
          legend.title = element_text(vjust = 1),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(size = 8),
          axis.text.y = element_text(size = 8),
          axis.title = element_text(size = 10))
  
  row_title_labeller <- c("bcr_phylo_H" = "BCR Phylo (Heavy)",
                          "simble_H" = "SimBLE (Heavy)",
                          "simble_L" = "SimBLE (Light)")
  
  make_row_plot <- function(data, show_titles = FALSE) {
    p1 <- ggplot(data, aes(x = time, y = mean_uca_full_ham, color = method)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      scale_color_brewer(palette = "Dark2") +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      labs(x = "Time", y = "NT reconstruction\nerror", color = "Method") +
      base_theme
    
    p2 <- ggplot(data, aes(x = time, y = mean_uca_junction_ham, color = method)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      scale_color_brewer(palette = "Dark2") +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      labs(x = "Time", y = "", color = "Method") +
      base_theme
    
    if (show_titles) {
      p1 <- p1 + ggtitle("Full Sequence")
      p2 <- p2 + ggtitle("Junction Sequence")
    }
    
    p1 | p2
  }
  
  row_keys <- c("bcr_phylo_H", "simble_H", "simble_L")
  
  plot_rows <- lapply(seq_along(row_specs), function(i){
    spec <- row_specs[[i]]
    row_data <- results_summary %>%
      filter(dataset_label == spec$dataset, chain_label == spec$chain)
    
    row_plot <- make_row_plot(row_data, show_titles = (i == 1))
    
    row_plot <- row_plot + plot_annotation(
      title = row_title_labeller[[paste0(spec$dataset, "_", spec$chain)]],
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11))
    )
    
    wrap_elements(row_plot)
  })
  
  final_plot <- wrap_plots(plot_rows, ncol = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  
  pdf(file.path(".../.../figures/supplemental",
                paste0("search_accuracy_", resolved, ".pdf")),
      width = 7.5, height = 8.75)
  print(final_plot)
  dev.off()
}

make_dot_plot <- function(data, y_var, y_label, title = NULL) {
  my_palette <- c(
    "UCAMP" = "#CC6677",
    "UCAMP HL" = "#B2182B",
    "Linearham 10,000" = "#332288",
    "Linearham 50,000" = "#88CCEE",
    "Partis" = "#AA4499",
    "UCAML" = "#DDCC77",
    "UCAML HL" = "#AA8844"
  )
  
  se_var <- sub("^mean_", "se_", y_var)
  
  p <- ggplot(data, aes(x = method_name, y = .data[[y_var]], color = method_name)) +
    geom_point(size = 4) +
    geom_errorbar(aes(ymin = .data[[y_var]] - .data[[se_var]],
                      ymax = .data[[y_var]] + .data[[se_var]]),
                  width = 0.25, linewidth = 0.8) +
    scale_color_manual(values = my_palette) +
    labs(x = "Method", y = y_label, color = "Method") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (!is.null(title)) {
    p <- p + ggtitle(title) +
      theme(plot.title = element_text(hjust = 0.5))
  }
  p
}

make_junction_plot <- function(s1, s2 = NULL, s3 = NULL, s4 = NULL, positions,
                               labels = c("UCAMP", "Linearham", "ARPP"),
                               title = NULL) {

  v1 <- strsplit(s1, "")[[1]]
  has_s2 <- !is.null(s2)
  has_s3 <- !is.null(s3)
  has_s4 <- !is.null(s4)
  if (has_s2) v2 <- strsplit(s2, "")[[1]]
  if (has_s3) v3 <- strsplit(s3, "")[[1]]
  if (has_s4) v4 <- strsplit(s4, "")[[1]]

  df <- data.frame(position = positions, s1 = v1)
  if (has_s2) df$s2 <- v2
  if (has_s3) df$s3 <- v3
  if (has_s4) df$s4 <- v4

  n <- nrow(df)
  col_s1 <- rep("black", n)
  col_s2 <- rep("black", n)
  col_s3 <- rep("black", n)
  col_s4 <- rep("black", n)

  if (has_s2 && has_s3 && has_s4) {
    matches_s2 <- df$s1 == df$s2
    matches_s3 <- df$s1 == df$s3
    matches_s4 <- df$s1 == df$s4
    n_matches  <- matches_s2 + matches_s3 + matches_s4

    # 3/3 match UCAMP → grey
    all_agree <- n_matches == 3
    col_s1[all_agree] <- "grey60"
    col_s2[all_agree] <- "grey60"
    col_s3[all_agree] <- "grey60"
    col_s4[all_agree] <- "grey60"

    # 2/3 match UCAMP → blue for UCAMP + matching, black for non-matching
    two_match <- n_matches == 2
    col_s1[two_match] <- "#0072B2"
    col_s2[two_match & matches_s2] <- "#0072B2"
    col_s3[two_match & matches_s3] <- "#0072B2"
    col_s4[two_match & matches_s4] <- "#0072B2"

    # 1/3 match UCAMP → amber for UCAMP + matching, black for non-matching
    one_match <- n_matches == 1
    col_s1[one_match] <- "#E69F00"
    col_s2[one_match & matches_s2] <- "#E69F00"
    col_s3[one_match & matches_s3] <- "#E69F00"
    col_s4[one_match & matches_s4] <- "#E69F00"

    # 0/3 match UCAMP → vermillion for UCAMP only, others black
    none_match <- n_matches == 0
    col_s1[none_match] <- "#D55E00"

  } else if (has_s2 && has_s3) {
    all_agree     <- df$s1 == df$s2 & df$s1 == df$s3
    dowser_unique <- df$s1 != df$s2 & df$s1 != df$s3
    partial_agree <- !all_agree & !dowser_unique

    col_s1[all_agree] <- "grey60"
    col_s2[all_agree] <- "grey60"
    col_s3[all_agree] <- "grey60"

    col_s1[partial_agree] <- "#0072B2"
    col_s2[partial_agree & df$s2 == df$s1] <- "#0072B2"
    col_s3[partial_agree & df$s3 == df$s1] <- "#0072B2"

    col_s1[dowser_unique] <- "#D55E00"

  } else if (has_s2) {
    agree <- df$s1 == df$s2
    col_s1[agree]  <- "grey60"
    col_s2[agree]  <- "grey60"
    col_s1[!agree] <- "#0072B2"

  } else if (has_s3) {
    agree <- df$s1 == df$s3
    col_s1[agree]  <- "grey60"
    col_s3[agree]  <- "grey60"
    col_s1[!agree] <- "#0072B2"
  }

  df_list <- list(data.frame(position = df$position, char = df$s1,
                             string = labels[1], color_cat = col_s1))
  if (has_s2) df_list[[2]] <- data.frame(position = df$position, char = df$s2,
                                         string = labels[2], color_cat = col_s2)
  if (has_s3) df_list[[3]] <- data.frame(position = df$position, char = df$s3,
                                         string = labels[3], color_cat = col_s3)
  if (has_s4) df_list[[4]] <- data.frame(position = df$position, char = df$s4,
                                         string = labels[4], color_cat = col_s4)

  df_long <- do.call(rbind, df_list)
  used_labels <- labels[c(TRUE, has_s2, has_s3, has_s4)]

  p <- ggplot(df_long, aes(x = position, y = string, label = char, color = color_cat)) +
    geom_text(size = 5, fontface = "bold") +
    scale_color_identity() +
    scale_y_discrete(limits = rev(used_labels)) +
    labs(x = "AA position", y = NULL, title = title) +
    theme_minimal() +
    theme(panel.grid = element_blank(), legend.position = "none",
          axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
          plot.title  = element_text(face = "bold", hjust = 0.5, margin = margin(b = 0)))
  return(p)
}


make_region <- function(current_pos, width) {
  if (is.na(width) || length(width) == 0) {
    list(
      start = NA_integer_,
      end = NA_integer_,
      next_pos = current_pos
    )
  } else {
    start <- current_pos
    end <- current_pos + width - 1
    
    list(
      start = start,
      end = end,
      next_pos = end + 1
    )
  }
}

cut_uca <- function(df, col_name, start, stop){
  substring(df[[col_name]], start, stop)
}

safe_translate <- function(x) {
  x_safe <- ifelse(is.na(x) | x == "", NA_character_, x)
  alakazam::translateDNA(x_safe)
}

safe_ham <- function(a, b, aa = FALSE) {
  if (is.na(a) || is.na(b)) return(NA_real_)
  get_ham(a, b, aa = aa)
}

find_gene_ham <- function(df, chain){
  v_name <- "v_ham" 
  np1_name <- "np1_ham" 
  d_name <- "d_ham"
  np2_name <- "np2_ham"
  j_name <- "j_ham"
  
  get_row <- function(i, field) df[[field]][i]
  
  if(chain == "heavy"){
    df$uca_v_aa <- safe_translate(df$uca_v)
    df$uca_np1_aa <- safe_translate(df$uca_np1)
    df$uca_d_aa <- safe_translate(df$uca_d)
    df$uca_np2_aa <- safe_translate(df$uca_np2)
    df$uca_j_aa <- safe_translate(df$uca_j)
    
    df$true_v_aa   <- safe_translate(df$true_v)
    df$true_np1_aa <- safe_translate(df$true_np1)
    df$true_d_aa   <- safe_translate(df$true_d)
    df$true_np2_aa <- safe_translate(df$true_np2)
    df$true_j_aa   <- safe_translate(df$true_j)
    
    df[[v_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_v"), get_row(i,"uca_v")),
      numeric(1))
    
    df[[paste0(v_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_v_aa"), get_row(i,"uca_v_aa"), aa=TRUE),
      numeric(1))
    
    df[[np1_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np1"), get_row(i,"uca_np1")),
      numeric(1))
    
    df[[paste0(np1_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np1_aa"), get_row(i,"uca_np1_aa"), aa=TRUE),
      numeric(1))
    
    df[[d_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_d"), get_row(i,"uca_d")),
      numeric(1))
    
    df[[paste0(d_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_d_aa"), get_row(i,"uca_d_aa"), aa=TRUE),
      numeric(1))
    
    df[[np2_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np2"), get_row(i,"uca_np2")),
      numeric(1))
    
    df[[paste0(np2_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np2_aa"), get_row(i,"uca_np2_aa"), aa=TRUE),
      numeric(1))
    
    df[[j_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_j"), get_row(i,"uca_j")),
      numeric(1))
    
    df[[paste0(j_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_j_aa"), get_row(i,"uca_j_aa"), aa=TRUE),
      numeric(1))
    
  } else{
    df$uca_v_aa <- safe_translate(df$uca_v)
    df$uca_np1_aa <- safe_translate(df$uca_np1)
    df$uca_j_aa <- safe_translate(df$uca_j)
    
    df$true_v_aa   <- safe_translate(df$true_v)
    df$true_np1_aa <- safe_translate(df$true_np1)
    df$true_j_aa   <- safe_translate(df$true_j)
    
    df[[v_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_v"), get_row(i,"uca_v")),
      numeric(1))
    
    df[[paste0(v_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_v_aa"), get_row(i,"uca_v_aa"), aa=TRUE),
      numeric(1))
    
    df[[np1_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np1"), get_row(i,"uca_np1")),
      numeric(1))
    
    df[[paste0(np1_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_np1_aa"), get_row(i,"uca_np1_aa"), aa=TRUE),
      numeric(1))
    
    df[[j_name]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_j"), get_row(i,"uca_j")),
      numeric(1))
    
    df[[paste0(j_name,"_aa")]] <- vapply(1:nrow(df), function(i)
      safe_ham(get_row(i,"true_j_aa"), get_row(i,"uca_j_aa"), aa=TRUE),
      numeric(1))
  }
  return(df)
}

locationError <- function(full_results, sim_type, resolved = TRUE, check_genes = TRUE,
                          nproc = 1){

  panels <- list(
    list(dataset = "bcr_phylo", chain = "H", label = "bcr-phylo"),
    list(dataset = "simble", chain = "H", label = "SimBLE Heavy"),
    list(dataset = "simble", chain = "L", label = "SimBLE Light")
  )

  all_bar_data <- list()
  all_raw_data <- list()

  for (panel in panels) {
    dataset <- panel$dataset
    chain <- panel$chain
    label <- panel$label
    message("Running locationError panel: ", label)

  if(dataset == "bcr_phylo"){
    naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
  } else{
    naive_data <- suppressWarnings(
      airr::read_rearrangement(file.path(".../.../final_uca_sims",
                                         dataset, sim_type, "all_samples_airr.tsv")))
    naive_data$v_germline_length <- as.numeric(naive_data$v_germline_length)
    naive_data$d_germline_length <- as.numeric(naive_data$d_germline_length)
    naive_data$j_germline_length <- as.numeric(naive_data$j_germline_length)

    naive_data$np1_length[is.na(naive_data$np1_length)] <- 0
    naive_data$d_germline_length[is.na(naive_data$d_germline_length)] <- 0
    known_sum <- rowSums(cbind(naive_data$v_germline_length, naive_data$d_germline_length,
                               naive_data$j_germline_length, naive_data$np1_length),
                         na.rm = TRUE)
    seq_len <- nchar(naive_data$sequence_alignment)
    naive_data$np2_length <- 0
    igh_fix <- naive_data$locus == "IGH" &
      known_sum != seq_len

    naive_data$np2_length[igh_fix] <-
      seq_len[igh_fix] - known_sum[igh_fix]
  }

  results <- filter(full_results, data_set == label)
  results$time <- as.numeric(results$time)
  
  # get the positions of the TRUE germline based on their annotations
  run_type <- if(resolved) "resolved" else "standard"
  constrained <- if(check_genes) "constrained" else "unconstrained"
  UCA_clones <- readRDS(file.path(".../.../final_uca_sims", 
                                  dataset, sim_type, "uca_outputs",
                                  paste0(dataset, "_", run_type, "_", constrained, 
                                         "_uca_", tolower(chain), "clones.rds")))
  UCA_clones <- filter(UCA_clones, clone_id %in% unique(results$clone_id))
  
  results <- do.call(rbind, parallel::mclapply(unique(results$clone_id), function(x){
    sub <- filter(results, clone_id == x)
    time <- unique(sub$time)
    uca_sub <- filter(UCA_clones, clone_id == x)
    
    if(uca_sub$data[[1]]@phylo_seq == "hlsequence"){
      loci <- c("heavy", "light")
    } else{
      loci <- "heavy"
    } 
    
    loci_res <- c()
    
    for(i in loci){
      if(dataset != "simble"){
        naive_name <- UCA_clones$data[[which(UCA_clones$clone_id == x)]]@data$sequence_id[1]
        naive_name <- sub("^[^_]*_[^_]*_", "", naive_name)
        naive_name <- sub("_leaf.*$", "", naive_name)
        tmp <-naive_data[naive_data$sequence_id == naive_name,]
      }else{
        clone_info <- strsplit(x, "_")[[1]]
        time <- as.numeric(clone_info[1])
        clone <- as.numeric(clone_info[2])
        tmp <- filter(naive_data, sample_time == time & clone_id == clone)
        if(chain == "H" | chain == "HL" && i == "heavy"){
          tmp <- tmp[tmp$locus == "IGH",]
          tmp <- tmp[1,]
        } else if(chain == "L" | chain == "HL" && i == "light"){
          tmp <- tmp[tmp$locus != "IGH",]
          tmp <- tmp[1,]
        }
      }
      
      if(tmp$locus == "IGH"){
        v_len <- tmp$v_germline_end - tmp$v_germline_start + 1
        np1_len <- tmp$np1_length 
        d_len <- tmp$d_germline_end - tmp$d_germline_start + 1
        np2_len <- tmp$np2_length
        j_len <- tmp$j_germline_end - tmp$j_germline_start + 1
        values <- c(v_len, np1_len, d_len, np2_len, j_len)
      } else{
        v_len <- tmp$v_germline_end - tmp$v_germline_start + 1
        np1_len <- tmp$np1_length 
        j_len <- tmp$j_germline_end - tmp$j_germline_start + 1
        values <- c(v_len, np1_len, j_len)
      }
      
      loci_res <- rbind(loci_res, data.frame(locus = tmp$locus, values = I(list(values))))
    }
    
    sub <- do.call(rbind, lapply(c("heavy", "light"), function(x){
      grep_val <- if(x == "heavy") "(_H|_heavy)$" else "(_L|_light)$"
      sub_loci <- subset(sub, grepl(grep_val, method))
      
      if(nrow(sub_loci) == 0){
        return(NULL)
      }
      
      if(x == "heavy"){
        values <- loci_res$values[loci_res$locus == "IGH"][[1]]
      } else{
        values <- loci_res$values[loci_res$locus != "IGH"][[1]]
      }
      
      if(length(values) == 5) {
        names(values) <- c("v", "np1", "d", "np2", "j")
      } else if (length(values) == 3) {
        names(values) <- c("v", "np1", "j")
        
        # add missing heavy-chain regions
        values <- c(
          v   = unname(values["v"]),
          np1 = unname(values["np1"]),
          d   = NA,
          np2 = NA,
          j   = unname(values["j"])
        )
      } else {
        stop("Unexpected values format")
      }
      
      pos <- 1
      
      v <- make_region(pos, values["v"])
      pos <- v$next_pos
      
      np1 <- make_region(pos, values["np1"])
      pos <- np1$next_pos
      
      d <- make_region(pos, values["d"])
      pos <- d$next_pos
      
      np2 <- make_region(pos, values["np2"])
      pos <- np2$next_pos
      
      j <- make_region(pos, values["j"])
      
      # final coordinates
      v_start <- v$start
      v_end   <- v$end
      
      np1_start <- np1$start
      np1_end   <- np1$end
      
      d_start <- d$start
      d_end   <- d$end
      
      np2_start <- np2$start
      np2_end   <- np2$end
      
      j_start <- j$start
      j_end   <- j$end
      
      # UCA cuts 
      sub_loci$uca_v <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "uca", v_start, v_end)
      }))
      
      sub_loci$uca_np1 <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "uca", np1_start, np1_end)
      }))
      
      sub_loci$uca_d <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "uca", d_start, d_end)
      }))
      
      sub_loci$uca_np2 <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "uca", np2_start, np2_end)
      }))
      
      sub_loci$uca_j <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "uca", j_start, j_end)
      }))
      
      # True cuts 
      sub_loci$true_v <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "og_germline", v_start, v_end)
      }))
      
      sub_loci$true_np1 <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "og_germline", np1_start, np1_end)
      }))
      
      sub_loci$true_d <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "og_germline", d_start, d_end)
      }))
      
      sub_loci$true_np2 <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "og_germline", np2_start, np2_end)
      }))
      
      sub_loci$true_j <- unlist(lapply(1:nrow(sub_loci), function(x){
        cut_uca(sub_loci[x], "og_germline", j_start, j_end)
      }))
      
      sub_loci <- find_gene_ham(sub_loci, x)

      return(sub_loci)
    }))
    
    return(sub)
  }, mc.cores = nproc))

  message("  Panel '", label, "': ", nrow(results), " rows, cols: ",
          paste(intersect(c("v_ham","np1_ham","d_ham","np2_ham","j_ham"), names(results)), collapse=", "))

  nt_cols <- intersect(c("v_ham", "np1_ham", "d_ham", "np2_ham", "j_ham"), names(results))
  nt_long <- results %>%
    select(method_name, method, time, all_of(nt_cols)) %>%
    pivot_longer(
      cols = -c(method_name, method, time),
      names_to = "region",
      values_to = "value"
    ) %>%
    mutate(
      type = "NT",
      region = toupper(gsub("_ham", "", region))
    )
  
  all_data <- nt_long %>%
    mutate(chain = case_when(
        grepl("(_H|_heavy)$", method) ~ "Heavy",
        grepl("(_L|_light)$", method) ~ "Light"))
  
  all_data$region <- factor(all_data$region,
                          levels = c("V", "NP1", "D", "NP2", "J"))

  bar_data_time <- all_data %>%
    group_by(type, chain, time, method_name, region) %>%
    summarise(
      mean_value = mean(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(dataset_label = label)

  all_bar_data[[label]] <- bar_data_time
  all_data$dataset_label <- label
  all_raw_data[[label]] <- all_data
  }
  
  my_palette <- c(
    "UCAMP" = "#CC6677",
    "UCAMP HL" = "#B2182B",
    "Linearham 10,000" = "#332288",
    "Linearham 50,000" = "#88CCEE",
    "Partis" = "#AA4499",
    "UCAML" = "#DDCC77",
    "UCAML HL" = "#AA8844")

  combined_bar <- bind_rows(all_bar_data) %>%
    mutate(dataset_label = recode(dataset_label, "bcr-phylo" = "*bcr-phylo*"),
           dataset_label = factor(dataset_label,
                                  levels = c("*bcr-phylo*", "SimBLE Heavy", "SimBLE Light")),
           method_name = factor(method_name, levels = names(my_palette))) %>%
    splitDatasetLabel()

  freq_breaks <- c(100, 200, 300, 400)
  freq_labels <- list(
    "*bcr-phylo*"  = c("0.05", "0.07", "0.09", "0.10"),
    "SimBLE Heavy" = c("0.4", "0.07", "0.09", "0.10"),
    "SimBLE Light" = c("0.02", "0.04", "0.05", "0.06")
  )

  p_all <- ggplot(combined_bar,
                  aes(x = time, y = mean_value, color = method_name)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    facet_grid(region ~ sim_dataset + sim_chain, scales = "free") +
    facetted_pos_scales(
      x = list(
        sim_dataset == "*bcr-phylo*" ~
          scale_x_continuous(breaks = freq_breaks, labels = freq_labels[["*bcr-phylo*"]]),
        sim_dataset == "SimBLE" & sim_chain == "Heavy chain" ~
          scale_x_continuous(breaks = freq_breaks, labels = freq_labels[["SimBLE Heavy"]]),
        sim_dataset == "SimBLE" & sim_chain == "Light chain" ~
          scale_x_continuous(breaks = freq_breaks, labels = freq_labels[["SimBLE Light"]])
      )
    ) +
    scale_color_manual(values = my_palette) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Full sequence mutation frequency", y = "Mean NT reconstruction error",
         color = "Method") +
    theme_bw() +
    theme(strip.text.x = element_markdown(margin = margin(2, 2, 2, 2)),
          axis.text.x = element_text(angle = 45, hjust = 1))

  pdf(".../.../figures/supplemental/error_locs.pdf",
      width = 7.5, height = 8.25)
  print(p_all)
  dev.off()

  combined_raw <- bind_rows(all_raw_data) %>%
    mutate(method_name = as.character(method_name))

  heavy_box_data <- filter(combined_raw, dataset_label == "SimBLE Heavy",
                           time == 250, method_name == "UCAMP")

  p_heavy <- ggplot(heavy_box_data,
                    aes(x = region, y = value)) +
    geom_boxplot(outlier.size = 0.5, fill = my_palette["UCAMP"]) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "", y = "NT reconstruction error") +
    theme_bw()

  pdf(".../.../figures/accuracy/simble_heavy_error_loc.pdf",
      width = 1.8, height = 1.9929)
  print(p_heavy)
  dev.off()

  return(p_heavy)
}

getTrueGerm <- function(data, sim_type, sim_num = NULL, nproc=1){
  valid_times <- seq(100, 400, by = 50)
  if(sim_type == "simble"){
    data$time <- as.numeric(data$sample_time)
    data <- filter(data, time %in% valid_times)
    naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/simble/normal/all_samples_airr.tsv"))
    data$celltype <- naive_data$celltype[match(data$sequence_id, naive_data$sequence_id)]
    data$true_germ <- naive_data$germline_alignment[match(data$sequence_id, naive_data$sequence_id)]
  } else{
    data <- filter(data, time %in% valid_times)
    naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
    data$true_germ <- unlist(parallel::mclapply(1:nrow(data), function(x){
      naive_name <- sub("^[^_]*_[^_]*_", "", data$sequence_id[x])
      naive_name <- sub("_leaf.*$", "", naive_name)
      naive_data$sequence_alignment[naive_data$sequence_id == naive_name]
    }, mc.cores = nproc))
  }
  data <- observedMutations(data,
                            germlineColumn = "true_germ",
                            regionDefinition = NULL,
                            frequency = TRUE,
                            combine = TRUE, 
                            nproc = nproc)
  return(data)
}

cutSeq <- function(row_entry, data_col, start, end){
  substring(row_entry[[data_col]], start, end)
}

calc_mu_freq <- function(df, germline_col, seq_col, out_col) {
  df <- observedMutations(df,
                          germlineColumn = germline_col,
                          sequenceColumn = seq_col,
                          regionDefinition = NULL,
                          frequency = TRUE,
                          combine = TRUE)
  df[[out_col]] <- df$mu_freq
  df
}

findMuFreqRegion <- function(uca_data, nproc = 1){
  simble_data    <- airr::read_rearrangement(".../.../final_uca_sims/simble/normal/clones/normal_cg_igblast.tsv")
  bcr_phylo_data <- airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/normal/clones/bcr_phylo_igblast_data_cg.tsv")
  
  simble_uca <- filter(uca_data, data_set != "bcr-phylo")
  bcr_phylo_uca <- filter(uca_data, data_set == "bcr-phylo")
  
  process_dataset <- function(data, uca_data) {
    do.call(dplyr::bind_rows, parallel::mclapply(1:nrow(data), function(x) {
      print(x)
      tmp_data <- data[x, , drop = FALSE]
      indx <- which(uca_data$clone_id == tmp_data$clone_id)
      if(length(indx) == 0){
        return(NULL)
      }
      
      tmp_uca  <- uca_data[indx, ]
      
      # make sure the right locus info is used
      tmp_uca <- if(tmp_data$locus == "IGH") filter(tmp_uca, data_set != 'SimBLE Light') else filter(tmp_uca, data_set == 'SimBLE Light')
      
      if(nrow(tmp_uca) == 0){
        return(NULL)
      }
      
      regions <- get_regions(tmp_uca$og_germline[1], nchar(tmp_uca$uca_junction[1]))
      v_sites <- 1:(min(which(regions == "cdr3")) - 4)
      cdr3_sites <- (max(v_sites) + 1):(max(which(regions == "cdr3")) + 3)
      j_sites <- (max(cdr3_sites) + 1):length(regions)
      
      # True germline cuts
      tmp_data$true_v <- cutSeq(tmp_uca[1, ], "og_germline", min(v_sites),    max(v_sites))
      tmp_data$true_cdr3 <- cutSeq(tmp_uca[1, ], "og_germline", min(cdr3_sites), max(cdr3_sites))
      tmp_data$true_j <- cutSeq(tmp_uca[1, ], "og_germline", min(j_sites),    max(j_sites))
      
      # Observed sequence cuts
      tmp_data$seq_v <- cutSeq(tmp_data, "sequence_alignment", min(v_sites),    max(v_sites))
      tmp_data$seq_cdr3 <- cutSeq(tmp_data, "sequence_alignment", min(cdr3_sites), max(cdr3_sites))
      tmp_data$seq_j <- cutSeq(tmp_data, "sequence_alignment", min(j_sites),    max(j_sites))
      
      # Mutation frequencies: true germline vs observed
      for (region in c("v", "cdr3", "j")) {
        tmp_data <- calc_mu_freq(tmp_data,
                                 germline_col = paste0("true_", region),
                                 seq_col = paste0("seq_", region),
                                 out_col = paste0("true_", region, "_mu_freq"))
      }
      
      # UCA cuts + mutation frequencies per method
      for (method in unique(tmp_uca$method_name)) {
        method_row <- tmp_uca[tmp_uca$method_name == method, ][1, ]
        col_prefix <- gsub("_+", "_",
                           gsub("[^a-zA-Z0-9]", "_", tolower(trimws(method))))
        col_prefix <- sub("_$", "", col_prefix)
        
        tmp_data[[paste0(col_prefix, "_v")]] <- cutSeq(method_row, "uca", min(v_sites),    max(v_sites))
        tmp_data[[paste0(col_prefix, "_cdr3")]] <- cutSeq(method_row, "uca", min(cdr3_sites), max(cdr3_sites))
        tmp_data[[paste0(col_prefix, "_j")]] <- cutSeq(method_row, "uca", min(j_sites),    max(j_sites))
        
        for (region in c("v", "cdr3", "j")) {
          tmp_data <- calc_mu_freq(tmp_data,
                                   germline_col = paste0(col_prefix, "_", region),
                                   seq_col = paste0("seq_", region),
                                   out_col = paste0(col_prefix, "_", region, "_mu_freq"))
        }
      }
      
      tmp_data
    }, mc.cores = nproc))
  }
  
  list(
    simble = process_dataset(simble_data, simble_uca),
    bcr_phylo = process_dataset(bcr_phylo_data, bcr_phylo_uca)
  )
}


# ---- Simulations ----
sim_type <- "normal"
resolved <- FALSE
check_genes <- TRUE
bcr_phylo <- airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/normal/igblasted_data_cg.tsv")
simble <- airr::read_rearrangement(".../.../final_uca_sims/simble/normal/clones/normal_cg_igblast.tsv")
simble <- simble[simble$locus == "IGH",]

bcr_phylo <- getTrueGerm(data = bcr_phylo, sim_type = "bcr_phylo", nproc = nproc)
simble <- getTrueGerm(data = simble, sim_type = "simble", sim_num = sim_type, nproc = nproc)

valid_times <- seq(100, 400, by = 50)
bcr_sub <- bcr_phylo %>%
  group_by(clone_id, time) %>%
  summarise(mu_freq = mean(mu_freq, na.rm = TRUE), .groups = "drop") %>%
  mutate(source = "bcr-phylo", time = factor(time, levels = valid_times))

simble_sub <- simble %>%
  group_by(clone_id, time) %>%
  summarise(mu_freq = mean(mu_freq, na.rm = TRUE), .groups = "drop") %>%
  mutate(source = "Simble", time = factor(time, levels = valid_times))

combined <- bind_rows(bcr_sub, simble_sub)

p1 <- ggplot(combined, aes(x = time, y = mu_freq, fill = source)) +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(0.8)) +
  scale_fill_manual(values = c("bcr-phylo" = "#4E79A7", "Simble" = "#F28E2B"),
                    labels = c("bcr-phylo" = "*bcr-phylo*", "Simble" = "SimBLE")) +
  labs(x = "Rounds in the germinal center", y = "SHM frequency", fill = "Simulator") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", legend.text = element_markdown())

p2 <- ggplot(combined, aes(x = mu_freq, fill = source, color = source)) +
  geom_density(alpha = 0.4) +
  scale_fill_manual(values = c("bcr-phylo" = "#4E79A7", "Simble" = "#F28E2B"),
                    labels = c("bcr-phylo" = "*bcr-phylo*", "Simble" = "SimBLE")) +
  scale_color_manual(values = c("bcr-phylo" = "#4E79A7", "Simble" = "#F28E2B"),
                     labels = c("bcr-phylo" = "*bcr-phylo*", "Simble" = "SimBLE")) +
  labs(x = "SHM frequency", y = "Density", fill = "Simulator", color = "Simulator") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", legend.text = element_markdown()) +
  facet_wrap(~ time)

combined_plot <- p1 / p2

pdf(file.path(".../.../figures/supplemental/mu_freqs.pdf"),
    width = 7.5, height = 7.5)
print(combined_plot)
dev.off()


# Figure 2 Accuracy ------------------------------------------------------------
# Overall accuracy 

my_palette <- c(
  "UCAMP" = "#CC6677",
  "UCAMP HL" = "#B2182B",
  "Linearham 10,000" = "#332288",
  "Linearham 50,000" = "#88CCEE",
  "Partis" = "#AA4499",
  "UCAML" = "#DDCC77",
  "UCAML HL" = "#AA8844")

all_methods <- names(my_palette)

panels <- list(
  list(dataset = "bcr_phylo", chain = "H", label = "bcr-phylo"),
  list(dataset = "simble", chain = "H", label = "SimBLE Heavy"),
  list(dataset = "simble", chain = "L", label = "SimBLE Light"))

acc_results_list <- list()
full_results <- c()

for (panel in panels) {
  
  dataset <- panel$dataset
  pchain <- panel$chain
  label <- panel$label
  
  message("Running panel: ", label)
  
  if (dataset == "bcr_phylo") {
    naive_data <- suppressWarnings(
      airr::read_rearrangement(
        ".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
  } else {
    naive_data <- suppressWarnings(
      airr::read_rearrangement(
        file.path(".../.../final_uca_sims",
                  dataset, sim_type, "all_samples_airr.tsv")))
  }
  
  dowser_res <- cloneResults(dataset, sim_type, pchain, resolved,
                             check_genes, naive_data, nproc)
  tree_res <- treeResults(dataset, sim_type, pchain, resolved,
                          check_genes, naive_data, nproc)
  
  if (dataset == "simble") {
    method_end <- if (pchain == "H") "_heavy" else "_light"
    
    dowser_paired <- cloneResults(dataset, sim_type, chain = "HL", resolved,
                                  check_genes, naive_data, nproc)
    dowser_paired <- dowser_paired[endsWith(dowser_paired$method, method_end), ]
    dowser_paired$clone_id <- sub("_[^_]+$", "", dowser_paired$clone_id)
    dowser_res <- rbind(dowser_res, dowser_paired)
    rm(dowser_paired)
    
    tree_paired <- treeResults(dataset, sim_type, chain = "HL", resolved,
                               check_genes, naive_data, nproc)
    tree_paired <- tree_paired[endsWith(tree_paired$method, method_end), ]
    tree_paired$clone_id <- sub("_[^_]+$", "", tree_paired$clone_id)
    tree_res <- rbind(tree_res, tree_paired)
    rm(tree_paired)
  }
  
  lh_res <- linearhamResults(dataset, sim_type, pchain, naive_data, nproc)
  partis_res <- partisResults(dataset, sim_type, pchain, naive_data, nproc)
  
  df_list <- list(dowser_res, lh_res, partis_res, tree_res)
  common_clone_ids <- Reduce(intersect, lapply(df_list, function(df) df$clone_id))
  results <- do.call(rbind, lapply(df_list, function(df) {
    df[df$clone_id %in% common_clone_ids, ]
  }))
  
  results$method_name <- unlist(lapply(seq_len(nrow(results)), function(x) {
    m <- results$method[x]
    if (startsWith(m, "linearham")) {
      paste0("Linearham ", format(as.integer(results$iterations[x]),
                                  big.mark = ",", scientific = FALSE))
    } else if (startsWith(m, "tree")) {
      if (endsWith(m, "_L") | endsWith(m, "_H")) "UCAML"
      else "UCAML HL"
    } else if (startsWith(m, "partis")) {
      "Partis"
    } else if (startsWith(m, "dowser_HL")) {
      "UCAMP HL"
    } else {
      "UCAMP"
    }
  }))
  
  results$time <- as.numeric(results$time)
  results$method_name <- factor(results$method_name, levels = all_methods)
  
  results_summary <- results %>%
    group_by(time, method_name) %>%
    summarise(
      mean_uca_ham_aa = mean(uca_ham_aa, na.rm = TRUE),
      mean_uca_junc_ham_aa = mean(uca_junc_ham_aa, na.rm = TRUE),
      mean_uca_full_ham = mean(uca_full_ham, na.rm = TRUE),
      mean_uca_junction_ham = mean(uca_junction_ham, na.rm = TRUE),
      .groups = "drop")
  
  results_summary$dataset_label <- label
  acc_results_list[[label]] <- results_summary
  results$data_set <- panel$label
  full_results <- rbind(full_results, results)
  rm(results, results_summary, dowser_res, tree_res, lh_res, partis_res, naive_data, 
     df_list)
}

acc_data <- do.call(rbind, acc_results_list)
acc_data$dataset_label <- factor(acc_data$dataset_label,
                                 levels = c("bcr-phylo", "SimBLE Heavy", "SimBLE Light"))
acc_data$method_name <- factor(acc_data$method_name, levels = all_methods)

acc_long <- acc_data %>%
  pivot_longer(
    cols = c(mean_uca_ham_aa, mean_uca_junc_ham_aa,
             mean_uca_full_ham, mean_uca_junction_ham),
    names_to  = "metric",
    values_to = "value"
  ) %>%
  mutate(
    sequence_type = factor(
      ifelse(metric %in% c("mean_uca_ham_aa", "mean_uca_full_ham"),
             "Full Sequence", "Junction Sequence"),
      levels = c("Full Sequence", "Junction Sequence")
    ),
    measure_type = factor(
      ifelse(metric %in% c("mean_uca_ham_aa", "mean_uca_junc_ham_aa"), "AA", "NT"),
      levels = c("AA", "NT")
    )
  ) %>%
  splitDatasetLabel() %>%
  mutate(sim_dataset = fct_recode(sim_dataset, "*bcr-phylo*" = "bcr-phylo"))

# mean SHM frequency per time (bcr-phylo, SimBLE heavy, SimBLE light); used for the
# x ticks of acc_plots and the time strips of acc_box_all
time_mu_labels <- c("100" = "0.05, 0.04, 0.02", "150" = "0.06, 0.06, 0.03",
                    "200" = "0.07, 0.07, 0.04", "250" = "0.08, 0.08, 0.05",
                    "300" = "0.09, 0.09, 0.05", "350" = "0.09, 0.10, 0.06",
                    "400" = "0.10, 0.10, 0.06")

# per-row x ticks for acc_plots: mean SHM frequency at times 100, 200, 300, 400
acc_x_breaks <- c(100, 200, 300, 400)
acc_x_ticks <- function(i) {
  sapply(strsplit(time_mu_labels[as.character(acc_x_breaks)], ",\\s*"), `[`, i)
}
acc_x_scales <- list(
  sim_dataset == "*bcr-phylo*" ~
    scale_x_continuous(breaks = acc_x_breaks, labels = acc_x_ticks(1)),
  sim_dataset == "SimBLE" & sim_chain == "Heavy chain" ~
    scale_x_continuous(breaks = acc_x_breaks, labels = acc_x_ticks(2)),
  sim_dataset == "SimBLE" & sim_chain == "Light chain" ~
    scale_x_continuous(breaks = acc_x_breaks, labels = acc_x_ticks(3)))

acc_nt <- ggplot(filter(acc_long, measure_type == "NT"),
                 aes(x = time, y = value, color = method_name)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_grid2(sim_dataset + sim_chain ~ sequence_type, scales = "free",
              independent = "x", axes = "x", remove_labels = "y",
              labeller = labeller(sim_chain = function(x)
                paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  facetted_pos_scales(x = acc_x_scales) +
  scale_color_manual(values = my_palette, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "",
       y = "NT reconstruction error",
       color = "Method") +
  guides(color = guide_legend(ncol = 1)) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.text.y = element_markdown(size = 10, margin = margin(2, 2, 2, 2)),
    strip.background  = element_rect(fill = "grey92"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

acc_aa <- ggplot(filter(acc_long, measure_type == "AA"),
                 aes(x = time, y = value, color = method_name)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_grid2(sim_dataset + sim_chain ~ sequence_type, scales = "free",
              independent = "x", axes = "x", remove_labels = "y",
              labeller = labeller(sim_chain = function(x)
                paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  facetted_pos_scales(x = acc_x_scales) +
  scale_color_manual(values = my_palette, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean SHM frequency",
       y = "AA reconstruction error",
       color = "Method") +
  guides(color = guide_legend(ncol = 1)) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.text.y = element_markdown(size = 10, margin = margin(2, 2, 2, 2)),
    strip.background  = element_rect(fill = "grey92"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

acc_plots <- acc_nt / acc_aa + plot_layout(guides = "collect") &
  theme(legend.position = "right")

pdf(".../.../figures/supplemental/full_acc.pdf",
    width = 7.5, height = 7.5)
print(acc_plots)
dev.off()

saveRDS(full_results, ".../.../benchmarking/full_results.rds")

# Junction accuracy
uca_methods <- c("UCAMP", "UCAMP HL", "Linearham 10,000", "Linearham 50,000")
junc_acc_methods <- c(uca_methods, "Partis")

acc_junc_nt_all <- filter(acc_long, measure_type == "NT",
                          sequence_type == "Junction Sequence",
                          method_name %in% junc_acc_methods) %>%
  mutate(panel = "All Methods")

acc_junc_nt_uca <- filter(acc_long, measure_type == "NT",
                          sequence_type == "Junction Sequence",
                          method_name %in% uca_methods) %>%
  mutate(panel = "UCAMP | Linearham")

acc_junc_nt_data <- bind_rows(acc_junc_nt_all, acc_junc_nt_uca) %>%
  mutate(panel = factor(panel, levels = c("All Methods", "UCAMP | Linearham")),
         dataset_label = recode(dataset_label,
                                "bcr-phylo" = "*bcr-phylo*")) %>%
  splitDatasetLabel()

acc_junc_nt <- ggplot(acc_junc_nt_data,
                      aes(x = time, y = value, color = method_name)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_grid2(sim_dataset + sim_chain ~ panel, scales = "free_y", independent = "y",
              labeller = labeller(sim_chain = function(x)
                paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  scale_color_manual(values = my_palette, drop = TRUE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Number of simulated rounds in the germinal center",
       y = "NT reconstruction error",
       color = "Method") +
  guides(color = guide_legend(ncol = 1)) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 9),
    strip.text.y = element_markdown(size = 9, margin = margin(2, 2, 2, 2)),
    strip.background  = element_rect(fill = "grey92"),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 7),
    axis.text = element_text(size = 7),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 8)
  )

pdf(".../.../figures/accuracy/junc_acc.pdf",
    width = 7.5, height = 2.85)
print(acc_junc_nt)
dev.off()

# Time 250 boxplot
hl_methods <- c("UCAMP HL", "Tree HL")
box_data <- filter(full_results, time == 250) %>%
  filter(!(data_set == "bcr-phylo" & method_name %in% hl_methods)) %>%
  mutate(data_set = recode(data_set, "bcr-phylo" = "*bcr-phylo*")) %>%
  splitDatasetLabel("data_set")

signif_data <- box_data %>%
  group_by(data_set) %>%
  do({
    d <- .
    methods <- setdiff(unique(as.character(d$method_name)), "UCAMP")
    dowser_vals <- d$uca_full_ham[d$method_name == "UCAMP"]
    y_max <- max(d$uca_full_ham, na.rm = TRUE)
    purrr::imap_dfr(methods, function(m, i) {
      other_vals <- d$uca_full_ham[d$method_name == m]
      if (length(dowser_vals) > 0 && length(other_vals) > 0) {
        p <- wilcox.test(dowser_vals, other_vals)$p.value
        tibble(xmin = "UCAMP", xmax = m,
               annotations = format.pval(p, digits = 2),
               y_position = y_max * (1 + 0.22 * i))
      }
    })
  }) %>%
  ungroup() %>%
  splitDatasetLabel("data_set")

acc_box <- ggplot(box_data, aes(x = method_name, y = uca_full_ham, fill = method_name)) +
  geom_boxplot(outlier.size = 0.5) +
  ggsignif::geom_signif(data = signif_data,
                        aes(xmin = xmin, xmax = xmax, annotations = annotations,
                            y_position = y_position),
                        manual = TRUE, inherit.aes = FALSE,
                        textsize = 8 / .pt, vjust = 0) +
  facet_wrap(~ sim_dataset + sim_chain, nrow = 1, scales = "free",
             labeller = labeller(sim_chain = function(x)
               paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  scale_fill_manual(values = my_palette) +
  scale_x_discrete(drop = TRUE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25))) +
  labs(x = "",
       y = "NT reconstruction error") +
  theme_bw() +
  theme(
    strip.text = element_markdown(size = 10, margin = margin(2, 2, 2, 2)),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none",
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

pdf(".../.../figures/accuracy/junc_box.pdf",
    width = 5.75, height = 2.75)
print(acc_box)
dev.off()

# all time boxplots 
box_data_all <- full_results %>%
  filter(!(data_set == "bcr-phylo" & method_name %in% hl_methods)) %>%
  mutate(data_set = recode(data_set, "bcr-phylo" = "*bcr-phylo*")) %>%
  splitDatasetLabel("data_set")

# metric shown in acc_box_all; the tests and bracket heights use the same column
acc_box_var <- "uca_junction_ham"
# bracket labels: "stars" (significance stars) or "pvalue" (numeric p-values)
acc_box_label <- "stars"

# paired Wilcoxon (by clone) of UCAMP vs each other method, per time and dataset,
# shown as significance stars -- same approach as ns_junc_box
acc_box_stats <- lapply(setdiff(all_methods, "UCAMP"), function(m) {
  wide <- box_data_all %>%
    filter(method_name %in% c("UCAMP", m)) %>%
    mutate(method_name = as.character(method_name)) %>%
    select(clone_id, time, data_set, method_name, value = all_of(acc_box_var)) %>%
    pivot_wider(names_from = method_name, values_from = value)
  if (!all(c("UCAMP", m) %in% names(wide))) return(NULL)
  wide %>%
    filter(!is.na(UCAMP), !is.na(.data[[m]])) %>%
    group_by(time, data_set) %>%
    summarise(
      p = if (n() < 2) {
        NA_real_
      } else if (all(UCAMP == .data[[m]])) {
        1  # identical values for every paired clone: no evidence of a difference
      } else {
        suppressWarnings(wilcox.test(UCAMP, .data[[m]], paired = TRUE)$p.value)
      },
      .groups = "drop"
    ) %>%
    mutate(group1 = "UCAMP", group2 = m)
}) %>%
  bind_rows() %>%
  filter(!is.na(p)) %>%
  mutate(p.signif = symnum(p, corr = FALSE, na = FALSE,
                           cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
                           symbols = c("****", "***", "**", "*", "ns")))

# tallest upper whisker per panel (floored at 1 so flat-at-zero panels still get room)
acc_box_maxy <- box_data_all %>%
  group_by(time, data_set, method_name) %>%
  summarise(whisker = upperWhisker(.data[[acc_box_var]]), .groups = "drop") %>%
  group_by(time, data_set) %>%
  summarise(base_y = max(whisker, 1), .groups = "drop")

# bracket placement: y_max * (1 + 0.25 * i), ordered by method, plus an extra
# 0.12 * y_max for every baseline label below ("ns" or a p-value is taller than asterisks)
signif_data_all <- acc_box_stats %>%
  left_join(acc_box_maxy, by = c("time", "data_set")) %>%
  mutate(annotations = if (acc_box_label == "pvalue") {
           format.pval(p, digits = 1, eps = 1e-4)
         } else {
           as.character(p.signif)
         }) %>%
  group_by(time, data_set) %>%
  arrange(match(group2, all_methods), .by_group = TRUE) %>%
  mutate(n_tall_below = cumsum(lag(!grepl("^\\*+$", annotations), default = FALSE)),
         y_position = base_y * (1 + 0.25 * row_number() + 0.12 * n_tall_below)) %>%
  ungroup() %>%
  transmute(time, data_set, xmin = group1, xmax = group2,
            annotations, y_position) %>%
  splitDatasetLabel("data_set")


acc_box_all <- ggplot(box_data_all, aes(x = method_name, y = .data[[acc_box_var]],
                                        fill = method_name)) +
  geom_boxplot(outliers = FALSE) +
  # asterisks sit high in their text box while "ns" and p-values sit on the
  # baseline, so each gets its own vjust to land just above its bracket
  ggsignif::geom_signif(data = filter(signif_data_all, grepl("^\\*+$", annotations)),
                        aes(xmin = xmin, xmax = xmax, annotations = annotations,
                            y_position = y_position),
                        manual = TRUE, inherit.aes = FALSE,
                        textsize = 2.7,
                        vjust = 0.4) +
  ggsignif::geom_signif(data = filter(signif_data_all, !grepl("^\\*+$", annotations)),
                        aes(xmin = xmin, xmax = xmax, annotations = annotations,
                            y_position = y_position),
                        manual = TRUE, inherit.aes = FALSE,
                        textsize = 2.7,
                        vjust = 0) +
  ggh4x::facet_grid2(rows = vars(time), cols = vars(sim_dataset, sim_chain),
                     scales = "free", independent = "y",
                     labeller = labeller(time = function(x)
                       paste0(x, "<br><span style='font-size:8pt'>",
                              time_mu_labels[as.character(x)], "</span>"))) +
  scale_fill_manual(values = my_palette) +
  scale_x_discrete(drop = TRUE) +
  expand_limits(y = 0) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "",
       y = "NT reconstruction error") +
  theme_bw() +
  theme(
    strip.text = element_markdown(size = 8),
    strip.text.x = element_markdown(size = 8, margin = margin(1, 2, 1, 2)),
    strip.text.y = element_markdown(size = 8),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none",
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 8)
  )

pdf(".../.../figures/supplemental/all_junc_box.pdf",
    width = 7.5, height = 8.5)
print(acc_box_all)
dev.off()

# Error location
error_plot <- locationError(full_results,"normal", FALSE, TRUE, nproc)

# error stats 
all_raw_data <- readRDS(".../.../figures/supplemental/error_locs_raw.rds")
bcr_phylo <- all_raw_data$`bcr-phylo`
simble_h <- all_raw_data$`SimBLE Heavy`
simble_l <- all_raw_data$`SimBLE Light`

bp_250 <- filter(bcr_phylo, time == 250)
bp_250$value[is.na(bp_250$value)] <- 0 # means they did not have the region in igblast
sh_250 <- filter(simble_h, time == 250)
sh_250$value[is.na(sh_250$value)] <- 0
shl_250 <- filter(simble_l, time == 250)
shl_250$value[is.na(shl_250$value)] <- 0

top <- sum(bp_250$value[bp_250$region == "V"], bp_250$value[bp_250$region == "J"],
           sh_250$value[sh_250$region == "V"], sh_250$value[sh_250$region == "J"])
bottom <- sum(bp_250$value[!bp_250$region %in% c("V", "J")],
              sh_250$value[!sh_250$region %in% c("V", "J")])
round(top/bottom, 2)

top_l <- sum(sh_250$value[sh_250$region %in% c("V", "J")])
bottom_l <- sum(sh_250$value[!sh_250$region %in% c("V", "J")])
round(top_l/bottom_l, 2)

ucamp_sh <- filter(sh_250, method_name == "UCAMP")
ucamp_sh_avg_ham <- ucamp_sh %>%
  group_by(region) %>%
  summarise(mean_error = round(mean(value), 1))

ucamp_bp <- filter(bp_250, method_name == "UCAMP")
ucamp_bp_avg_ham <- ucamp_bp %>%
  group_by(region) %>%
  summarise(mean_error = round(mean(value), 1))

# UCA Mu freq
mu_palette <- c(
  "True" = "white",
  "UCAMP" = "#CC6677",
  "UCAMP HL" = "#B2182B",
  "Linearham 10,000" = "#332288",
  "Linearham 50,000" = "#88CCEE",
  "Partis" = "#AA4499",
  "UCAML" = "#DDCC77",
  "UCAML HL" = "#AA8844")

mu_info <- findMuFreqRegion(full_results, nproc)

plot_data <- bind_rows(
  mu_info$simble %>% mutate(dataset = "SimBLE", time = sample_time),
  mu_info$bcr_phylo %>% mutate(dataset = "bcr-phylo", time = time)
) %>%
  mutate(chain = ifelse(locus == "IGH", "Heavy chain", "Light chain")) %>%
  select(-any_of(c("mu_freq", "mu_count")))

saveRDS(plot_data, ".../.../figures/accuracy/mu_freq_plot_data.rds")

mu_long <- plot_data %>%
  pivot_longer(
    cols = ends_with("_mu_freq"),
    names_to  = "col_name",
    values_to = "mu_freq"
  ) %>%
  mutate(
    chain = recode(chain, "Heavy" = "Heavy chain", "Light" = "Light chain"),
    region = sub(".*_(v|cdr3|j)_mu_freq$", "\\1", col_name),
    method_prefix = sub("_(v|cdr3|j)_mu_freq$",   "",    col_name),
    region = factor(region, levels = c("v", "cdr3", "j"),
                    labels = c("V", "Junction", "J")),
    method = case_when(
      method_prefix == "true" ~ "True",
      method_prefix == "dowser" ~ "UCAMP",
      method_prefix == "dowser_hl" ~ "UCAMP HL",
      method_prefix == "linearham_10_000" ~ "Linearham 10,000",
      method_prefix == "linearham_50_000" ~ "Linearham 50,000",
      method_prefix == "partis" ~ "Partis",
      method_prefix == "dowser_w_o_olga" ~ "UCAML",
      method_prefix == "dowser_hl_w_o_olga" ~ "UCAML HL",
      TRUE ~ method_prefix
    ),
    method = factor(method, levels = names(mu_palette))
  )

mu_comparisons <- lapply(
  setdiff(levels(mu_long$method), "True"),
  function(m) c("True", m)
)

box_theme <- theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text = element_text(size = 8), 
        legend.position = "none")

mu_all_data <- mu_long %>%
  filter(!is.na(mu_freq)) %>%
  mutate(dataset = factor(recode(dataset, "bcr-phylo" = "*bcr-phylo*"),
                          levels = c("*bcr-phylo*", "SimBLE")))

# bcr-phylo has no HL runs; a comparison with a missing group makes the whole
# panel's tests fail silently, so bcr-phylo gets its own comparison list
mu_comparisons_bcr <- Filter(function(x) !x[2] %in% c("UCAMP HL", "UCAML HL"), mu_comparisons)

mu_all <- ggplot(mu_all_data, aes(x = method, y = mu_freq, fill = method)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.4) +
  stat_compare_means(data = filter(mu_all_data, dataset == "*bcr-phylo*"),
                     comparisons = mu_comparisons_bcr, method = "wilcox.test",
                     label = "p.signif", size = 2.5) +
  stat_compare_means(data = filter(mu_all_data, dataset == "SimBLE"),
                     comparisons = mu_comparisons, method = "wilcox.test",
                     label = "p.signif", size = 2.5) +
  scale_fill_manual(values = mu_palette) +
  facet_grid(region ~ dataset + chain, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Mutation frequency") +
  box_theme +
  theme(strip.text.x = element_markdown(size = 8, margin = margin(2, 2, 2, 2)))

pdf(".../.../figures/supplemental/mu_freq_results.pdf",
    width = 7.5, height = 7.5)
print(mu_all)
dev.off()


mu_freq_box <- mu_long %>%
  filter(chain == "Heavy chain", time == 250,
         region == "Junction", dataset != "bcr-phylo", !is.na(mu_freq)) %>%
  ggplot(aes(x = method, y = mu_freq, fill = method)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.4) +
  stat_compare_means(comparisons = mu_comparisons, method = "wilcox.test",
                     label = "p.signif", size = 2.2, vjust = 0.4) +
  scale_fill_manual(values = mu_palette) +
  facet_grid(~ region, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "SHM frequency") +
  box_theme

pdf(".../.../figures/accuracy/simble_junction_mu_freq.pdf",
    width = 3.02, height = 2.7)
print(mu_freq_box)
dev.off()

# UCAML vs UCAMP
uca_compare_methods <- c("UCAMP", "UCAMP HL", "UCAML", "UCAML HL")

uca_facet_data <- acc_long %>%
  filter(method_name %in% uca_compare_methods) %>%
  mutate(measure_type = factor(measure_type, levels = c("NT", "AA")))

uca_compare_titles <- c(
  "bcr-phylo" = "*bcr-phylo*",
  "SimBLE Heavy" = "SimBLE heavy chain",
  "SimBLE Light" = "SimBLE light chain")

# x tick labels (mutation frequency) at times 100, 200, 300, 400
uca_compare_breaks <- c(100, 200, 300, 400)
uca_compare_tick_labels <- list(
  "bcr-phylo" = c("0.047", "0.070", "0.087", "0.100"),
  "SimBLE Heavy" = c("0.041", "0.069", "0.088", "0.101"),
  "SimBLE Light" = c("0.022", "0.039", "0.050", "0.059"))

make_uca_dataset_plot <- function(ds) {
  ggplot(filter(uca_facet_data, dataset_label == ds),
         aes(x = time, y = value, color = method_name)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    facet_grid(measure_type ~ sequence_type, scales = "free_y") +
    scale_color_manual(values = my_palette[uca_compare_methods],
                       limits = uca_compare_methods, drop = FALSE) +
    scale_x_continuous(breaks = uca_compare_breaks,
                       labels = uca_compare_tick_labels[[ds]]) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = uca_compare_titles[[ds]],
         x = if (ds == "SimBLE Light") "Mean SHM frequency" else NULL,
         y = if (ds == "SimBLE Heavy") "Reconstruction error" else NULL,
         color = "Method") +
    theme_bw() +
    theme(plot.title = element_markdown(hjust = 0.5),
          strip.background = element_rect(fill = "grey92")) +
    # bcr-phylo lacks HL methods; drop its legend so only the full one is collected
    if (ds == "bcr-phylo") guides(color = "none") else NULL
}

uca_compare_datasets <- c("bcr-phylo", "SimBLE Heavy", "SimBLE Light")
uca_dataset_plots <- lapply(uca_compare_datasets, make_uca_dataset_plot)

uca_compare_plot <- wrap_plots(uca_dataset_plots, ncol = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

pdf(file.path(".../.../figures/supplemental/ucaml_vs_ucamp.pdf"),
    width = 7.5, height = 7.5)
print(uca_compare_plot)
dev.off()

# NS supplement
sim_type <- "ns"
panels <- list(
  list(dataset = "bcr_phylo", chain = "H", label = "bcr-phylo"),
  list(dataset = "simble", chain = "H", label = "SimBLE Heavy"),
  list(dataset = "simble", chain = "L", label = "SimBLE Light"))

acc_results_list <- list()
full_results <- c()

for (panel in panels) {
  
  dataset <- panel$dataset
  pchain <- panel$chain
  label <- panel$label
  
  message("Running panel: ", label)
  
  if (dataset == "bcr_phylo") {
    naive_data <- suppressWarnings(
      airr::read_rearrangement(
        ".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))
  } else {
    naive_data <- suppressWarnings(
      airr::read_rearrangement(
        file.path(".../.../final_uca_sims",
                  dataset, sim_type, "all_samples_airr.tsv")))
  }
  
  dowser_res <- cloneResults(dataset, sim_type, pchain, resolved,
                             check_genes, naive_data, nproc)
  tree_res <- treeResults(dataset, sim_type, pchain, resolved,
                          check_genes, naive_data, nproc)
  
  if (dataset == "simble") {
    method_end <- if (pchain == "H") "_heavy" else "_light"
    
    dowser_paired <- cloneResults(dataset, sim_type, chain = "HL", resolved,
                                  check_genes, naive_data, nproc)
    dowser_paired <- dowser_paired[endsWith(dowser_paired$method, method_end), ]
    dowser_paired$clone_id <- sub("_[^_]+$", "", dowser_paired$clone_id)
    dowser_res <- rbind(dowser_res, dowser_paired)
    rm(dowser_paired)
    
    tree_paired <- treeResults(dataset, sim_type, chain = "HL", resolved,
                               check_genes, naive_data, nproc)
    tree_paired <- tree_paired[endsWith(tree_paired$method, method_end), ]
    tree_paired$clone_id <- sub("_[^_]+$", "", tree_paired$clone_id)
    tree_res <- rbind(tree_res, tree_paired)
    rm(tree_paired)
  }
  
  lh_res <- linearhamResults(dataset, sim_type, pchain, naive_data, nproc)
  partis_res <- partisResults(dataset, sim_type, pchain, naive_data, nproc)
  
  df_list <- list(dowser_res, lh_res, partis_res, tree_res)
  common_clone_ids <- Reduce(intersect, lapply(df_list, function(df) df$clone_id))
  results <- do.call(rbind, lapply(df_list, function(df) {
    df[df$clone_id %in% common_clone_ids, ]
  }))
  
  results$method_name <- unlist(lapply(seq_len(nrow(results)), function(x) {
    m <- results$method[x]
    if (startsWith(m, "linearham")) {
      paste0("Linearham ", format(as.integer(results$iterations[x]),
                                  big.mark = ",", scientific = FALSE))
    } else if (startsWith(m, "tree")) {
      if (endsWith(m, "_L") | endsWith(m, "_H")) "UCAML"
      else "UCAML HL"
    } else if (startsWith(m, "partis")) {
      "Partis"
    } else if (startsWith(m, "dowser_HL")) {
      "UCAMP HL"
    } else {
      "UCAMP"
    }
  }))
  
  results$time <- as.numeric(results$time)
  results$method_name <- factor(results$method_name, levels = all_methods)
  
  results_summary <- results %>%
    group_by(time, method_name) %>%
    summarise(
      mean_uca_ham_aa = mean(uca_ham_aa, na.rm = TRUE),
      mean_uca_junc_ham_aa = mean(uca_junc_ham_aa, na.rm = TRUE),
      mean_uca_full_ham = mean(uca_full_ham, na.rm = TRUE),
      mean_uca_junction_ham = mean(uca_junction_ham, na.rm = TRUE),
      .groups = "drop")
  
  results_summary$dataset_label <- label
  acc_results_list[[label]] <- results_summary
  results$data_set <- panel$label
  full_results <- rbind(full_results, results)
  rm(results, results_summary, dowser_res, tree_res, lh_res, partis_res, naive_data, 
     df_list)
}

ns_acc_data <- do.call(rbind, acc_results_list)
ns_acc_data$dataset_label <- recode(ns_acc_data$dataset_label, "bcr-phylo" = "*bcr-phylo*")
ns_acc_data$dataset_label <- factor(ns_acc_data$dataset_label,
                                 levels = c("*bcr-phylo*", "SimBLE Heavy", "SimBLE Light"))
ns_acc_data$method_name <- factor(ns_acc_data$method_name, levels = all_methods)

ns_acc_long <- ns_acc_data %>%
  pivot_longer(
    cols = c(mean_uca_ham_aa, mean_uca_junc_ham_aa,
             mean_uca_full_ham, mean_uca_junction_ham),
    names_to  = "metric",
    values_to = "value"
  ) %>%
  mutate(
    sequence_type = factor(
      ifelse(metric %in% c("mean_uca_ham_aa", "mean_uca_full_ham"),
             "Full Sequence", "Junction Sequence"),
      levels = c("Full Sequence", "Junction Sequence")
    ),
    measure_type = factor(
      ifelse(metric %in% c("mean_uca_ham_aa", "mean_uca_junc_ham_aa"), "AA", "NT"),
      levels = c("AA", "NT")
    )
  ) %>%
  splitDatasetLabel()

# x tick labels (mean SHM frequency) at times 100, 200, 300, 400, per dataset row
ns_x_breaks <- c(100, 200, 300, 400)
ns_x_scales <- list(
  sim_dataset == "*bcr-phylo*" ~
    scale_x_continuous(breaks = ns_x_breaks, labels = c("0.09", "0.16", "0.22", "0.26")),
  sim_dataset == "SimBLE" & sim_chain == "Heavy chain" ~
    scale_x_continuous(breaks = ns_x_breaks, labels = c("0.04", "0.08", "0.12", "0.15")),
  sim_dataset == "SimBLE" & sim_chain == "Light chain" ~
    scale_x_continuous(breaks = ns_x_breaks, labels = c("0.02", "0.04", "0.06", "0.08")))

ns_acc_nt <- ggplot(filter(ns_acc_long, measure_type == "NT"),
                 aes(x = time, y = value, color = method_name)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_grid2(sim_dataset + sim_chain ~ sequence_type, scales = "free", independent = "all", axes = "x",
              labeller = labeller(sim_chain = function(x)
                paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  facetted_pos_scales(x = ns_x_scales) +
  scale_color_manual(values = my_palette, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "",
       y = "NT reconstruction error",
       color = "Method") +
  guides(color = guide_legend(ncol = 1)) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.text.y = element_markdown(size = 10, margin = margin(2, 2, 2, 2)),
    strip.background  = element_rect(fill = "grey92"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

ns_acc_aa <- ggplot(filter(ns_acc_long, measure_type == "AA"),
                 aes(x = time, y = value, color = method_name)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_grid2(sim_dataset + sim_chain ~ sequence_type, scales = "free", independent = "all", axes = "x",
              labeller = labeller(sim_chain = function(x)
                paste0("<span style='font-size:8pt'>", x, "</span>"))) +
  facetted_pos_scales(x = ns_x_scales) +
  scale_color_manual(values = my_palette, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean SHM frequency",
       y = "AA reconstruction error",
       color = "Method") +
  guides(color = guide_legend(ncol = 1)) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.text.y = element_markdown(size = 10, margin = margin(2, 2, 2, 2)),
    strip.background  = element_rect(fill = "grey92"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

ns_acc_plots <- ns_acc_nt / ns_acc_aa + plot_layout(guides = "collect") &
  theme(legend.position = "right")

pdf(".../.../figures/supplemental/ns_acc.pdf",
    width = 7.5, height = 7.5)
print(ns_acc_plots)
dev.off()



# NS junction accuracy boxplots (paired Wilcoxon vs. UCAMP) --------------------
ns_box_data <- full_results %>%
  filter(!is.na(method_name)) %>%
  mutate(dataset_label = recode(data_set, "bcr-phylo" = "*bcr-phylo*"),
         dataset_label = factor(dataset_label,
                                levels = c("*bcr-phylo*", "SimBLE Heavy", "SimBLE Light")),
         time = factor(time)) %>%
  splitDatasetLabel()

ns_box_other_methods <- setdiff(all_methods, "UCAMP")

ns_box_stats <- lapply(ns_box_other_methods, function(m) {
  ns_box_data %>%
    filter(method_name %in% c("UCAMP", m)) %>%
    select(clone_id, time, dataset_label, method_name, uca_full_ham) %>%
    pivot_wider(names_from = method_name, values_from = uca_full_ham) %>%
    filter(!is.na(UCAMP), !is.na(.data[[m]])) %>%
    group_by(time, dataset_label) %>%
    summarise(
      p = if (n() < 2) {
        NA_real_
      } else if (all(UCAMP == .data[[m]])) {
        1  # identical values for every paired clone: no evidence of a difference
      } else {
        suppressWarnings(wilcox.test(UCAMP, .data[[m]], paired = TRUE)$p.value)
      },
      .groups = "drop"
    ) %>%
    mutate(group1 = "UCAMP", group2 = m)
}) %>%
  bind_rows() %>%
  filter(!is.na(p)) %>%
  mutate(p.signif = symnum(p, corr = FALSE, na = FALSE,
                           cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
                           symbols = c("****", "***", "**", "*", "ns")))

ns_box_maxy <- ns_box_data %>%
  group_by(time, dataset_label, method_name) %>%
  summarise(whisker = upperWhisker(uca_full_ham), .groups = "drop") %>%
  group_by(time, dataset_label) %>%
  summarise(base_y = max(whisker, 1), .groups = "drop")

ns_box_signif <- ns_box_stats %>%
  left_join(ns_box_maxy, by = c("time", "dataset_label")) %>%
  group_by(time, dataset_label) %>%
  arrange(match(group2, all_methods), .by_group = TRUE) %>%
  mutate(n_ns_below = cumsum(lag(as.character(p.signif) == "ns", default = FALSE)),
         y_position = base_y * (1 + 0.25 * row_number() + 0.15 * n_ns_below)) %>%
  ungroup() %>%
  transmute(time, dataset_label, xmin = group1, xmax = group2,
            annotations = as.character(p.signif), y_position) %>%
  splitDatasetLabel()

ns_time_mu_labels <- c("100" = "0.09, 0.04, 0.02", "150" = "0.13, 0.06, 0.03",
                       "200" = "0.16, 0.08, 0.04", "250" = "0.19, 0.10, 0.05",
                       "300" = "0.22, 0.12, 0.06", "350" = "0.24, 0.13, 0.07",
                       "400" = "0.26, 0.15, 0.08")

ns_junc_box <- ggplot(ns_box_data,
                      aes(x = method_name, y = uca_full_ham, fill = method_name)) +
  geom_boxplot(outliers = FALSE) +
  ggsignif::geom_signif(data = filter(ns_box_signif, annotations != "ns"),
                        aes(xmin = xmin, xmax = xmax, annotations = annotations,
                            y_position = y_position),
                        manual = TRUE, inherit.aes = FALSE,
                        textsize = 2.7,
                        vjust = 0.4) +
  ggsignif::geom_signif(data = filter(ns_box_signif, annotations == "ns"),
                        aes(xmin = xmin, xmax = xmax, annotations = annotations,
                            y_position = y_position),
                        manual = TRUE, inherit.aes = FALSE,
                        textsize = 2.7,
                        vjust = 0) +
  ggh4x::facet_grid2(rows = vars(time), cols = vars(sim_dataset, sim_chain),
                     scales = "free", independent = "y",
                     labeller = labeller(time = function(x)
                       paste0(x, "<br><span style='font-size:8pt'>",
                              ns_time_mu_labels[as.character(x)], "</span>"))) +
  scale_fill_manual(values = my_palette) +
  scale_x_discrete(drop = TRUE) +
  expand_limits(y = 0) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "",
       y = "NT reconstruction error") +
  theme_bw() +
  theme(
    strip.text = element_markdown(size = 8),
    strip.text.x = element_markdown(size = 8, margin = margin(1, 2, 1, 2)),
    strip.text.y = element_markdown(size = 8),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none",
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 8)
  )

pdf(".../.../figures/supplemental/ns_junc.pdf",
    width = 7.5, height = 7.75)
print(ns_junc_box)
dev.off()

# subsampling ---------------------------------------------------------------------
compareSubsampleMethods(resolved = FALSE, search = "codon", nproc = nproc)

# HIV + HIV sim figure ------------------------------------------------
hiv_fig_base_path <- ".../.../final_uca_sims/bcr_phylo/hiv/"
hiv_fig_fig_path <- ".../.../figures/hiv"

hiv_fig_palette <- c(
  "UCAMP" = "#CC6677",
  "UCAMP HL" = "#B2182B",
  "Linearham 10,000" = "#332288",
  "Linearham 50,000" = "#88CCEE",
  "Partis" = "#AA4499",
  "UCAML" = "#DDCC77",
  "UCAML HL" = "#AA8844"
)

# --- VRC01 junction data ---
dows_res <- readRDS(file.path(hiv_fig_base_path, "clones", "vrc01_hclones_LH.rds"))
regions <- dows_res$data[[1]]@region
junction_regions <- (min(which(regions == "cdr3")) - 3):(max(which(regions == "cdr3")) + 3)
vrc01_aa_sites <- (junction_regions[seq(3, length(junction_regions), by = 3)]) / 3

vrc01_dowser <- append(strsplit(dows_res$UCA[[1]]$ungapped, "")[[1]], "N")
vrc01_dowser_junc <- paste0(vrc01_dowser[junction_regions], collapse = "")

vrc01_lh_raw <- readLines(file.path(hiv_fig_fig_path,
  "lh_python3",
  "vrc01",
  "aa_naive_seqs.dnamap"))
vrc01_lh_seq <- strsplit(strsplit(vrc01_lh_raw[2], ",")[[1]][2], "")[[1]]
vrc01_lh_junc <- paste0(vrc01_lh_seq[junction_regions], collapse = "")

vrc01_arpp_aa <- strsplit('QVQLVQSGAEVKKPGASVKVSCKASGYTFTGYYMHWVRQAPGQGLEWMGWINPNSGGTNYAQKFQGRVTMTRDTSISTAYMELSRLRSDDTAVYYCARRAYCGGDDCNSWDFQHWGQGTLVTVSS', "")[[1]]
vrc01_arpp_junc <- paste0(vrc01_arpp_aa[vrc01_aa_sites], collapse = "")

p_junc_vrc01 <- make_junction_plot(
  translateDNA(vrc01_dowser_junc),
  translateDNA(vrc01_lh_junc),
  vrc01_arpp_junc,
  positions = vrc01_aa_sites,
  labels = c("UCAMP", "Linearham", "ARPP")) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_text(angle = 0, size = 8, hjust = 1))

# --- PC64 junction data ---
dows_res <- readRDS(file.path(hiv_fig_base_path, "clones", "pc64_hclones_LH.rds"))
regions <- dows_res$data[[1]]@region
junction_regions <- (min(which(regions == "cdr3")) - 3):(max(which(regions == "cdr3")) + 3)
pc64_aa_sites <- (junction_regions[seq(3, length(junction_regions), by = 3)]) / 3

pc64_dowser <- append(strsplit(dows_res$UCA[[1]]$ungapped, "")[[1]], "N")
pc64_dowser_junc <- paste0(pc64_dowser[junction_regions], collapse = "")

pc64_lh_raw <- readLines(file.path(hiv_fig_fig_path,
                                   "lh_python3",
                                   "pc64",
                                   "aa_naive_seqs.dnamap"))
pc64_lh_seq <- strsplit(strsplit(pc64_lh_raw[2], ",")[[1]][2], "")[[1]]
pc64_lh_junc <- paste0(pc64_lh_seq[junction_regions], collapse = "")

pc64_arpp_aa <- strsplit('EVQLVESGGGLVKPGGSLRLSCAASGFTFSNAWMSWVRQAPGKGLEWVGRIKSKTDGGTTDYAAPVKGRFTISRDDSKNTLYLQMNSLKTEDTAVYYCTTGVETYDFWSGYYDDYYYYYYMDVWGKGTTVTVSS', "")[[1]]
pc64_arpp_junc <- paste0(pc64_arpp_aa[pc64_aa_sites], collapse = "")

p_junc_pc64 <- make_junction_plot(
  translateDNA(pc64_dowser_junc),
  translateDNA(pc64_lh_junc),
  pc64_arpp_junc,
  positions = pc64_aa_sites,
  labels = c("UCAMP", "Linearham", "ARPP")) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.y = element_text(angle = 0, size = 8, hjust = 1))

# --- Stacked logo plots ---
hiv_fig_read_pdf_as_grob <- function(pdf_path, dpi = 300) {
  pdf_path <- path.expand(pdf_path)
  tmp_png <- tempfile(fileext = ".png")
  system2("pdftoppm", args = c("-png", "-r", dpi, "-singlefile", pdf_path,
                               tools::file_path_sans_ext(tmp_png)))
  tmp_out <- paste0(tools::file_path_sans_ext(tmp_png), ".png")
  img <- png::readPNG(tmp_out)
  unlink(tmp_out)
  grid::rasterGrob(img, width = unit(1, "npc"), height = unit(1, "npc"),
                   interpolate = TRUE)
}

hiv_fig_logo_plot <- function(grob, ylab = "Relative likelihood", label_width = 0.05) {
  cowplot::ggdraw() +
    cowplot::draw_grob(grob, x = label_width, width = 1 - label_width) +
    cowplot::draw_label(ylab, x = label_width / 2, y = 0.5, angle = 90, size = 10)
}

vrc01_logo_grob <- hiv_fig_read_pdf_as_grob(file.path(hiv_fig_fig_path, "stacked_vrc01.pdf"))
vrc01_logo_plot <- hiv_fig_logo_plot(vrc01_logo_grob)

pc64_logo_grob <- hiv_fig_read_pdf_as_grob(file.path(hiv_fig_fig_path, "stacked_pc64.pdf"))
pc64_logo_plot <- hiv_fig_logo_plot(pc64_logo_grob)

# --- Accuracy data (NT junction) ---
hiv_fig_naive <- suppressWarnings(airr::read_rearrangement(
  ".../.../final_uca_sims/bcr_phylo/new_naive.tsv"))

hiv_fig_dowser <- cloneResults("bcr_phylo", "hiv", chain = "H", resolved = TRUE,
                             check_genes = TRUE, naive_data = hiv_fig_naive, nproc = nproc)
hiv_fig_lh <- linearhamResults("bcr_phylo", "hiv", "H", hiv_fig_naive, nproc)
hiv_fig_partis <- partisResults("bcr_phylo", "hiv", "H", hiv_fig_naive, nproc)
hiv_fig_tree <- treeResults("bcr_phylo", "hiv", "H", TRUE, TRUE, hiv_fig_naive, nproc)

hiv_fig_df_list <- list(hiv_fig_dowser, hiv_fig_lh, hiv_fig_partis, hiv_fig_tree)
hiv_fig_common_ids <- Reduce(intersect, lapply(hiv_fig_df_list, function(df) df$clone_id))
hiv_fig_results <- do.call(rbind, lapply(hiv_fig_df_list, function(df) {
  df[df$clone_id %in% hiv_fig_common_ids, ]
}))

hiv_fig_results$method_name <- unlist(lapply(seq_len(nrow(hiv_fig_results)), function(x) {
  m <- hiv_fig_results$method[x]
  if (startsWith(m, "linearham")) {
    paste0("Linearham ", format(as.integer(hiv_fig_results$iterations[x]),
                                big.mark = ",", scientific = FALSE))
  } else if (startsWith(m, "tree")) {
    if (endsWith(m, "_L") | endsWith(m, "_H")) "UCAML" else "UCAML HL"
  } else if (startsWith(m, "partis")) {
    "Partis"
  } else if (startsWith(m, "dowser_HL")) {
    "UCAMP HL"
  } else {
    "UCAMP"
  }
}))

hiv_fig_method_order <- c("UCAMP", "Linearham 10,000", "Linearham 50,000",
                       "Partis", "UCAML")
hiv_fig_results$method_name <- factor(hiv_fig_results$method_name, levels = hiv_fig_method_order)
hiv_fig_results <- hiv_fig_results[!is.na(hiv_fig_results$method_name), ]

hiv_fig_comparisons <- lapply(hiv_fig_method_order[-1], function(m) c("UCAMP", m))

p_acc <- ggplot(hiv_fig_results, aes(x = method_name, y = uca_junction_ham,
                                  fill = method_name)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.4) +
  stat_compare_means(comparisons = hiv_fig_comparisons, method = "wilcox.test",
                     label = "p.format", size = 8/.pt) +
  scale_fill_manual(values = hiv_fig_palette) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "", y = "NT reconstruction error") +
  theme_bw() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.title.y = element_text(size = 9, margin = margin(r = 2)))

# --- combined figure ---
hiv_fig_row_title <- function(label) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = label,
                      fontface = "bold", size = 12 / .pt) +
    theme_void()
}

hiv_design <- "AA\nBC\nDD\nEF"

hiv_combined <- hiv_fig_row_title("PC64") +
  p_junc_pc64 + pc64_logo_plot +
  hiv_fig_row_title("VRC01") +
  p_junc_vrc01 + vrc01_logo_plot +
  plot_layout(design = hiv_design,
              heights = c(0.4, 2.18, 0.4, 2.18))

pdf(file.path(hiv_fig_fig_path, "hiv.pdf"), width = 7.5, height = 4)
print(hiv_combined)
dev.off()

hiv_sims_combined <- wrap_elements(full = p_acc)

pdf(file.path(hiv_fig_fig_path, "hiv_sims.pdf"), width = 7.5, height = 3)
print(hiv_sims_combined)
dev.off()

# --- HIV simulation accuracy boxplots ---
hiv_fig_acc_long <- hiv_fig_results %>%
  pivot_longer(
    cols = c(uca_ham_aa, uca_junc_ham_aa, uca_full_ham, uca_junction_ham),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    sequence_type = factor(
      ifelse(metric %in% c("uca_ham_aa", "uca_full_ham"),
             "Full Sequence", "Junction Sequence"),
      levels = c("Full Sequence", "Junction Sequence")
    ),
    measure_type = factor(
      ifelse(metric %in% c("uca_ham_aa", "uca_junc_ham_aa"), "AA", "NT"),
      levels = c("AA", "NT")
    )
  )

hiv_fig_acc_nt <- ggplot(filter(hiv_fig_acc_long, measure_type == "NT"),
                      aes(x = method_name, y = value, fill = method_name)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.4) +
  stat_compare_means(comparisons = hiv_fig_comparisons, method = "wilcox.test",
                     label = "p.format", size = 8 / .pt) +
  facet_wrap(~ sequence_type, scales = "free_y") +
  scale_fill_manual(values = hiv_fig_palette) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "", y = "NT reconstruction error") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none",
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

hiv_fig_acc_aa <- ggplot(filter(hiv_fig_acc_long, measure_type == "AA"),
                      aes(x = method_name, y = value, fill = method_name)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.4) +
  stat_compare_means(comparisons = hiv_fig_comparisons, method = "wilcox.test",
                     label = "p.format", size = 8 / .pt) +
  facet_wrap(~ sequence_type, scales = "free_y") +
  scale_fill_manual(values = hiv_fig_palette) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "", y = "AA reconstruction error") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 10),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none",
    axis.text = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 9)
  )

hiv_fig_acc_plots <- hiv_fig_acc_nt / hiv_fig_acc_aa

pdf(file.path(hiv_fig_fig_path, "hiv_sims.pdf"), width = 7.5, height = 7.5)
print(hiv_fig_acc_plots)
dev.off()

compareSearchSpace(FALSE, nproc)
