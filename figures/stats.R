library(dowser)
library(dplyr)
library(alakazam)

getTrueGerm <- function(data, sim_type, sim_num = NULL, nproc=1, ns = FALSE){
  valid_times <- seq(100, 400, by = 50)
  if(sim_type == "simble"){
    data$time <- as.numeric(data$sample_time)
    data <- filter(data, time %in% valid_times)
    if(!ns){
      naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/simble/normal/all_samples_airr.tsv"))
    } else{
      naive_data <- suppressWarnings(airr::read_rearrangement(".../.../final_uca_sims/simble/ns/all_samples_airr.tsv"))
    }
    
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

# this is to get 250 results 
sub <- full_results %>%
  filter(time == 250) %>%
  mutate(method = case_when(
    method %in% c("linearham_heavy", "linearham_light") ~ paste0(method, "_", iterations),
    TRUE ~ method
  ))

sub %>%
  group_by(data_set, method) %>%
  summarise(mean_ham = mean(uca_full_ham), .groups = "drop")


# this is to make the generations by mutation frequency table
bcr_phylo <- airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/normal/igblasted_data_cg.tsv")
simble <- airr::read_rearrangement(".../.../final_uca_sims/simble/normal/clones/normal_cg_igblast.tsv")
simble_l <- simble[simble$locus != "IGH",]
simble <- simble[simble$locus == "IGH",]

bcr_phylo <- getTrueGerm(data = bcr_phylo, sim_type = "bcr_phylo", nproc = nproc)
simble <- getTrueGerm(data = simble, sim_type = "simble", sim_num = sim_type, nproc = nproc)
simble_l <- getTrueGerm(data = simble_l, sim_type = "simble", sim_num = sim_type, nproc = nproc)

bcr_sub <- bcr_phylo %>%
  mutate(dataset = "bcr_phylo",
         time = as.numeric(time)) %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

simble_sub <- simble %>%
  mutate(dataset = "simble") %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

simble_l_sub <- simble_l %>%
  mutate(dataset = "simble_l") %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

combined <- bind_rows(bcr_sub, simble_sub, simble_l_sub)

mu_table <- combined %>%
  group_by(dataset, time, clone_id) %>%
  summarise(clone_mean_mu_freq = mean(mu_freq), .groups = "drop") %>%
  group_by(dataset, time) %>%
  summarise(mean_of_clone_means = round(mean(clone_mean_mu_freq), 3), .groups = "drop")
View(mu_table)

# vrc01 results 
hiv_fig_results <- readRDS(".../.../hiv_sim_acc.rds")

hiv_fig_results %>%
  group_by(method_name) %>%
  summarise(mean_ham = mean(uca_full_ham))

# bcr-phylo result by time 
sub_bcr_phylo <- full_results %>%
  filter(method == "dowser_H")

sub_bcr_phylo %>%
  group_by(method, time) %>%
  summarise(mean_ham = mean(uca_full_ham), .groups = "drop")

# is it linear? 
mu_freq <- c(4.8, 6, 7, 7.9, 8.7, 9.2, 10, 30)
ham <- c(0.785, 1.14, 1.82, 1.91, 2.28, 2.26, 2.39, 13.5)

df <- data.frame(mu_freq, ham)

# Linear fit
lin <- lm(ham ~ mu_freq, data = df)
summary(lin)

# residuals — look for systematic pattern, not just random scatter
data.frame(mu_freq = df$mu_freq, ham = df$ham,
           fitted = round(fitted(lin), 3),
           resid = round(resid(lin), 3))

# Quadratic fit for comparison
quad <- lm(ham ~ mu_freq + I(mu_freq^2), data = df)
summary(quad)

# formal test: does the quadratic term significantly improve fit?
anova(lin, quad)

# predicted values at the edges
predict(lin, newdata = data.frame(mu_freq = c(4, 30)))

# check fit within the dense low range only (excluding the lone 30% point)
lin_sub <- lm(ham ~ mu_freq, data = subset(df, mu_freq < 30))
summary(lin_sub)

# p-values for downsampling
# helpers + loaders copied from paper_benchmarking.R so this section runs on its own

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

testSubsampleSizes <- function(dataset = "simble", resolved = FALSE, search = "codon", nproc = 1,
                               accuracy_col = "uca_junction_ham", full_size = 50){
  ss_methods <- c("lm", "ratio", "random")
  all_res <- do.call(rbind, lapply(ss_methods, function(m){
    res <- allSubsampleResults(dataset = dataset,
                               search = search,
                               resolved = resolved,
                               chain = "H",
                               ss_method = m,
                               nproc = nproc)
    if(!is.data.frame(res)){
      stop("allSubsampleResults failed for ", dataset, " / ", m, ": check warnings()")
    }
    res$ss_method <- m
    res
  }))
  
  all_res$time <- as.numeric(all_res$time)
  all_res <- filter(all_res, time > 50)
  all_res$sample_size <- as.numeric(all_res$method)
  all_res$ss_method <- factor(all_res$ss_method, levels = ss_methods)
  
  # Paired Wilcoxon signed-rank test: each clone's error at size s vs the same clone at full_size,
  # within each ss_method. diff = error at s - error at full_size (positive = subsample is worse)
  full_df <- all_res %>%
    filter(sample_size == full_size) %>%
    select(ss_method, clone_id, full_err = all_of(accuracy_col))
  
  paired_df <- all_res %>%
    filter(sample_size != full_size) %>%
    select(ss_method, clone_id, time, sample_size, sub_err = all_of(accuracy_col)) %>%
    inner_join(full_df, by = c("ss_method", "clone_id")) %>%
    mutate(diff = sub_err - full_err)
  
  size_vs_full <- paired_df %>%
    group_by(ss_method, sample_size) %>%
    summarize(n_pairs = sum(!is.na(diff)),
              mean_sub = mean(sub_err, na.rm = TRUE),
              mean_full = mean(full_err, na.rm = TRUE),
              mean_diff = mean(diff, na.rm = TRUE),
              n_worse = sum(diff > 0, na.rm = TRUE),
              n_better = sum(diff < 0, na.rm = TRUE),
              p_value = tryCatch(wilcox.test(sub_err, full_err, paired = TRUE, exact = FALSE)$p.value,
                                 error = function(e) NA_real_),
              .groups = "drop") %>%
    arrange(ss_method, sample_size)
  
  # Largest subsample size (per ss_method) that still differs significantly from the full clone
  size_threshold <- size_vs_full %>%
    group_by(ss_method) %>%
    summarize(largest_significant_size = max(sample_size[p_value < 0.05], default = NA),
              .groups = "drop")
  
  # display format: 3 decimals (0.228), or 3-decimal scientific when that would round to 0 (1.080e-19)
  size_vs_full <- size_vs_full %>%
    mutate(p_value = ifelse(is.na(p_value), NA_character_,
                            ifelse(p_value >= 0.0005, sprintf("%.3f", p_value),
                                   sprintf("%.3e", p_value))))
  
  invisible(list(all_res = all_res,
                 paired_df = paired_df,
                 size_vs_full = size_vs_full,
                 size_threshold = size_threshold))
}
simble_out <- testSubsampleSizes(dataset = "simble", nproc = 15)
bcr_phylo_out <- testSubsampleSizes(dataset = "bcr_phylo", nproc = 15)


# this is for the NS sims mu freq 
bcr_phylo_ns <- airr::read_rearrangement(".../.../final_uca_sims/bcr_phylo/ns/igblasted_data_cg.tsv")
simble_ns <- airr::read_rearrangement(".../.../final_uca_sims/simble/ns/clones/ns_cg_igblast.tsv")
simble_l_ns <- simble_ns[simble_ns$locus != "IGH",]
simble_ns <- simble_ns[simble_ns$locus == "IGH",]
simble_ns$time <- simble_ns$sample_time
simble_l_ns$time <- simble_l_ns$sample_time

bcr_phylo_ns <- getTrueGerm(data = bcr_phylo_ns, sim_type = "bcr_phylo", nproc = nproc)
simble_ns <- getTrueGerm(data = simble_ns, sim_type = "simble", sim_num = sim_type, nproc = nproc, ns = TRUE)
simble_l_ns <- getTrueGerm(data = simble_l_ns, sim_type = "simble", sim_num = sim_type, nproc = nproc, ns = TRUE)

bcr_sub_ns <- bcr_phylo_ns %>%
  mutate(dataset = "bcr_phylo",
         time = as.numeric(time)) %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

simble_sub_ns <- simble_ns %>%
  mutate(dataset = "simble") %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

simble_l_sub_ns <- simble_l_ns %>%
  mutate(dataset = "simble_l") %>%
  select(sequence_id, clone_id, time, mu_freq, dataset)

combined_ns <- bind_rows(bcr_sub_ns, simble_sub_ns, simble_l_sub_ns)

mu_table_ns <- combined_ns %>%
  group_by(dataset, time, clone_id) %>%
  summarise(clone_mean_mu_freq = mean(mu_freq), .groups = "drop") %>%
  group_by(dataset, time) %>%
  summarise(mean_of_clone_means = round(mean(clone_mean_mu_freq), 3), .groups = "drop")
View(mu_table_ns)
