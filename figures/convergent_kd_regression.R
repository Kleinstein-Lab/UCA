library(dplyr)
library(ggplot2)

base_dir <- ".../.../convergence"
out_dir <- file.path(base_dir, "results")

kd_values <- readxl::read_excel(file.path(base_dir, "2022-12-05_ed_table_6.xlsx"))
kd_values <- filter(kd_values, !is.na(K_D_nM))

chain_levels <- c("Heavy Chain", "Light Chain")
region_levels <- c("FWR1", "CDR1", "FWR2", "CDR2", "FWR3", "CDR3", "FWR4")
term_labels <- c(convergent = "Convergent mutations",
                 donor_specific = "Donor-specific mutations")

# ------------------------------------------------------------------------------
# --- 7. per-seq average of per-mutation fold changes --------------------------
# ------------------------------------------------------------------------------
readKdComp <- function(path, class_label){
  k <- readRDS(path)
  tibble(
    convergent_clone_id = k$convergent_clone_id,
    chain = stringr::str_to_title(k$chain),
    region = toupper(k$region),
    site = k$site,
    mutation = k$mutation,
    uca_kd_mean = sapply(k$uca_kd, function(x) mean(as.numeric(x), na.rm = TRUE)),
    seq_id = k$mut_seq_ids,
    mutation_class = class_label)
}

kd_by_seq <- bind_rows(
  kd_values %>% select(expressed_id, seq_id = h_id, K_D_nM),
  kd_values %>% select(expressed_id, seq_id = l_id, K_D_nM))

mut_fold <- bind_rows(
  readKdComp(file.path(base_dir, "kd_comp.rds"), "convergent"),
  readKdComp(file.path(base_dir, "kd_comp_single.rds"), "donor_specific")) %>%
  filter(is.finite(uca_kd_mean)) %>%
  tidyr::unnest(seq_id) %>%
  mutate(seq_id = as.character(seq_id)) %>%
  inner_join(kd_by_seq, by = "seq_id", relationship = "many-to-many") %>%
  distinct(expressed_id, mutation_class, chain, region, site, mutation, .keep_all = TRUE) %>%
  mutate(log2_fold_impr = log2(uca_kd_mean / K_D_nM))

# region scopes are kept per chain (heavy FWR1 and light FWR1 are separate)
seqAverages <- function(df, scope_col){
  df %>%
    group_by(expressed_id, mutation_class, chain, scope = .data[[scope_col]]) %>%
    summarise(n_mutations = n(),
              mean_log2_fold_impr = mean(log2_fold_impr),
              .groups = "drop")
}

seq_avg <- bind_rows(seqAverages(mut_fold, "chain"), seqAverages(mut_fold, "region")) %>%
  mutate(chain = factor(chain, levels = chain_levels),
         scope = factor(scope, levels = c(chain_levels, region_levels)))

fitSeqAvg <- function(df){
  res <- bind_rows(lapply(c("convergent", "donor_specific"), function(cl){
    d <- df[df$mutation_class == cl, ]
    if(nrow(d) < 3 || n_distinct(d$n_mutations) < 2) return(NULL)
    co <- summary(lm(mean_log2_fold_impr ~ n_mutations, data = d))$coefficients
    tibble(term = cl,
           estimate = co["n_mutations", "Estimate"],
           std_error = co["n_mutations", "Std. Error"],
           p_value = co["n_mutations", "Pr(>|t|)"],
           n_mabs = nrow(d))
  }))
  if(nrow(res) == 0) return(tibble())
  res$diff_p_value <- NA_real_
  if(nrow(res) == 2){
    co <- summary(lm(mean_log2_fold_impr ~ n_mutations * mutation_class, data = df))$coefficients
    res$diff_p_value <- co["n_mutations:mutation_classdonor_specific", "Pr(>|t|)"]
  }
  res
}

seq_avg_res <- seq_avg %>%
  group_by(chain, scope) %>%
  group_modify(~ fitSeqAvg(.x)) %>%
  ungroup() %>%
  arrange(scope %in% region_levels, chain, scope, term) %>%
  mutate(panel = ifelse(scope %in% chain_levels, as.character(scope),
                        paste(sub(" Chain", "", chain), scope)),
         panel = factor(panel, levels = unique(panel)))

class_colours <- setNames(c("#0080C6", "#FFC20E"), term_labels)

seq_avg_plot <- seq_avg %>%
  group_by(chain, scope, mutation_class) %>%
  mutate(fit_ok = n() >= 3 & n_distinct(n_mutations) >= 2) %>%
  ungroup() %>%
  mutate(mutation_class = factor(term_labels[mutation_class], levels = term_labels))

default_label_names <- c(convergent = "Convergent", donor_specific = "Donor-specific")

plotSeqAvg <- function(scopes, show_ci = FALSE, chains = chain_levels,
                       label_pos = "topleft", label_lines = 1,
                       label_names = default_label_names, split_bottom = "right"){
  slope_labels <- seq_avg_res %>%
    filter(scope %in% scopes, chain %in% chains) %>%
    mutate(p_txt = ifelse(p_value < 0.01, "< 0.01", paste("=", sprintf("%.2f", p_value))),
           stat_txt = paste0('slope = ', sprintf("%.2f", estimate), ', p ', p_txt),
           name_txt = label_names[term])
  if(label_lines == 1){
    slope_labels <- slope_labels %>%
      mutate(label = paste0('"', name_txt, ' ', stat_txt, '"'))
  } else{
    slope_labels <- bind_rows(
      slope_labels %>% mutate(line = 1, label = paste0('"', name_txt, '"')),
      slope_labels %>% mutate(line = 2, label = paste0('"', stat_txt, '"'))) %>%
      arrange(chain, scope, term, line)
  }
  bottom_corner <- if(label_pos == "split") paste0("bottom", split_bottom) else "bottomright"
  slope_labels <- slope_labels %>%
    mutate(corner = case_when(label_pos == "topleft" ~ "topleft",
                              label_pos == "bottomright" ~ "bottomright",
                              term == "convergent" ~ "topleft",
                              TRUE ~ bottom_corner),
           is_bottom = startsWith(corner, "bottom"),
           is_right = endsWith(corner, "right")) %>%
    group_by(chain, scope, corner) %>%
    mutate(offset = 1.05 * (row_number() - 1) + 0.3 * (dense_rank(term) - 1),
           vjust = ifelse(is_bottom, -0.4 - (max(offset) - offset), 1.4 + offset)) %>%
    ungroup() %>%
    mutate(x = ifelse(is_right, Inf, -Inf),
           y = ifelse(is_bottom, -Inf, Inf),
           hjust = ifelse(is_right, 1.05, -0.05))

  if(all(scopes %in% chain_levels)){
    facets <- facet_wrap(~ scope, scales = "free_x")
  } else if(length(chains) == 1){
    facets <- facet_wrap(~ scope, scales = "free_x", nrow = 2)
  } else{
    facets <- facet_grid(scope ~ chain, scales = "free_x")
  }

  ggplot(filter(seq_avg_plot, scope %in% scopes, chain %in% chains),
         aes(x = n_mutations, y = mean_log2_fold_impr, colour = mutation_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(size = 2, alpha = 0.8,
               position = position_jitter(width = 0.1, height = 0, seed = 1)) +
    geom_smooth(data = ~ filter(.x, fit_ok),
                aes(fill = mutation_class), method = "lm", formula = y ~ x,
                se = show_ci, level = 0.95, alpha = 0.2, linewidth = 0.8,
                key_glyph = "path") +
    geom_text(data = slope_labels,
              aes(x = x, y = y, label = label, vjust = vjust, hjust = hjust),
              size = 8 / .pt, parse = TRUE, colour = "black", inherit.aes = FALSE) +
    scale_colour_manual(values = class_colours) +
    scale_fill_manual(values = class_colours, guide = "none") +
    # whole-number ticks only (mutation counts)
    scale_x_continuous(breaks = function(l){
      b <- unique(round(pretty(l)))
      b[b >= l[1] & b <= l[2]]
    }) +
    facets +
    labs(x = "Number of mutations from UCA",
         y = "Mean log2 fold change vs UCA",
         colour = NULL) +
    theme_bw(base_size = 13) +
    theme(axis.text = element_text(colour = "black")) +
    theme(plot.title = element_text(hjust = 0.5, size = 12),
          axis.title.y = element_text(size = 10),
          plot.caption = element_text(size = 8),
          legend.position = "top")
}

p_seq_chain <- plotSeqAvg(chain_levels, show_ci = TRUE)
p_seq_region <- plotSeqAvg(region_levels, show_ci = TRUE)

seq_coef_df <- seq_avg_res %>%
  mutate(term = factor(term_labels[term], levels = term_labels))

dodge_offset <- 0.125
y_span <- diff(range(c(seq_coef_df$estimate - 1.96 * seq_coef_df$std_error,
                       seq_coef_df$estimate + 1.96 * seq_coef_df$std_error)))

seq_diff_labels <- seq_coef_df %>%
  filter(!is.na(diff_p_value)) %>%
  group_by(panel) %>%
  summarise(diff_p_value = first(diff_p_value),
            y = max(estimate + 1.96 * std_error) + 0.05 * y_span, .groups = "drop") %>%
  mutate(x = as.numeric(panel),
         x_start = x - dodge_offset,
         x_end = x + dodge_offset,
         tip = y - 0.025 * y_span,
         label_y = y + 0.02 * y_span,
         label = paste0("p = ", signif(diff_p_value, 2)))

p_seq_coef <- ggplot(seq_coef_df, aes(x = panel, y = estimate, colour = term)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = estimate - 1.96 * std_error,
                      ymax = estimate + 1.96 * std_error),
                  position = position_dodge(width = 0.5)) +
  geom_segment(data = seq_diff_labels,
               aes(x = x_start, xend = x_end, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = seq_diff_labels,
               aes(x = x_start, xend = x_start, y = y, yend = tip),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = seq_diff_labels,
               aes(x = x_end, xend = x_end, y = y, yend = tip),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = seq_diff_labels, aes(x = x, y = label_y, label = label),
            inherit.aes = FALSE, size = 3, vjust = 0) +
  scale_colour_manual(values = class_colours) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL, y = "Slope (log2 fold change per mutation)", colour = NULL) +
  theme_bw(base_size = 13) +
  theme(axis.text = element_text(colour = "black")) +
  theme(plot.title = element_text(hjust = 0.5, size = 12),
        axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")

fig1_width <- 6
fig1_height <- 8
fig1_heights <- c(1, 4)
fig1_top_margin <- 15 

p_seq_region_br <- plotSeqAvg(region_levels, show_ci = TRUE, label_pos = "bottomright")

p_seq_region_coef <- patchwork::wrap_plots(
  p_seq_coef + guides(colour = "none") +
    labs(y = "Slope"),
  p_seq_region_br,
  ncol = 1, heights = fig1_heights, guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A",
                             theme = theme(plot.margin = margin(fig1_top_margin, 0, 0, 0))) &
  theme(legend.position = "top",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(2, 5.5, 2, 5.5),
        axis.title = element_text(size = 10),
        plot.tag = element_text(family = "Helvetica", size = 10, hjust = 0, vjust = 1),
        plot.tag.position = c(0, 1))

pdf(file.path(out_dir, "convergent_kd_seq_avg_region_coef.pdf"),
    width = fig1_width, height = fig1_height)
print(p_seq_region_coef)
dev.off()

combined_label_lines <- 2
combined_label_names <- default_label_names
combined_label_pos <- "split"  
combined_split_bottom <- "right"
combined_width <- 5
combined_height <- 7.1
combined_heights <- c(2.5, 4.25)
combined_square <- TRUE
combined_regions <- c("FWR1", "CDR1", "FWR2", "CDR2", "FWR3", "CDR3")

p_seq_chain_comb <- plotSeqAvg(chain_levels, show_ci = TRUE,
                               label_lines = combined_label_lines,
                               label_names = combined_label_names,
                               label_pos = combined_label_pos,
                               split_bottom = combined_split_bottom)
p_seq_region_heavy <- plotSeqAvg(combined_regions, show_ci = TRUE, chains = "Heavy Chain",
                                 label_lines = combined_label_lines,
                                 label_names = combined_label_names,
                                 label_pos = combined_label_pos,
                                 split_bottom = combined_split_bottom)

p_seq_combined <- patchwork::wrap_plots(p_seq_chain_comb, p_seq_region_heavy,
                                        ncol = 1,
                                        heights = combined_heights,
                                        guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(legend.position = "top",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(2, 5.5, 2, 5.5),
        aspect.ratio = if(combined_square) 1 else NULL,
        axis.title.x = element_text(size = 10),
        plot.tag = element_text(family = "Helvetica", size = 10, hjust = 0, vjust = 1),
        plot.tag.position = c(0, 1))

pdf(file.path(out_dir, "convergent_kd_seq_avg_combined.pdf"),
    width = combined_width, height = combined_height)
print(p_seq_combined)
dev.off()

saveRDS(list(mutations = mut_fold, per_mab = seq_avg, regression = seq_avg_res),
        file.path(base_dir, "convergent_kd_seq_avg.rds"))
write.csv(seq_avg_res, file.path(base_dir, "convergent_kd_seq_avg.csv"), row.names = FALSE)
