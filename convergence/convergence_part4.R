library(dplyr)
library(ggplot2)
library(patchwork)

across_all <- readRDS("across_clone_shared_mutations_kim.rds")
single_all <- readRDS("across_clone_single_mutations_kim.rds")
kd_values  <- readxl::read_excel("2022-12-05_ed_table_6.xlsx")

region_levels = c("fwr1","cdr1","fwr2","cdr2","fwr3","cdr3","fwr4")

mut_all = bind_rows(
  mutate(across_all, mut_type = "Convergent"),
  mutate(single_all, mut_type = "Donor-specific")) %>%
  mutate(chain = ifelse(locus == "IGH", "Heavy chain", "Light chain"),
         mut_type = factor(mut_type, levels = c("Convergent","Donor-specific")),
         region = factor(region, levels = region_levels))

region_cols = c(fwr1="#E69F00", cdr1="#56B4E9", fwr2="#009E73", cdr2="#F0E442",
                fwr3="#0072B2", cdr3="#D55E00", fwr4="#CC79A7")

# ------------------------------------------------------------------------------
# --- convergent vs donor-specific ---------------------------------------------
# ------------------------------------------------------------------------------
mir = mut_all %>% count(mut_type, chain, position, region) %>%
  group_by(mut_type, chain) %>% mutate(share = n/sum(n)) %>% ungroup() %>%
  mutate(y = ifelse(mut_type == "Convergent", share, -share))
lab_y = max(mir$share)*0.92
mir_lab = count(mut_all, mut_type, chain, name = "n") %>%
  mutate(x = 2, y = ifelse(mut_type == "Convergent", lab_y, -lab_y),
         lab = paste0(mut_type, " (n = ", scales::comma(n), ")"))

p_mirror = ggplot(mir, aes(x = position, y = y, fill = region)) +
  geom_col(width = 1) +
  geom_hline(yintercept = 0, linewidth = .3, colour = "grey30") +
  geom_text(data = mir_lab, inherit.aes = FALSE, aes(x = x, y = y, label = lab),
            hjust = 0, size = 2.8, colour = "grey25") +
  facet_wrap(~ chain, scales = "free_x") +
  scale_fill_manual(values = region_cols, name = NULL, labels = toupper) +
  scale_y_continuous(labels = function(v) scales::percent(abs(v), accuracy = 1)) +
  labs(x = "IMGT codon position", y = "Share of that group's mutations") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        strip.background = element_rect(fill = "grey92", colour = "grey20")) +
  guides(fill = guide_legend(nrow = 1))

# ------------------------------------------------------------------------------
# --- Kd vs mutation load ------------------------------------------------------
# ------------------------------------------------------------------------------
class_cols = c("Convergent" = "#004488", "Donor-specific" = "#DDAA33")
class_shape = c("Convergent" = 22, "Donor-specific" = 21)

mabMuts = function(tab, chain_name){
  idc = if(chain_name == "Heavy chain") "h_id" else "l_id"
  lk  = if(chain_name == "Heavy chain") "IGH" else c("IGK","IGL")
  tt = filter(tab, locus %in% lk, !is.na(mab_sequence))
  sp = strsplit(tt$mab_sequence, ",")
  bind_rows(lapply(seq_len(nrow(kd_values)), function(i){
    kdr = kd_values[i,]
    if(is.na(kdr$K_D_nM)) return(NULL)
    mi = which(sapply(sp, function(x) any(x == kdr[[idc]])))
    if(length(mi) == 0) return(NULL)
    tibble(sequence_id = kdr[[idc]], mab_id = kdr$expressed_id,
           kd = kdr$K_D_nM, auc = kdr$auc, chain = chain_name,
           muts = length(mi),
           cdr_muts = sum(grepl("cdr", tt$region[mi])),
           fwr_muts = sum(grepl("fwr", tt$region[mi])),
           cluster = unique(tt$convergent_clone_id[mi])[1])
  }))
}

kd_tab = bind_rows(
  mabMuts(across_all, "Heavy chain") %>% mutate(mut_class = "Convergent"),
  mabMuts(across_all, "Light chain") %>% mutate(mut_class = "Convergent"),
  mabMuts(single_all, "Heavy chain") %>% mutate(mut_class = "Donor-specific"),
  mabMuts(single_all, "Light chain") %>% mutate(mut_class = "Donor-specific")) %>%
  mutate(mut_class = factor(mut_class, levels = c("Convergent","Donor-specific")),
         chain = factor(chain, levels = c("Heavy chain","Light chain")))

kd_norm = kd_tab %>% group_by(mut_class, chain, cluster) %>% filter(n() >= 2) %>%
  mutate(mut_diff = muts/mean(muts), kdFC = kd/mean(kd)) %>% ungroup() %>%
  group_by(mut_class, chain) %>%
  mutate(fit_muts = n_distinct(muts) >= 2,
         fit_diff = n_distinct(mut_diff) >= 2) %>% ungroup()

kdPlot = function(df, xv, yv, fitv, xlab, ylab, hline = NA, vline = NA,
                  lab_at = "top", fill_cluster = TRUE, facet = NULL,
                  lab_group = c("mut_class", "chain"), lab_size = 2.8, ylim = NULL,
                  fill_ncol = 1, fill_values = NULL, lab_step = 0.065, lab_wrap = FALSE){
  df = rename(df, x = all_of(xv), y = all_of(yv), fit_ok = all_of(fitv))
  fitted = filter(df, fit_ok)
  panel_group = setdiff(lab_group, "mut_class")
  labs_df = if(nrow(fitted) == 0){
    df[0, lab_group] %>% mutate(lab = character(0), i = integer(0),
                                nlab = integer(0))
  } else {
    fitted %>% group_by(across(all_of(lab_group))) %>%
      summarise(lab = {fit = lm(y ~ x, data = pick(everything()))
      paste0(as.character(mut_class[1]),
             # narrow panels need the class on its own line
             if(lab_wrap) ":\nslope = " else ": slope = ",
             signif(coef(fit)[2], 2), ", p = ",
             signif(summary(fit)$coefficients[2,4], 2))}, .groups = "drop") %>%
      group_by(across(all_of(panel_group))) %>%
      mutate(i = row_number(), nlab = n()) %>% ungroup()
  }
  yr = if(is.null(ylim)) range(df$y, na.rm = TRUE) else ylim
  step = lab_step*diff(yr)
  labs_df = if(is.numeric(lab_at)){
    mutate(labs_df, ly = lab_at - step*(i-1), vj = 1)
  } else if(identical(lab_at, "split")){
    mutate(labs_df, ly = ifelse(mut_class == "Convergent", Inf, -Inf),
           vj = ifelse(mut_class == "Convergent", 1.4, -0.5))
  } else if(identical(lab_at, "bottom")){
    mutate(labs_df, ly = yr[1] + step*(nlab - i + 1.1), vj = 0)
  } else {
    mutate(labs_df, ly = Inf, vj = 1.4 + 1.3*(i-1))
  }
  present = levels(droplevels(factor(df$mut_class)))
  pt_layer = if(fill_cluster){
    geom_point(aes(fill = cluster, shape = mut_class), colour = "grey25",
               size = 2.6, stroke = .4, alpha = .95)
  } else {
    geom_point(aes(fill = mut_class, shape = mut_class), colour = "grey25",
               size = 2.6, stroke = .4, alpha = .95)
  }
  fill_scale = if(!fill_cluster){
    scale_fill_manual(values = class_cols, name = NULL)
  } else if(is.null(fill_values)){
    scale_fill_brewer(palette = "Paired", name = "convergent\ncluster")
  } else {
    scale_fill_manual(values = fill_values, limits = names(fill_values),
                      name = "convergent\ncluster", drop = FALSE)
  }
  fill_guide = if(fill_cluster){
    guide_legend(order = 2, ncol = fill_ncol,
                 override.aes = list(shape = 21, colour = "grey25"))
  } else "none"
  g = ggplot(df, aes(x = x, y = y))
  if(!is.na(hline)) g = g + geom_hline(yintercept = hline, linetype = "dotted",
                                       colour = "grey55")
  if(!is.na(vline)) g = g + geom_vline(xintercept = vline, linetype = "dotted",
                                       colour = "grey55")
  g +
    geom_smooth(data = ~ filter(.x, fit_ok, mut_class == "Convergent"),
                aes(colour = mut_class), fill = class_cols[["Convergent"]],
                method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
                alpha = .15, linewidth = .7) +
    geom_smooth(data = ~ filter(.x, fit_ok, mut_class == "Donor-specific"),
                aes(colour = mut_class), fill = class_cols[["Donor-specific"]],
                method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
                alpha = .15, linewidth = .7) +
    pt_layer +
    geom_text(data = labs_df, inherit.aes = FALSE,
              aes(x = -Inf, y = ly, label = lab, vjust = vj),
              colour = "black", hjust = -0.08, size = lab_size, show.legend = FALSE) +
    (if(is.null(facet)) facet_wrap(~ chain, scales = "free_x") else facet) +
    fill_scale +
    scale_shape_manual(values = class_shape, name = NULL) +
    scale_colour_manual(values = class_cols, name = NULL) +
    guides(colour = "none",
           shape = guide_legend(order = 1,
                                override.aes = list(fill = unname(class_cols[present]), colour = "grey25",
                                                    size = 2.8)),
           fill = fill_guide) +
    (if(is.null(ylim)) NULL else coord_cartesian(ylim = ylim)) +
    labs(x = xlab, y = ylab) + theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "right",
          legend.key.size = unit(.42, "cm"), legend.title = element_text(size = 8),
          strip.background = element_rect(fill = "grey92", colour = "grey20"))
}

mabMutsRegion = function(tab, chain_name){
  idc = if(chain_name == "Heavy chain") "h_id" else "l_id"
  lk  = if(chain_name == "Heavy chain") "IGH" else c("IGK","IGL")
  tt = filter(tab, locus %in% lk, !is.na(mab_sequence))
  sp = strsplit(tt$mab_sequence, ",")
  bind_rows(lapply(seq_len(nrow(kd_values)), function(i){
    kdr = kd_values[i,]
    if(is.na(kdr$K_D_nM)) return(NULL)
    mi = which(sapply(sp, function(x) any(x == kdr[[idc]])))
    if(length(mi) == 0) return(NULL)
    cnt = table(factor(tt$region[mi], levels = region_levels))
    tibble(mab_id = kdr$expressed_id, sequence_id = kdr[[idc]],
           kd = kdr$K_D_nM, chain = chain_name,
           cluster = unique(tt$convergent_clone_id[mi])[1],
           region = region_levels, muts = as.integer(cnt))
  }))
}

kd_region = bind_rows(
  mabMutsRegion(across_all, "Heavy chain") %>% mutate(mut_class = "Convergent"),
  mabMutsRegion(across_all, "Light chain") %>% mutate(mut_class = "Convergent"),
  mabMutsRegion(single_all, "Heavy chain") %>% mutate(mut_class = "Donor-specific"),
  mabMutsRegion(single_all, "Light chain") %>% mutate(mut_class = "Donor-specific")) %>%
  mutate(mut_class = factor(mut_class, levels = c("Convergent","Donor-specific")),
         chain = factor(chain, levels = c("Heavy chain","Light chain")),
         region = factor(region, levels = region_levels))

kd_region_norm = kd_region %>% group_by(mut_class, chain, cluster) %>%
  filter(n_distinct(mab_id) >= 2) %>% mutate(kdFC = kd/mean(kd)) %>%
  group_by(mut_class, chain, cluster, region) %>%
  filter(mean(muts) > 0) %>% mutate(region_diff = muts/mean(muts)) %>%
  group_by(mut_class, chain, region) %>%
  mutate(fit_region = n_distinct(region_diff) >= 2) %>% ungroup()

reg_dat = kd_region_norm %>% mutate(yv = log2(kdFC),
                                    region = factor(toupper(as.character(region)),
                                                    levels = toupper(region_levels)))

p_kd_region = kdPlot(reg_dat, "region_diff", "yv", "fit_region",
                     "region mutations / mean(region mutations)",
                     expression(log[2](K[d]/mean(K[d]))), hline = 0, vline = 1, lab_at = "split",
                     facet = facet_grid(region ~ chain), fill_cluster = FALSE,
                     lab_group = c("mut_class", "chain", "region"), lab_size = 2.8,
                     lab_wrap = TRUE) +
  theme(aspect.ratio = 0.72, legend.position = "bottom")

pdf("kd_by_region.pdf", width = 4.6, height = 8.75)
print(p_kd_region)
dev.off()

# ------------------------------------------------------------------------------
# --- combined figure: A mirror, B raw Kd, C normalised Kd ---------------------
# ------------------------------------------------------------------------------
p_kd_raw_b = kdPlot(mutate(kd_norm, yv = log2(kd)), "muts", "yv", "fit_muts",
                    "Mutations from UCA", expression(log[2](K[d])), lab_at = 10,
                    fill_cluster = FALSE)
p_kd_norm_c = kdPlot(mutate(kd_norm, yv = log2(kdFC)), "mut_diff", "yv", "fit_diff",
                     "mutations / mean(mutations)", expression(log[2](K[d]/mean(K[d]))), hline = 0,
                     vline = 1, lab_at = "bottom", fill_cluster = FALSE)

fig_conv = (p_mirror + theme(legend.position = "right") +
              guides(fill = guide_legend(ncol = 1, title = "Regions"))) /
  p_kd_raw_b / p_kd_norm_c +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = "Helvetica", size = 10),
        legend.key.size = unit(.40, "cm"),
        legend.title = element_text(size = 8))

pdf("kd_vs_mutations_combined.pdf",
    width = 7.5, height = 8.75)
print(fig_conv)
dev.off()

