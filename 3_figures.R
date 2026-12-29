# make figures for k at 5
# run:
#   Rscript 3_figures.R
#
# writes to output/:
#   figure_genie_lung : A) treatment timelines, B) UMAP, C) survival of long (c2) vs short (c4) targeted
#   km_c2_c4         : survival of c2 vs c4 in mectx's own style, with the number of patients at risk

suppressPackageStartupMessages({
  library(mectx)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(survival)
})

results <- readRDS("output/mectx_results.rds")
norm <- results$norm
res  <- results$res
clusters <- res$cluster_results$Cluster_k5

names5  <- c("Investigational", "Long targeted", "Long chemo", "Short targeted", "Short chemo")
colors <- c("#6E6E6E", "#1F4E8C", "#9C5B1E", "#8FB3DE", "#E3A43B")
sizes   <- as.vector(table(clusters))
if (!identical(sizes, c(133L, 112L, 126L, 126L, 742L))) #comparing my test against any new tests, the L just means its a whole number for that cluster
  warning("cluster sizes differ from the default run, so the cluster names may be wrong")
labels <- paste0("c", 1:5, " ", names5, " (n=", sizes, ")")
names(colors) <- labels

save_plot <- function(plot, name, width, height) {
  ggsave(paste0("output/", name, ".png"), plot, width = width, height = height, dpi = 300)
  ggsave(paste0("output/", name, ".pdf"), plot, width = width, height = height)
}

# treatment timelines 
panel_a <- plot_timeline_for_k("Cluster_k5", res$cluster_results, tx_intervals(norm), horizon_years = 5, ncols = 5,
                               base_size = 11, title_size = 13, axis_title_size = 11, axis_text_size = 9,
                               legend_title_size = 10, legend_text_size = 9) +
  labs(title = NULL) +
  guides(colour = guide_legend(nrow = 1, title = "Treatment type", override.aes = list(linewidth = 2))) +
  theme(legend.position = "bottom")
# use our cluster names as the panel titles
number <- as.integer(sub("^c([0-9]+).*", "\\1", panel_a$data$cluster_lab))
panel_a$data$cluster_lab <- factor(labels[number], levels = labels)

# UMAP 
umap <- res$umap_df %>%
  left_join(data.frame(sample = res$cluster_results$sample, cluster = factor(labels[clusters], labels)), by = "sample")
panel_b <- ggplot(umap, aes(UMAP1, UMAP2, colour = cluster)) +
  geom_point(size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = colors, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_bw(base_size = 11)

# survival, long vs short targeted 
surv <- res$Cluster_surv %>%
  filter(Cluster_k5 %in% c(2, 4)) %>%
  mutate(group = factor(labels[Cluster_k5], levels = labels[c(4, 2)]))   # short is the reference group
fit     <- survfit(Surv(diagsurvtime, status) ~ group, data = surv)
medians <- summary(fit)$table[, "median"]
hr      <- summary(coxph(Surv(diagsurvtime, status) ~ group, data = surv))$conf.int
p_value <- pchisq(survdiff(Surv(diagsurvtime, status) ~ group, data = surv)$chisq, 1, lower.tail = FALSE)
stats <- sprintf("Median OS %.1f vs %.1f y\nHR %.2f (95%% CI %.2f-%.2f), log-rank p = %.1e",
                 medians[2], medians[1], hr[1], hr[3], hr[4], p_value)

curves <- data.frame(group = rep(levels(surv$group), fit$strata),
                     time = fit$time, surv = fit$surv, lower = fit$lower, upper = fit$upper)
curves <- rbind(data.frame(group = levels(surv$group), time = 0, surv = 1, lower = 1, upper = 1), curves)
# repeat each value until the next time point, to make curvey
band <- curves %>%
  group_by(group) %>%
  reframe(time  = c(time, lead(time)[-n()]), lower = c(lower, lower[-n()]), upper = c(upper, upper[-n()])) %>%
  arrange(group, time, desc(lower)) %>%
  filter(!is.na(lower), !is.na(upper))

panel_c <- ggplot(curves, aes(time, surv, colour = group)) +
  geom_ribbon(data = band, aes(time, ymin = lower, ymax = upper, fill = group), inherit.aes = FALSE, alpha = 0.15) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = colors[c(2, 4)], name = NULL) +
  scale_fill_manual(values = colors[c(2, 4)], name = NULL) +
  coord_cartesian(xlim = c(0, 8), ylim = c(0, 1)) +
  scale_x_continuous(breaks = 0:8) +
  labs(x = "Years since diagnosis", y = "Overall survival") +
  annotate("text", x = 0.2, y = 0.12, hjust = 0, size = 3.4, label = stats) +
  theme_bw(base_size = 11) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "grey80"))

figure <- panel_a / (panel_b | panel_c) +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "A", title = "MEC-TX on the AACR GENIE BPC NSCLC cohort (n = 1,239; k = 5)",
                  theme = theme(plot.title = element_text(size = 14, face = "bold")))
save_plot(figure, "figure_genie_lung", 16, 11.5)

#  survival of c2 vs c4 in mectx style
surv$Cluster <- factor(paste0("C", surv$Cluster_k5))
km <- km_panel_from_df(surv, group_col = "Cluster", title = "Clusters C2 (long targeted) vs C4 (short targeted), k = 5",
                       horizon_years = 5, risk_table = TRUE, risk_times = 0:5, group_colours = c(C2 = "#F28E2B", C4 = "#76B7B2")) &
  theme(panel.grid = element_blank(), axis.line = element_line(colour = "black"), legend.title = element_blank())
save_plot(km, "km_c2_c4", 9.5, 6.5)

cat("long (c2) vs short (c4) targeted:\n", stats, "\n", sep = "")
