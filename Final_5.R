library(ggrepel)

#5a.
family_counts <- t(rowsum(t(counts), group = taxonomy$Family))
log_family <- log(family_counts + 0.5)
mean_log <- rowMeans(log_family)
clr <- log_family - mean_log

#5b.
clr_data <- alpha_data[rownames(clr), ]
identical(rownames(clr), rownames(clr_data))
da_result <- data.frame()
for (family in colnames(clr)) {
  clr_data$CLR <- clr[, family]
  model <- lm(CLR ~ diet + batch + log2depth, data = clr_data)
  result <- data.frame(Family = family,
                       Estimate = coef(model)["dietFiber"],
                       CI_low = confint(model)["dietFiber", 1],
                       CI_high = confint(model)["dietFiber", 2],
                       p_value = summary(model)$coefficients["dietFiber", 4])
  da_result <- rbind(da_result, result)}
rownames(da_result) <- NULL
da_result$q_value <- p.adjust(da_result$p_value, method = "BH")
da_result <- da_result %>% arrange(q_value)
significant_family <- da_result %>% filter(q_value < 0.05)
significant_family
da_table <- da_result %>% kbl(format = "html",
                              digits = 5,      
                              caption = "Family-level differential abundance analysis",
                              col.names = c("Family", "Estimate", "CI low", "CI high", "p-value", "q-value")) %>%
  kable_classic(html_font = "Times New Roman", full_width = F)
da_table

#5c.
da_result$significant <- da_result$q_value < 0.05

p8 <- ggplot(da_result, aes(x = Estimate,
                            y = -log10(q_value),                 
                            color = significant)) +
  geom_point(size = 2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = subset(da_result, significant), 
                  aes(label = Family),
                  seed = 2026,
                  max.overlaps = Inf,
                  show.legend = F) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red2")) +
  labs(title = "Family-level differential abundance",
       x = "Fiber coefficient",
       y = "-log10(q-value)",
       color = "Significant") +
  theme_classic()

best_family <- da_result$Family[which.min(da_result$q_value)]
da_result %>% filter(Family == best_family)
clr_data$best_CLR <- clr[, best_family]

p9 <- ggplot(clr_data,
             aes(x = diet, y = best_CLR)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = batch),
              size = 2,
              position = position_jitter(width = 0.15,
                                         height = 0,
                                         seed = 2026)) +
  labs(title = best_family,
       x = "Diet",
       y = "CLR abundance") +
  theme_classic()

fig5 <- plot_grid(p8, p9,
                  ncol = 2,  
                  labels = c("A", "B"))
fig5

best_beta <- da_result$Estimate[da_result$Family == best_family]
best_ratio <- exp(best_beta)
best_ratio

packages <- c("tidyverse", "ggplot2", "cowplot",
              "phyloseq", "microbiome", "vegan",
              "kableExtra", "phangorn", "DECIPHER",
              "ape", "Biostrings", "ggtree", "ggrepel")

sapply(packages, packageVersion)
