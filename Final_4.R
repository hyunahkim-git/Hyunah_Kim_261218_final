#4a.
ps <- phyloseq(otu_table(as.matrix(counts), taxa_are_rows = F), 
               sample_data(metadata),
               tax_table(as.matrix(taxonomy)),
               phy_tree(tree_rooted))

nsamples(ps)
ntaxa(ps)
otu_table(ps)
?UniFrac

ps_rel <- ps %>%  transform_sample_counts(., function(x) {x / sum(x)})
bray <- phyloseq::distance(ps_rel, method = "bray")
weighted <- phyloseq::UniFrac(ps, weighted = T, normalized = T)
unweighted <- phyloseq::UniFrac(ps, weighted = F)

#4b.
pcoa_bray <- ordinate(ps_rel, "PCoA", bray)
pcoa_weighted <- ordinate(ps, "PCoA", weighted)
pcoa_unweighted <- ordinate(ps, "PCoA", unweighted)
sum(pcoa_bray$values$Eigenvalues < 0)
sum(pcoa_weighted$values$Eigenvalues < 0)
sum(pcoa_unweighted$values$Eigenvalues < 0)
eig_b <- pcoa_bray$values$Eigenvalues
sum(abs(eig_b[eig_b < 0])) / sum(abs(eig_b)) * 100
eig_w <- pcoa_weighted$values$Eigenvalues
sum(abs(eig_w[eig_w < 0])) / sum(abs(eig_w)) * 100
eig_uw <- pcoa_unweighted$values$Eigenvalues
sum(abs(eig_uw[eig_uw < 0])) / sum(abs(eig_uw)) * 100

pcoa_bray_cor <- pcoa(bray, correction = "lingoes")
pcoa_weighted_cor <- pcoa(weighted, correction = "lingoes")
pcoa_unweighted_cor <- pcoa(unweighted, correction = "lingoes")
sum(pcoa_bray_cor$values$Corr_eig < 0)
sum(pcoa_weighted_cor$values$Corr_eig < 0)
sum(pcoa_unweighted_cor$values$Corr_eig < 0)
pcoa_plot <- function(pcoa_result) {
  if (!is.null(pcoa_result$vectors.cor)) {
    pcoa_result$vectors <- pcoa_result$vectors.cor
    pcoa_result$values$Relative_eig <-
      pcoa_result$values$Rel_corr_eig
  }
    return(pcoa_result)
}
p5 <- plot_ordination(physeq = ps_rel, 
                      ordination = pcoa_plot(pcoa_bray_cor),
                      color = "diet",
                      shape = "batch") +
  geom_point(size = 3) +
  labs(title = "Bray-Curtis", 
       x = "PCoA 1 (20.0%)",
       y = "PCoA 2 (9.4%)") +
  coord_equal() +
  theme_classic()
p6 <- plot_ordination(physeq = ps,
                      ordination = pcoa_plot(pcoa_weighted_cor),
                      color = "diet", 
                      shape = "batch") +
  geom_point(size = 3) +
  labs(title = "Weighted UniFrac",
       x = "PCoA 1 (31.2%)",
       y = "PCoA 2 (8.1%)") +
  coord_equal() +
  theme_classic()
p7 <- plot_ordination(physeq = ps, 
                      ordination = pcoa_plot(pcoa_unweighted_cor),
                      color = "diet",
                      shape = "batch") +
  geom_point(size = 3) +
  labs(title = "Unweighted UniFrac",
       x = "PCoA 1 (9.1%)",
       y = "PCoA 2 (7.1%)") +
  coord_equal() +
  theme_classic()
fig4 <- plot_grid(p5, p6, p7,
                  ncol = 2,
                  labels = c("A", "B", "C"))
fig4

#4c.
meta_bray <- alpha_data[labels(bray), ]
meta_weighted <- alpha_data[labels(weighted), ]
meta_unweighted <- alpha_data[labels(unweighted), ]
identical(labels(bray), rownames(meta_bray))
identical(labels(weighted), rownames(meta_weighted))
identical(labels(unweighted), rownames(meta_unweighted))

set.seed(2026)
perm_bray <- vegan::adonis2(bray ~ batch + log2depth + diet,
                            data = meta_bray,
                            permutations = 999,
                            by = "terms",
                            strata = meta_bray$batch)
set.seed(2026)
perm_weighted <- vegan::adonis2(weighted ~ batch + log2depth + diet,
                            data = meta_weighted,
                            permutations = 999,
                            by = "terms",
                            strata = meta_weighted$batch)
set.seed(2026)
perm_unweighted <- vegan::adonis2(unweighted ~ batch + log2depth + diet,
                            data = meta_unweighted,
                            permutations = 999,
                            by = "terms",
                            strata = meta_unweighted$batch)

perm_result <- data.frame(Distance = c("Bray-Curtis",
                                       "Weighted UniFrac",
                                       "Unweighted UniFrac"),
                          pseudo_F = c(perm_bray["diet", "F"],
                                       perm_weighted["diet", "F"],               
                                       perm_unweighted["diet", "F"]),
                          R2 = c(perm_bray["diet", "R2"],
                                 perm_weighted["diet", "R2"],
                                 perm_unweighted["diet", "R2"]),
                          p_value = c(perm_bray["diet", "Pr(>F)"],
                                      perm_weighted["diet", "Pr(>F)"],
                                      perm_unweighted["diet", "Pr(>F)"]))
perm_table <- perm_result %>% kbl(format = "html",
                                  digits = 4,
                                  caption = "PERMANOVA results for diet",
                                  col.names = c("Distance", "Pseudo-F", "R²", "p-value")) %>%
  kable_classic(html_font = "Times New Roman", full_width = F)

perm_table

#4d.
dispersion <- vegan::betadisper(weighted, group = meta_weighted$diet, type = "median")

set.seed(2026)
disp_result <- vegan::permutest(dispersion, permutations = 999)
disp_result
tapply(dispersion$distances, meta_weighted$diet, mean)

#4e.
counts_original <- as.matrix(d$counts)
min_depth <- min(rowSums(counts_original))
set.seed(7048)
counts_rare <- vegan::rrarefy(counts_original, sample = min_depth)
range(rowSums(counts_rare))
dim(counts_rare)

ps_rare <- phyloseq(otu_table(counts_rare, taxa_are_rows = F),
                    sample_data(alpha_data),
                    tax_table(as.matrix(taxonomy)),
                    phy_tree(tree_rooted))
nsamples(ps_rare)
ntaxa(ps_rare)
setequal(taxa_names(ps_rare), colnames(counts_original))

unweighted_rare <- phyloseq::UniFrac(ps_rare, weighted = F)

meta_rare <- alpha_data[labels(unweighted_rare), ]
identical(labels(unweighted_rare), rownames(meta_rare))

set.seed(7048)
perm_rare <- vegan::adonis2(unweighted_rare ~ batch + log2depth + diet, 
                            data = meta_rare, 
                            permutations = 999,
                            by = "terms",
                            strata = meta_rare$batch)
rare_result <- data.frame(Distance = c("Original", "Rarefied"),
                          pseudo_F = c(perm_unweighted["diet", "F"],
                                       perm_rare["diet", "F"]),
                          R2 = c(perm_unweighted["diet", "R2"],
                                 perm_rare["diet", "R2"]),
                          p_value = c(perm_unweighted["diet", "Pr(>F)"],
                                      perm_rare["diet", "Pr(>F)"]))

rare_result

#4f.
example <- rbind(Sample1 = c(0.9, 0.1),
                 Sample2 = c(0.1, 0.9))
vegan::vegdist(example, method = "bray")

