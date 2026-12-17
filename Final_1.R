library(tidyverse)
library(ggplot2)
install.packages("cowplot")
library(cowplot)

#1a.
d <- readRDS("data/exam_data.rds")
dna <- Biostrings::readDNAStringSet("data/asv.fasta")
counts <- as.data.frame(d$counts)
metadata <- as.data.frame(d$metadata)
taxonomy <- as.data.frame(d$taxonomy)

anyDuplicated(rownames(counts))
anyDuplicated(colnames(counts))
anyDuplicated(rownames(metadata))
anyDuplicated(rownames(taxonomy))

counts <- counts[order(rownames(counts)), ]
metadata <- metadata[order(rownames(metadata)), ]
taxonomy <- taxonomy[order(rownames(taxonomy)), ]
identical(rownames(counts), rownames(metadata))
identical(colnames(counts), rownames(taxonomy))

dim(counts)
metadata$depth <- rowSums(counts)
range(metadata$depth)
dbb <- table(metadata$diet, metadata$batch)

#1b.
p1 <- ggplot(metadata,aes(x = diet, y = depth, fill = diet)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(size = 2,
              position = position_jitter(
                width = 0.15, height = 0, seed = 2026)) +
  facet_wrap(~ batch) +
  labs(x = "Diet", y = "Read depth", title = "Read depth by diet within each batch") +
  theme_classic()

family_counts <- t(rowsum(t(counts), group = taxonomy$Family))
family_rab <- family_counts / rowSums(family_counts)
family_mean <- colMeans(family_rab)
family_mean <- sort(family_mean, decreasing = T)
top6 <- names(family_mean)[1:6]
family_top6 <- family_rab[, top6]
other <- 1 - rowSums(family_top6)
family_plot <- cbind(family_top6, Other = other)
plot_data <- as.data.frame(family_plot)
plot_data$sample <- rownames(plot_data)
plot_data$diet <- metadata$diet
plot_data$batch <- metadata$batch
plot_data <- plot_data %>% pivot_longer(cols = -c(sample, diet, batch),
                                        names_to = "Family",
                                        values_to = "Abundance")
plot_data$Family <- factor(plot_data$Family,
                           levels = c(top6, "Other"))

p2 <- ggplot(plot_data, aes(x = sample, y = Abundance, fill = Family)) +
  geom_col() +
  facet_grid(~ batch + diet,
             scales = "free_x",
             space = "free_x") +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Mouse",
       y = "Relative abundance",
       title = "Family level relative abundance by diet and batch") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))

fig1 <- plot_grid(p1, p2, ncol = 1, labels = c("A", "B"))
fig1








