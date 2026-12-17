library(phyloseq)
library(microbiome)
library(vegan)
install.packages("kableExtra")
library(kableExtra)
#2a.
ps <- phyloseq(otu_table(as.matrix(counts), taxa_are_rows = F), 
               sample_data(metadata),
               tax_table(as.matrix(taxonomy)))
sample_data_with_alpha <- ps %>% 
  sample_data() %>% 
  data.frame() %>% 
  merge(.,
        microbiome::alpha(ps),
        by = 0) %>%
  column_to_rownames("Row.names") %>%
  sample_data()
alpha_data <- as.data.frame(sample_data_with_alpha)

p3 <- ggplot(alpha_data,
             aes(x = diet, y = observed)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = batch),
              size = 2,
              position = position_jitter(width = 0.15, 
                                         height = 0, 
                                         seed = 2026)) +
  labs(x = "Diet",
       y = "Number of observed ASVs",
       title = "ASV richness by diet") +
  theme_classic()

p4 <- ggplot(alpha_data,
             aes(x = diet, y = diversity_shannon)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = batch),
              size = 2,
              position = position_jitter(width = 0.15, 
                                         height = 0,
                                         seed = 2026)) +
  labs(x = "Diet",
       y = "Shannon diversity index",
       title = "Shannon diversity by diet") +
  theme_classic()

fig2 <- plot_grid(p3, p4, ncol = 2, labels = c("A", "B"))
fig2

alpha_summary <- alpha_data %>% group_by(diet) %>% 
  summarise(n = n(),
            mean_richness = mean(observed),
            sd_richness = sd(observed),
            mean_shannon = mean(diversity_shannon),
            sd_shannon = sd(diversity_shannon))

alpha_table <- alpha_summary %>%
  kbl(format = "html",
      digits = 3,
      caption = "Summary statistics of alpha diversity by diet",
      col.names = c("Diet", "n", "Mean", "SD", "Mean", "SD")) %>%
  add_header_above(c(" " = 2,
                     "ASV Richness" = 2,
                     "Shannon Diversity" = 2)) %>%
  kable_classic(html_font = "Times New Roman", full_width = F)

#2b.
alpha_data$log2depth <- log2(alpha_data$depth)
alpha_data <- as(alpha_data, "data.frame")
model1 <- lm(observed ~ diet, data = alpha_data)
model2 <- lm(observed ~ diet + batch + log2depth, data = alpha_data)

#2c.
model_result <- data.frame(
  Model = c("Unadjusted", "Adjusted"),
  Estimate = c(coef(model1)["dietFiber"], 
               coef(model2)["dietFiber"]),
  CI_low = c(confint(model1)["dietFiber", 1], 
             confint(model2)["dietFiber", 1]),
  CI_high = c(confint(model1)["dietFiber", 2], 
              confint(model2)["dietFiber", 2]),
  p_value = c(summary(model1)$coefficients["dietFiber", 4],
              summary(model2)$coefficients["dietFiber", 4]))
model_result

model2_result_depth <- data.frame( 
  Model = "Adjusted",
  Estimate = coef(model2)["log2depth"],
  CI_low = confint(model2)["log2depth", 1],
  CI_high = confint(model2)["log2depth", 2],
  p_value = summary(model2)$coefficients["log2depth", 4])
model2_result_depth

plot(model2, which = 1)





