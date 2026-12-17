# IBS7048 · Fall 2026 Final Exam

## Does a high-fiber diet change the mouse gut microbiome?

This analysis compares gut microbial communities in 48 individually housed mice fed a standard diet (Control, n = 24) or a high-fiber diet (Fiber, n = 24). Each mouse contributed one fecal sample. Diet assignment is unknown, so the results describe associations. The adjusted analyses account for DNA extraction batch and sequencing depth.

## Repository contents

| Path | Contents |
| --- | --- |
| `data/` | `exam_data.rds` (ASV counts, metadata and taxonomy), `asv.fasta` (16S rRNA V4 sequences) and `readme.txt` (data notes) |
| `scripts/` | Five R scripts, numbered in execution order |
| `figures/` | Figures 1–5 and the residuals-versus-fitted plot for the adjusted richness model |
| `tables/` | Full results tables, including all 17 families tested |
| `tree/rooted_tree.nwk` | Midpoint-rooted neighbor-joining tree in Newick format |

Sample IDs, diets, batches and read counts were simulated for the exam. ASV sequences and taxonomy came from the course DADA2 practical. See the [DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html) for background.

## Reproduce the analysis

Download or clone the repository. Start a fresh R session with the repository root as the working directory. Install any missing packages before running the scripts.

```r
cran <- c("BiocManager", "tidyverse", "ggplot2", "cowplot", "vegan",
          "kableExtra", "phangorn", "ape", "ggrepel")
bioc <- c("phyloseq", "microbiome", "DECIPHER", "Biostrings", "ggtree")
missing_cran <- setdiff(cran, rownames(installed.packages()))
if (length(missing_cran)) install.packages(missing_cran)
missing_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(missing_bioc)) BiocManager::install(missing_bioc, update = FALSE)
```

Run the following commands **in the same R session**. Later scripts reuse objects created by earlier scripts.

```r
stopifnot(file.exists("data/exam_data.rds"), file.exists("data/asv.fasta"))

source("scripts/Final_1.R", encoding = "UTF-8")
source("scripts/Final_2.R", encoding = "UTF-8")
source("scripts/Final_3.R", encoding = "UTF-8")
source("scripts/Final_4.R", encoding = "UTF-8")
source("scripts/Final_5.R", encoding = "UTF-8")
```

| Order | Script | Analysis | Main R objects |
| --- | --- | --- | --- |
| 1 | `Final_1.R` | Check identifiers, compare read depth by diet and batch, and summarize the six most abundant families | `dbb`, `family_rab`, `fig1` |
| 2 | `Final_2.R` | Calculate observed ASV richness and Shannon diversity (natural log), then fit unadjusted and adjusted richness models | `alpha_summary`, `model_result`, `model2_result_depth`, `fig2` |
| 3 | `Final_3.R` | Align ASV sequences with DECIPHER, calculate JC69 distances, build a neighbor-joining tree and root it at the midpoint | `tree_rooted`, `fig3` |
| 4 | `Final_4.R` | Compare three community distances using PCoA and PERMANOVA, test dispersion and assess sensitivity to rarefaction | `perm_result`, `disp_result`, `rare_result`, `fig4` |
| 5 | `Final_5.R` | Test each family for a diet association using adjusted linear models and Benjamini–Hochberg correction | `da_result`, `significant_family`, `best_ratio`, `fig5` |

Figures and tables were exported separately. To display the plots and inspect the main tables after sourcing the scripts, run the following commands.

```r
for (p in list(fig1, fig2, fig3, fig4, fig5)) print(p)
plot(model2, which = 1)
print(dbb)
print(alpha_summary)
print(model_result)
print(model2_result_depth)
print(perm_result)
print(disp_result)
print(rare_result)
print(da_result)
```

Script 3 writes `rooted_tree.nwk` to the working directory. The submitted copy is stored in `tree/`.

## Analysis settings

- **Alpha diversity.** The unadjusted model uses diet alone. The adjusted model includes diet, batch and log2 sequencing depth. Control and batch A are the reference levels.
- **Beta diversity.** Bray–Curtis uses relative abundances. Weighted UniFrac is normalized. Unweighted UniFrac uses presence and absence. The Lingoes correction applies to the PCoA plots only.
- **PERMANOVA.** Each test uses 999 permutations restricted within extraction batch. Sequential terms enter in the order `batch + log2depth + diet`, so diet is tested last.
- **Dispersion and rarefaction.** The weighted UniFrac dispersion test compares distances to group spatial medians using 999 unrestricted permutations. The sensitivity analysis rarefies each sample once to the minimum observed depth and repeats the unweighted UniFrac test.
- **Differential abundance.** ASV counts are summed by family. A pseudocount of 0.5 is added before the centered log-ratio (CLR) transformation. Each family model uses `CLR ~ diet + batch + log2depth`. The Fiber coefficient compares Fiber with Control. Families with BH-adjusted p-values below 0.05 are highlighted.

## Random seeds

| Script | Random step | Seed |
| --- | --- | ---: |
| Final_1.R | Figure 1 point jitter | 2026 |
| Final_2.R | Figure 2 point jitter in each panel | 2026 |
| Final_4.R | Original PERMANOVA, reset before each of the three distances | 2026 |
| Final_4.R | Weighted UniFrac dispersion permutation test | 2026 |
| Final_4.R | Rarefaction to the minimum sequencing depth | 7048 |
| Final_4.R | PERMANOVA on rarefied unweighted UniFrac distances | 7048 |
| Final_5.R | Figure 5 label placement and point jitter | 2026 |

## R package versions

The analysis used the following package versions.

| Package | Version |
| --- | --- |
| tidyverse | 2.0.0 |
| ggplot2 | 4.0.5 |
| cowplot | 1.2.0 |
| phyloseq | 1.56.0 |
| microbiome | 1.34.0 |
| vegan | 2.7.8 |
| kableExtra | 1.4.1 |
| phangorn | 2.12.1 |
| DECIPHER | 3.8.1 |
| ape | 5.8.1 |
| Biostrings | 2.80.2 |
| ggtree | 4.2.1 |
| ggrepel | 0.9.8 |
