library(phangorn)
library(DECIPHER)
library(ape)
BiocManager::install("ggtree")
library(ggtree)

#3a.
setequal(colnames(counts), names(dna))
dna <- dna[colnames(counts)]
alignment <- AlignSeqs(dna, anchor = NA)
phang.align <- phyDat(as(alignment, "matrix"), type="DNA")
?dist.ml
dm <- dist.ml(phang.align, model = "JC69")
treeNJ <- NJ(dm)
plot(treeNJ, type = "unrooted", lab4ut = "axial", cex = 0.6)
n_negative <- sum(treeNJ$edge.length < 0)
n_negative
tree_rooted <- midpoint(treeNJ)
plot(tree_rooted, lab4ut = "axial", cex = 0.6)
write.tree(tree_rooted, file = "rooted_tree.nwk")

#3b.
is.rooted(tree_rooted)
all(is.finite(tree_rooted$edge.length))
all(tree_rooted$edge.length >= 0)
setequal(tree_rooted$tip.label, colnames(counts))
tree_tax <- data.frame(label = rownames(taxonomy),
                       Phylum = taxonomy$Phylum)
fig3 <- ggtree(tree_rooted, layout = "rectangular") %<+% tree_tax +
  geom_tiplab(aes(color = Phylum), linesize = 0.1, show.legend = F) +
  geom_tippoint(aes(color = Phylum), size = 2) +
  geom_treescale() +
  labs(title = "Midpoint-rooted NJ tree",
       color = "Phylum") +
  theme_tree() +
  theme(legend.position = "right") +
  hexpand(0.2)
fig3

