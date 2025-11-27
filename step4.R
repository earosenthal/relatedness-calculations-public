# Elisabeth A. Rosenthal (erosen@uw.edu)
# Step 4: Estimate initial PCs of ancestry using participants in the pruned US set using the function snpgdsPCA() from the package SNPRelate 

library(gdsfmt) #used to reduce amount of memory used for the data
library(SNPRelate)
library(ggplot2)
library(GENESIS) #used for PC-Air
library(bigparallelr) #determine number of cores
library(Biobase) #used to compare the calculated PCs with known 1000 genomes database
library(Hmisc)
nb_cores()

snpgdsSummary("emerge.gds")
genofile <- snpgdsOpen("emerge.gds")
str(genofile)
sample.id <- read.gdsn(index.gdsn(genofile, "sample.id"))

load("snpset.RData")
sapply(snpset, length)
pruned <- unlist(snpset)

load("unrelateds.RData")
load("sampset.RData")

#get initial PCs with just the unrelated sample set
pca.unrel <- snpgdsPCA(genofile, sample.id=pruned.unrels, snp.id=pruned,num.thread=65)
pc.percent <- pca.unrel$varprop*100
head(round(pc.percent, 2))

# project values for relatives
snp.load <- snpgdsPCASNPLoading(pca.unrel, gdsobj=genofile,num.thread=65)
leftover.samples <- c(leftover.unrels,sampset2$rels)
describe(leftover.samples)
samp.load <- snpgdsPCASampLoading(snp.load, gdsobj=genofile, sample.id=leftover.samples,num.thread=65)

# combine unrelated and related PCs and order as in GDS file
pcs <- rbind(pca.unrel$eigenvect, samp.load$eigenvect)
rownames(pcs) <- c(pca.unrel$sample.id, samp.load$sample.id)
sample.id <- read.gdsn(index.gdsn(genofile, "sample.id")) #all sample ids 
samp.ord <- match(sample.id, rownames(pcs))
pcs <- pcs[samp.ord,]
save(pca.unrel,pcs, pc.percent, pruned.unrels,leftover.unrels,file="pcs.RData")
