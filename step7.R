# Elisabeth A. Rosenthal (erosen@uw.edu)
# step 7: Calculate the final estimate of kinship (θ ̂) and identities by state (IBS) ((φ_2 ) ̂, (φ_1 ) ̂, (φ_0 ) ̂) with the pcrelate() function from the GENESIS package, using the first 4 revised PCs from step 6. 
library(gdsfmt) #used to reduce amount of memory used for the data
library(SeqArray) #used to interact with a GDS
library(SNPRelate)
library(ggplot2)
library(GENESIS) #used for PC-Air
library(bigparallelr) #determine number of cores
library(Hmisc)
library(data.table)
library(SeqVarTools) #library needed for PC relate to change the gds file into a different format
library(GWASTools)
sessionInfo() # get package versions
nb_cores()


genofile <- snpgdsOpen("emerge.gds")
str(genofile)
sample.id <- read.gdsn(index.gdsn(genofile, "sample.id"))
head(sample.id)
snpgdsClose(genofile)

load("snpset.RData")
sapply(snpset, length)
pruned <- unlist(snpset)
head(pruned)

load("sampset.RData")
load("pcs.RData") #need list of pruned unrelateds


gds <- GdsGenotypeReader("emerge.gds")
genoData <- GenotypeData(gds)
gds.iter <- GenotypeBlockIterator(genoData,snpInclude=pruned)

load("revised-pca-air.RData")
pcs <- pca$vectors
head(row.names(pcs))
length(setdiff(row.names(pcs),pruned.unrels))
length(pca$sample.id)
pcrel <- pcrelate(gds.iter, pcs=pcs[,1:4], training.set=pca$unrels, 
                  sample.include=pca$sample.id, ibd.probs =TRUE) #now we want the IBD probs
names(pcrel)
save(pcrel,file="recalc-pcrel.RData")
kinship <- pcrel$kinBtwn

png("kinship.png")
ggplot(kinship, aes(k0, kin)) +
    geom_hline(yintercept=2^(-seq(3,9,2)/2), linetype="dashed", color="grey") +
    geom_point(alpha=0.5) +
    ylab("kinship estimate") +
    theme_bw()
dev.off()
