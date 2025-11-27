# Elisabeth A. Rosenthal (erosen@uw.edu)
# step 6: Estimate revised PCs using participants from both the RSet and pruned USet using the pcair() function from the GENESIS package, adjusting for θ ̂_1 calculated in step 5. 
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


snpgdsSummary("emerge.gds")
genofile <- snpgdsOpen("emerge.gds")
str(genofile)
sample.id <- read.gdsn(index.gdsn(genofile, "sample.id"))
head(sample.id)
load("snpset.RData")
sapply(snpset, length)
pruned <- unlist(snpset)
head(pruned)

king <- snpgdsIBDKING(genofile, snp.id=pruned, num.thread=65)


kingMat <- king$kinship
colnames(kingMat) <- rownames(kingMat) <- king$sample.id

snpgdsClose(genofile)

load("sampset.RData")
load("pcs.RData")

gds <- GdsGenotypeReader("emerge.gds")
genoData <- GenotypeData(gds)

load("pcrel.RData")
pcrelMat <- pcrelateToMatrix(pcrel, scaleKin=1, verbose=FALSE)

#use 3rd degree relatives threshhold
pca <- pcair(genoData,
             kinobj=pcrelMat, kin.thresh=2^(-9/2),
             divobj=kingMat, div.thresh=-2^(-9/2),
             sample.include=c(sampset2$rels,pruned.unrels), snp.include=pruned,
             verbose=FALSE)
names(pca)
save(pca,file="revised-pca-air.RData")
