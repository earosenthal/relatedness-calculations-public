# Elisabeth A. Rosenthal (erosen@uw.edu)
# Estimate the updated kinship estimates, θ ̂_1, among the RSet and pruned USet, using the function pcrelate() from the GENESIS package  and the first four PCs from step 4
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

snpgdsClose(genofile)

#Need to use a different way to read the gds file to create the gds.iter
gds <- GdsGenotypeReader("emerge.gds")
summary(gds)
genoData <- GenotypeData(gds)
gds.iter <- GenotypeBlockIterator(genoData,snpInclude=pruned)

load("sampset.RData")
load("pcs.RData")

pc.df <- as.data.frame(pcs)
names(pc.df) <- 1:ncol(pcs)
pc.df$sample.id <- row.names(pcs)
names(pc.df)
pc.dt <- as.data.table(pc.df)
setnames(pc.dt, make.names(names(pc.df)))
names(pc.dt)

# get the color coding by self reported ancestry
AA.dt <- fread("/@@@@/kmeans_pca_genetic_ancestry.african")
AS.dt <- fread("/@@@@/kmeans_pca_genetic_ancestry.asian")
EA.dt <- fread("/@@@@/kmeans_pca_genetic_ancestry.european")

AA.samples <- AA.dt$V1
AS.samples <- AS.dt$V1
EA.samples <- EA.dt$V1

pc.dt[,popn:=ifelse(sample.id %in% AA.samples,"AA","unknown")]
pc.dt[,popn:=ifelse(sample.id %in% AS.samples,"AS",popn)]
pc.dt[,popn:=ifelse(sample.id %in% EA.samples,"EA",popn)]
#as.factor(pc.dt$pop)
describe(pc.dt$popn)
head(pc.percent)
(lbls <- paste("PC", 1:4, "\n", format(pc.percent[1:4], digits=2), "%", sep=""))
#look at figures
png("pairs-plot.png")
pairs(pc.df[,1:4],col=as.factor(pc.dt$pop),lables=lbls)
dev.off()


pcrel <- pcrelate(gds.iter, pcs=pcs[,1:4], training.set=pruned.unrels, 
                  sample.include=c(sampset2$rels,pruned.unrels), ibd.probs =FALSE) #set ibd.probs to false to speed things up, since I don't think we need those. 
names(pcrel)
save(pcrel,file="pcrel.RData")
