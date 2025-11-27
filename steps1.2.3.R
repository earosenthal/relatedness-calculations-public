# Elisabeth A. Rosenthal (erosen@uw.edu)
# Steps 1, 2 and 3
#Calculate initial estimates of relatedness ((θ_0 ) ̂) among all pairs of participants using KING method of moments 
# Separate the participants into a set containing related individuals (RSet) and a set containing unrelated individuals (USet) 

#see if I can get multiple threads to speed up the King method of moments IBD calculations
library(gdsfmt) #used to reduce amount of memory used for the data
library(SNPRelate)
library(ggplot2)
library(GENESIS) #used for PC-Air
library(bigparallelr) #determine number of cores
nb_cores()


snpgdsSummary("emerge.gds")
genofile <- snpgdsOpen("emerge.gds")

load("../016/snpset.RData")
sapply(snpset, length)
pruned <- unlist(snpset)
head(pruned)

#Get method of moments IBD estimates to determine a subset of participants who are truly unrelated
king <- snpgdsIBDKING(genofile, snp.id=pruned, num.thread=50)
names(king)
str(king, max.level = 2, strict.width = "cut")
dim(king$kinship)
kingMat <- king$kinship
colnames(kingMat) <- rownames(kingMat) <- king$sample.id

sampset1 <- pcairPartition(kinobj=kingMat, kin.thresh=2^(-9/2),
                          divobj=kingMat, div.thresh=-2^(-9/2))

sampset2 <- pcairPartition(kinobj=kingMat, kin.thresh=2^(-5.5),
                          divobj=kingMat, div.thresh=-2^(-5.5))
sapply(sampset1, length)
sapply(sampset2, length)
save(sampset1,sampset2,file="sampset.RData")

#get list of potential relatives that need to be accounted for that may end up in the Unrelated set
(cutoff <- 2^(-9/2))
has.relative <- rowSums(ifelse(kingMat > cutoff, 1, 0))
potential.relatives <- names(has.relative[has.relative > 1])
length(potential.relatives)
save(potential.relatives, file="potential.relatives.RData")

# randomly sample 20% of the the 'unrelated' list from sampset2. 
(sample.size <- round(0.2*length(sampset2$unrels)))
set.seed(100)
pruned.unrels <- sample(sampset2$unrels,sample.size)

#determine which potential relatives left off the list and should be added back into the pruned.unrels
all.kept.ids <- c(sampset2$rels,pruned.unrels)
lost.pot.rel <- setdiff(potential.relatives,all.kept.ids)
length(lost.pot.rel)
pruned.unrels <- c(pruned.unrels,lost.pot.rel)
leftover.unrels <- setdiff(sampset2$unrels,pruned.unrels)
length(leftover.unrels)
length(pruned.unrels)
length(sampset2$rels)
length(sample.id)

save(pruned.unrels,leftover.unrels,file="unrelateds.RData")
