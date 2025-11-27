# Elisabeth A. Rosenthal (erosen@uw.edu)
#Step 0:  Create the GDS file and get pruned list of SNPs

library(gdsfmt) #used to reduce amount of memory used for the data
library(SNPRelate)
library(GENESIS) #used for PC-Air



#load the PLINK data 
bed.fn <- "/@@@@/chr1-22.merged.maf.05.LD_1000_50_.7_pruned.no_tri.plink.bed"
fam.fn <- "/@@@@/chr1-22.merged.maf.05.LD_1000_50_.7_pruned.no_tri.plink.fam"
bim.fn <- "/@@@@/chr1-22.merged.maf.05.LD_1000_50_.7_pruned.no_tri.plink.bim"

snpgdsBED2GDS(bed.fn, fam.fn, bim.fn, "emerge.gds")

snpgdsSummary("emerge.gds")
genofile <- snpgdsOpen("emerge.gds")

#LD prune SNPs to get fewer SNPs and speed things up?
set.seed(1000)
snpset <- snpgdsLDpruning(genofile, ld.threshold=0.2)
save(snpset, file="snpset.RData") #save the SNP set so it can accessed again later
sapply(snpset, length)
pruned <- unlist(snpset)
head(pruned)


