# create the kinship matrix that can be used by FastIndep to choose unrelated set

library(data.table)
library(Hmisc)
library(GENESIS) #used for PC-Air

#get the list of IDs that have phenotype data
phen.dt <- fread("<phenotype file>")
length(phen.dt$EMERGEID)

relatives <- fread("emerge-relatives-kinship.txt.gz")

#include only the paris that have both IDs with phenoptype
relatives <- relatives[][relatives$ID1 %in% phen.dt$EMERGEID & relatives$ID2 %in% phen.dt$EMERGEID]
attach(relatives)

#make the kinship matrix for Fastindep

all.ids <- unique(sort(c(ID1,ID2)))

kin.mat <- diag(x=10000,ncol=length(all.ids),nrow=length(all.ids))
colnames(kin.mat) <- rownames(kin.mat) <- all.ids
for(i in 1:(length(all.ids)-1)){
  for(j in (i+1):length(all.ids)){
    min.id <- min(all.ids[i],all.ids[j])
    max.id <- max(all.ids[i],all.ids[j])
    if(length(is.na(kin[ID1==min.id & ID2 == max.id]))>0){
      kin.mat[i,j] <- kin[ID1==min.id & ID2 == max.id]
      kin.mat[j,i] <- kin[ID1==min.id & ID2 == max.id]
    }
  }
}
#describe(kin.mat)
write.table(kin.mat, "kinmat.txt", sep="\t",quote=FALSE)

