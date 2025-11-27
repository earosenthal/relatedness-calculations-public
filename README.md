# relatedness-calculations
Calculated relatedness measures for eMERGE 1-3.

This repo contains the writeup (Detecting Relatives in emerge3 105K dataset.pdf) scripts and results for measuring relatedness in the eMERGE 1-3 105K dataset in order to determine relatives. 

Methods are described in the Supplemental Information of [Phenome-wide association study identifies multiple traits associated with a polygenic risk score for colorectal cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC12239365/#Sec13) as well as the Methods section of Detecting Relatives in emerge3 105K dataset.pdf. 

The R scripts step*.R contain the steps used in the calculation.

As this is the public version of this repo, emerge-relatives-kinship.txt.gz, which contains the kinship among all pairs of relatives within 3 degress of relatedness or closer, is not included.

As this is the public version of this repo, relatives_K3.xlsx, which contains the lists of duplicates (or monozygous twins), dyad, and relative clusters that were detected, is not included.

make-kin-matrix.R is a script that can be used to create a kinship matrix, given the participants with phenotype data. This kinship matrix can then be used with FastIndep to select to the largest set of unrelated participants from the set of relatives.
FastIndep can be found at https://github.com/faustovrz/FastIndep

As this is the public version of this repo, emerge-unrelated.txt, which contains the list of 91,562 participants who are not related to anyone at third degree or closer, is not included.

As this is the public version of this repor, chr1-22.plink_pca.e123_imputation_sample_manifest.csv, which contains the PCs that Ian Stanaway calculated, using PLINK, is not included.

As this is the public version of this repo, PCS-2022-12-14.csv, which contains the PCs that Elisabeth Rosenthal calculated in step 4, using SNPRelate::snpgdsPCA()on the randome subset unrelated of unrelated participants, and SNPRelate::snpgdsPCASampLoading() to project onto all eMERGE participants, is not included. 
