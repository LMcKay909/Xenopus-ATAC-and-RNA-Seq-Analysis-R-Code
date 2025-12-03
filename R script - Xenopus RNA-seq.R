#RNA-seq data code - formatting the counts files then analysis
#Leo McKay
#23-04-06

#clear history
rm(list=ls())

#######################################################
###formating the genomic reference file for analysis###
#######################################################
#here we're making the gene reference file to map the genes to our samples

setwd("~/data/xenopus_RNA")

refy <- read.table("XENLA_10.1_GCF_XBmodels.gtf")  

refynames <- c("Chx", "Source", "Feature", "Start", "End", "Score", "Strand", "Frame", "gene_id", "gene_name", "transcript_id", "transcript_name")

refy <- refy[,c(1:8,10,13,16,19)]

names(refy) <- refynames

saveRDS(refy, "./refy.RDS")

refy <- readRDS("refy.RDS")

refy_exon <- refy[refy$Feature == "exon",]

refy_genes <- refy_exon[!refy_exon$gene_name == "",]

saveRDS(refy, "./refy.RDS")

refy <- readRDS("refy.RDS")

refy_exon <- refy[refy$Feature == "exon",]

refy_genes <- refy_exon[!refy_exon$gene_name == "",]

saveRDS(refy_genes, "refy_genes.RDS")

########################################
###start here for formatting datasets###
########################################


#############################
###loading in all the data###
#############################
#first is the counts file (all the reads per gene), second is the length file (with the length of each gene) which we need for converting raw reads to RPK and TPM

setwd("~/data/xenopus_RNA")

refy_genes <- readRDS("refy_genes.RDS")

##############
###controls###
##############
#C10.5
setwd("~/data/xenopus_RNA/C10.5")

C10.5.1_Q25_featureCounts__Counts <- read.table("C10.5-1_Q25_Counts.tabular", fill = T)
C10.5.1_Q25_featureCounts__Counts <- C10.5.1_Q25_featureCounts__Counts[-1,]
C10.5.1_Q25_featureCounts__Counts <- C10.5.1_Q25_featureCounts__Counts[-c(3:15)]

C10.5.1_Q25_featureCounts_Feature_lengths <- read.table("C10.5-1_Q25_Feature_lengths.tabular", fill = T)
C10.5.1_Q25_featureCounts_Feature_lengths <- C10.5.1_Q25_featureCounts_Feature_lengths[-1,]

C10.5.2_Q25_featureCounts__Counts <- read.table("C10.5-2_Q25_Counts.tabular", fill = T)
C10.5.2_Q25_featureCounts__Counts <- C10.5.2_Q25_featureCounts__Counts[-1,]
C10.5.2_Q25_featureCounts__Counts <- C10.5.2_Q25_featureCounts__Counts[-c(3:15)]

C10.5.2_Q25_featureCounts_Feature_lengths <- read.table("C10.5-2_Q25_Feature_lengths.tabular", fill = T)
C10.5.2_Q25_featureCounts_Feature_lengths <- C10.5.2_Q25_featureCounts_Feature_lengths[-1,]

C10.5.3_Q25_featureCounts__Counts <- read.table("C10.5-3_Q25_Counts.tabular", fill = T)
C10.5.3_Q25_featureCounts__Counts <- C10.5.3_Q25_featureCounts__Counts[-1,]
C10.5.3_Q25_featureCounts__Counts <- C10.5.3_Q25_featureCounts__Counts[-c(3:15)]

C10.5.3_Q25_featureCounts_Feature_lengths <- read.table("C10.5-3_Q25_Feature_lengths.tabular", fill = T)
C10.5.3_Q25_featureCounts_Feature_lengths <- C10.5.3_Q25_featureCounts_Feature_lengths[-1,]

C10.5.4_Q25_featureCounts__Counts <- read.table("C10.5-4_Q25_Counts.tabular", fill = T)
C10.5.4_Q25_featureCounts__Counts <- C10.5.4_Q25_featureCounts__Counts[-1,]
C10.5.4_Q25_featureCounts__Counts <- C10.5.4_Q25_featureCounts__Counts[-c(3:15)]

C10.5.4_Q25_featureCounts_Feature_lengths <- read.table("C10.5-4_Q25_Feature_lengths.tabular", fill = T)
C10.5.4_Q25_featureCounts_Feature_lengths <- C10.5.4_Q25_featureCounts_Feature_lengths[-1,]

#C12
setwd("~/data/xenopus_RNA/C12")

C12.1_Q25_featureCounts__Counts <- read.table("C12-1_Q25_featureCounts__Counts.tabular", fill = T)
C12.1_Q25_featureCounts__Counts <- C12.1_Q25_featureCounts__Counts[-1,]
C12.1_Q25_featureCounts__Counts <- C12.1_Q25_featureCounts__Counts[-c(3:15)]

C12.1_Q25_featureCounts_Feature_lengths <- read.table("C12-1_Q25_featureCounts_Feature_lengths.tabular", fill = T)
C12.1_Q25_featureCounts_Feature_lengths <- C12.1_Q25_featureCounts_Feature_lengths[-1,]

C12.2_Q25_featureCounts__Counts <- read.table("C12-2_Q25_featureCounts_Counts.tabular", fill = T)
C12.2_Q25_featureCounts__Counts <- C12.2_Q25_featureCounts__Counts[-1,]
C12.2_Q25_featureCounts__Counts <- C12.2_Q25_featureCounts__Counts[-c(3:15)]

C12.2_Q25_featureCounts_Feature_lengths <- read.table("C12-2_Q25_featureCounts__Feature_lengths.tabular", fill = T)
C12.2_Q25_featureCounts_Feature_lengths <- C12.2_Q25_featureCounts_Feature_lengths[-1,]

C12.3_Q25_featureCounts__Counts <- read.table("C12-3_Q25_featureCounts__Counts.tabular", fill = T)
C12.3_Q25_featureCounts__Counts <- C12.3_Q25_featureCounts__Counts[-1,]
C12.3_Q25_featureCounts__Counts <- C12.3_Q25_featureCounts__Counts[-c(3:15)]

C12.3_Q25_featureCounts_Feature_lengths <- read.table("C12-3_Q25_featureCounts_Feature_lengths.tabular", fill = T)
C12.3_Q25_featureCounts_Feature_lengths <- C12.3_Q25_featureCounts_Feature_lengths[-1,]

#C19
setwd("~/data/xenopus_RNA/C19")

C19.1_Q25_featureCounts__Counts <- read.table("C19-1_Q25_Counts.tabular", fill = T)
C19.1_Q25_featureCounts__Counts <- C19.1_Q25_featureCounts__Counts[-1,]
C19.1_Q25_featureCounts__Counts <- C19.1_Q25_featureCounts__Counts[-c(3:15)]

C19.1_Q25_featureCounts_Feature_lengths <- read.table("C19-1_Q25_Feature_lengths.tabular", fill = T)
C19.1_Q25_featureCounts_Feature_lengths <- C19.1_Q25_featureCounts_Feature_lengths[-1,]

C19.2_Q25_featureCounts__Counts <- read.table("C19-2_Q25_Counts.tabular", fill = T)
C19.2_Q25_featureCounts__Counts <- C19.2_Q25_featureCounts__Counts[-1,]
C19.2_Q25_featureCounts__Counts <- C19.2_Q25_featureCounts__Counts[-c(3:15)]

C19.2_Q25_featureCounts_Feature_lengths <- read.table("C19-2_Q25_Feature_lengths.tabular", fill = T)
C19.2_Q25_featureCounts_Feature_lengths <- C19.2_Q25_featureCounts_Feature_lengths[-1,]

C19.3_Q25_featureCounts__Counts <- read.table("C19-3_Q25_Counts.tabular", fill = T)
C19.3_Q25_featureCounts__Counts <- C19.3_Q25_featureCounts__Counts[-1,]
C19.3_Q25_featureCounts__Counts <- C19.3_Q25_featureCounts__Counts[-c(3:15)]

C19.3_Q25_featureCounts_Feature_lengths <- read.table("C19-3_Q25_Feature_lengths.tabular", fill = T)
C19.3_Q25_featureCounts_Feature_lengths <- C19.3_Q25_featureCounts_Feature_lengths[-1,]

C19.4_Q25_featureCounts__Counts <- read.table("C19-4_Q25_Counts.tabular", fill = T)
C19.4_Q25_featureCounts__Counts <- C19.4_Q25_featureCounts__Counts[-1,]
C19.4_Q25_featureCounts__Counts <- C19.4_Q25_featureCounts__Counts[-c(3:15)]

C19.4_Q25_featureCounts_Feature_lengths <- read.table("C19-4_Q25_Feature_lengths.tabular", fill = T)
C19.4_Q25_featureCounts_Feature_lengths <- C19.4_Q25_featureCounts_Feature_lengths[-1,]

#############
###alcohol###
#############
#A10.5
setwd("~/data/xenopus_RNA/A10.5")

A10.5.1_Q25_featureCounts__Counts <- read.table("A10.5-1_Q25_Counts.tabular", fill = T)
A10.5.1_Q25_featureCounts__Counts <- A10.5.1_Q25_featureCounts__Counts[-1,]
A10.5.1_Q25_featureCounts__Counts <- A10.5.1_Q25_featureCounts__Counts[-c(3:15)]

A10.5.1_Q25_featureCounts_Feature_lengths <- read.table("A10.5-1_Q25_Feature_lengths.tabular", fill = T)
A10.5.1_Q25_featureCounts_Feature_lengths <- A10.5.1_Q25_featureCounts_Feature_lengths[-1,]

A10.5.2_Q25_featureCounts__Counts <- read.table("A10.5-2_Q25_Counts.tabular", fill = T)
A10.5.2_Q25_featureCounts__Counts <- A10.5.2_Q25_featureCounts__Counts[-1,]
A10.5.2_Q25_featureCounts__Counts <- A10.5.2_Q25_featureCounts__Counts[-c(3:15)]

A10.5.2_Q25_featureCounts_Feature_lengths <- read.table("A10.5-2_Q25_Feature_lengths.tabular", fill = T)
A10.5.2_Q25_featureCounts_Feature_lengths <- A10.5.2_Q25_featureCounts_Feature_lengths[-1,]

A10.5.3_Q25_featureCounts__Counts <- read.table("A10.5-3_Q25_Counts.tabular", fill = T)
A10.5.3_Q25_featureCounts__Counts <- A10.5.3_Q25_featureCounts__Counts[-1,]
A10.5.3_Q25_featureCounts__Counts <- A10.5.3_Q25_featureCounts__Counts[-c(3:15)]

A10.5.3_Q25_featureCounts_Feature_lengths <- read.table("A10.5-3_Q25_Feature_lengths.tabular", fill = T)
A10.5.3_Q25_featureCounts_Feature_lengths <- A10.5.3_Q25_featureCounts_Feature_lengths[-1,]

A10.5.4_Q25_featureCounts__Counts <- read.table("A10.5-4_Q25_Counts.tabular", fill = T)
A10.5.4_Q25_featureCounts__Counts <- A10.5.4_Q25_featureCounts__Counts[-1,]
A10.5.4_Q25_featureCounts__Counts <- A10.5.4_Q25_featureCounts__Counts[-c(3:15)]

A10.5.4_Q25_featureCounts_Feature_lengths <- read.table("A10.5-4_Q25_Feature_lengths.tabular", fill = T)
A10.5.4_Q25_featureCounts_Feature_lengths <- A10.5.4_Q25_featureCounts_Feature_lengths[-1,]

#A12
setwd("~/data/xenopus_RNA/A12")

A12.1_Q25_featureCounts__Counts <- read.table("A12-1_Q25_Counts.tabular", fill = T)
A12.1_Q25_featureCounts__Counts <- A12.1_Q25_featureCounts__Counts[-1,]
A12.1_Q25_featureCounts__Counts <- A12.1_Q25_featureCounts__Counts[-c(3:15)]

A12.1_Q25_featureCounts_Feature_lengths <- read.table("A12-1_Q25_Feature_lengths.tabular", fill = T)
A12.1_Q25_featureCounts_Feature_lengths <- A12.1_Q25_featureCounts_Feature_lengths[-1,]

A12.2_Q25_featureCounts__Counts <- read.table("A12-2_Q25_Counts.tabular", fill = T)
A12.2_Q25_featureCounts__Counts <- A12.2_Q25_featureCounts__Counts[-1,]
A12.2_Q25_featureCounts__Counts <- A12.2_Q25_featureCounts__Counts[-c(3:15)]

A12.2_Q25_featureCounts_Feature_lengths <- read.table("A12-2_Q25_Feature_lengths.tabular", fill = T)
A12.2_Q25_featureCounts_Feature_lengths <- A12.2_Q25_featureCounts_Feature_lengths[-1,]

A12.3_Q25_featureCounts__Counts <- read.table("A12-3_Q25_Counts.tabular", fill = T)
A12.3_Q25_featureCounts__Counts <- A12.3_Q25_featureCounts__Counts[-1,]
A12.3_Q25_featureCounts__Counts <- A12.3_Q25_featureCounts__Counts[-c(3:15)]

A12.3_Q25_featureCounts_Feature_lengths <- read.table("A12-3_Q25_Feature_lengths.tabular", fill = T)
A12.3_Q25_featureCounts_Feature_lengths <- A12.3_Q25_featureCounts_Feature_lengths[-1,]

#A19
setwd("~/data/xenopus_RNA/A19")

A19.1_Q25_featureCounts__Counts <- read.table("A19-1_Q25_Counts.tabular", fill = T)
A19.1_Q25_featureCounts__Counts <- A19.1_Q25_featureCounts__Counts[-1,]
A19.1_Q25_featureCounts__Counts <- A19.1_Q25_featureCounts__Counts[-c(3:15)]

A19.1_Q25_featureCounts_Feature_lengths <- read.table("A19-1_Q25_Feature_lengths.tabular", fill = T)
A19.1_Q25_featureCounts_Feature_lengths <- A19.1_Q25_featureCounts_Feature_lengths[-1,]

A19.2_Q25_featureCounts__Counts <- read.table("A19-2_Q25_Counts.tabular", fill = T)
A19.2_Q25_featureCounts__Counts <- A19.2_Q25_featureCounts__Counts[-1,]
A19.2_Q25_featureCounts__Counts <- A19.2_Q25_featureCounts__Counts[-c(3:15)]

A19.2_Q25_featureCounts_Feature_lengths <- read.table("A19-2_Q25_Feature_lengths.tabular", fill = T)
A19.2_Q25_featureCounts_Feature_lengths <- A19.2_Q25_featureCounts_Feature_lengths[-1,]

A19.3_Q25_featureCounts__Counts <- read.table("A19-3_Q25_Counts.tabular", fill = T)
A19.3_Q25_featureCounts__Counts <- A19.3_Q25_featureCounts__Counts[-1,]
A19.3_Q25_featureCounts__Counts <- A19.3_Q25_featureCounts__Counts[-c(3:15)]

A19.3_Q25_featureCounts_Feature_lengths <- read.table("A19-3_Q25_Feature_lengths.tabular", fill = T)
A19.3_Q25_featureCounts_Feature_lengths <- A19.3_Q25_featureCounts_Feature_lengths[-1,]

A19.4_Q25_featureCounts__Counts <- read.table("A19-4_Q25_Counts.tabular", fill = T)
A19.4_Q25_featureCounts__Counts <- A19.4_Q25_featureCounts__Counts[-1,]
A19.4_Q25_featureCounts__Counts <- A19.4_Q25_featureCounts__Counts[-c(3:15)]

A19.4_Q25_featureCounts_Feature_lengths <- read.table("A19-4_Q25_Feature_lengths.tabular", fill = T)
A19.4_Q25_featureCounts_Feature_lengths <- A19.4_Q25_featureCounts_Feature_lengths[-1,]

##########
###DEAB###
##########
#D10.5
setwd("~/data/xenopus_RNA/D10.5")

D10.5.1_Q25_featureCounts__Counts <- read.table("D10.5-1_Q25_Counts.tabular", fill = T)
D10.5.1_Q25_featureCounts__Counts <- D10.5.1_Q25_featureCounts__Counts[-1,]
D10.5.1_Q25_featureCounts__Counts <- D10.5.1_Q25_featureCounts__Counts[-c(3:15)]

D10.5.1_Q25_featureCounts_Feature_lengths <- read.table("D10.5-1_Q25_Feature_lengths.tabular", fill = T)
D10.5.1_Q25_featureCounts_Feature_lengths <- D10.5.1_Q25_featureCounts_Feature_lengths[-1,]

D10.5.2_Q25_featureCounts__Counts <- read.table("D10.5-2_Q25_Counts.tabular", fill = T)
D10.5.2_Q25_featureCounts__Counts <- D10.5.2_Q25_featureCounts__Counts[-1,]
D10.5.2_Q25_featureCounts__Counts <- D10.5.2_Q25_featureCounts__Counts[-c(3:15)]

D10.5.2_Q25_featureCounts_Feature_lengths <- read.table("D10.5-2_Q25_Feature_lengths.tabular", fill = T)
D10.5.2_Q25_featureCounts_Feature_lengths <- D10.5.2_Q25_featureCounts_Feature_lengths[-1,]

D10.5.3_Q25_featureCounts__Counts <- read.table("D10.5-3_Q25_Counts.tabular", fill = T)
D10.5.3_Q25_featureCounts__Counts <- D10.5.3_Q25_featureCounts__Counts[-1,]
D10.5.3_Q25_featureCounts__Counts <- D10.5.3_Q25_featureCounts__Counts[-c(3:15)]

D10.5.3_Q25_featureCounts_Feature_lengths <- read.table("D10.5-3_Q25_Feature_lengths.tabular", fill = T)
D10.5.3_Q25_featureCounts_Feature_lengths <- D10.5.3_Q25_featureCounts_Feature_lengths[-1,]

#D12
setwd("~/data/xenopus_RNA/D12")

D12.1_Q25_featureCounts__Counts <- read.table("D12-1_Q25_Counts.tabular", fill = T)
D12.1_Q25_featureCounts__Counts <- D12.1_Q25_featureCounts__Counts[-1,]
D12.1_Q25_featureCounts__Counts <- D12.1_Q25_featureCounts__Counts[-c(3:15)]

D12.1_Q25_featureCounts_Feature_lengths <- read.table("D12-1_Q25_Feature_lengths.tabular", fill = T)
D12.1_Q25_featureCounts_Feature_lengths <- D12.1_Q25_featureCounts_Feature_lengths[-1,]

D12.2_Q25_featureCounts__Counts <- read.table("D12-2_Q25_Counts.tabular", fill = T)
D12.2_Q25_featureCounts__Counts <- D12.2_Q25_featureCounts__Counts[-1,]
D12.2_Q25_featureCounts__Counts <- D12.2_Q25_featureCounts__Counts[-c(3:15)]

D12.2_Q25_featureCounts_Feature_lengths <- read.table("D12-2_Q25_Feature_lengths.tabular", fill = T)
D12.2_Q25_featureCounts_Feature_lengths <- D12.2_Q25_featureCounts_Feature_lengths[-1,]

D12.3_Q25_featureCounts__Counts <- read.table("D12-3_Q25_Counts.tabular", fill = T)
D12.3_Q25_featureCounts__Counts <- D12.3_Q25_featureCounts__Counts[-1,]
D12.3_Q25_featureCounts__Counts <- D12.3_Q25_featureCounts__Counts[-c(3:15)]

D12.3_Q25_featureCounts_Feature_lengths <- read.table("D12-3_Q25_Feature_lengths.tabular", fill = T)
D12.3_Q25_featureCounts_Feature_lengths <- D12.3_Q25_featureCounts_Feature_lengths[-1,]

#D19
setwd("~/data/xenopus_RNA/D19")

D19.1_Q25_featureCounts__Counts <- read.table("D19-1_Q25_Counts.tabular", fill = T)
D19.1_Q25_featureCounts__Counts <- D19.1_Q25_featureCounts__Counts[-1,]
D19.1_Q25_featureCounts__Counts <- D19.1_Q25_featureCounts__Counts[-c(3:15)]

D19.1_Q25_featureCounts_Feature_lengths <- read.table("D19-1_Q25_Feature_lengths.tabular", fill = T)
D19.1_Q25_featureCounts_Feature_lengths <- D19.1_Q25_featureCounts_Feature_lengths[-1,]

D19.2_Q25_featureCounts__Counts <- read.table("D19-2_Q25_Counts.tabular", fill = T)
D19.2_Q25_featureCounts__Counts <- D19.2_Q25_featureCounts__Counts[-1,]
D19.2_Q25_featureCounts__Counts <- D19.2_Q25_featureCounts__Counts[-c(3:15)]

D19.2_Q25_featureCounts_Feature_lengths <- read.table("D19-2_Q25_Feature_lengths.tabular", fill = T)
D19.2_Q25_featureCounts_Feature_lengths <- D19.2_Q25_featureCounts_Feature_lengths[-1,]

D19.3_Q25_featureCounts__Counts <- read.table("D19-3_Q25_Counts.tabular", fill = T)
D19.3_Q25_featureCounts__Counts <- D19.3_Q25_featureCounts__Counts[-1,]
D19.3_Q25_featureCounts__Counts <- D19.3_Q25_featureCounts__Counts[-c(3:15)]

D19.3_Q25_featureCounts_Feature_lengths <- read.table("D19-3_Q25_Feature_lengths.tabular", fill = T)
D19.3_Q25_featureCounts_Feature_lengths <- D19.3_Q25_featureCounts_Feature_lengths[-1,]

D19.4_Q25_featureCounts__Counts <- read.table("D19-4_Q25_Counts.tabular", fill = T)
D19.4_Q25_featureCounts__Counts <- D19.4_Q25_featureCounts__Counts[-1,]
D19.4_Q25_featureCounts__Counts <- D19.4_Q25_featureCounts__Counts[-c(3:15)]

D19.4_Q25_featureCounts_Feature_lengths <- read.table("D19-4_Q25_Feature_lengths.tabular", fill = T)
D19.4_Q25_featureCounts_Feature_lengths <- D19.4_Q25_featureCounts_Feature_lengths[-1,]

###########################################
###code for formatting data for analysis###
###########################################
#I did this for each file, a loop would be preferable to do but I didn't know how to do that yet

#counts file for sample, change the desired input file to format that particular file
df <- C10.5.3_Q25_featureCounts__Counts

#gene length file for sample, change the desired input file to format that particular file
dflength <- C10.5.3_Q25_featureCounts_Feature_lengths

df <- df[-1,]

dflength <- dflength[-1,]

countsnames <- c("gene_id", "raw_counts")
lengthnames <- c("gene_id", "length")

colnames(df) <- countsnames
colnames(dflength) <- lengthnames

df_merged <- merge(df, dflength, by = "gene_id")

#taking average of raw reads for multiple reads on same gene
#removing all the extra stuff you don't need like transcript info etc

df_genenames <- merge(df_merged, refy_genes, by = "gene_id")

df_genenames[, 2:3] <- sapply(df_genenames[, 2:3], as.numeric)

df_averagereads <- aggregate(raw_counts ~ gene_id, df_genenames, mean)

df_genenames <- df_genenames[,c(1:4,12)]

df_genenames <- unique(df_genenames)

df_genenames <- merge(df_genenames, df_averagereads, by = "gene_id")

df_genenames <- df_genenames[,c(1,3:6)]

names(df_genenames)[5] <- "raw_counts"

#converting reads to tpk: follow the steps below:
#divide the number of reads for each transcript by its length (reads per kilobase - RPK)
#sum the RPK values and divide by 1 million to get a scaling factor
#divide the RPK values by the scaling factor to get the TPM

df_genenames$rpk <- df_genenames$raw_counts/df_genenames$length
scale_factor <- sum(df_genenames$rpk) / 1e6
df_genenames$tpm <- df_genenames$rpk / scale_factor

#saving the result, change the working directory and the output file name based on sample ID
saveRDS(df_genenames, "~/data/xenopus_RNA/C10.5/C10.5.3_tpm.RDS")

###############################
###RNA-Seq analysis with TPM###
###############################

#loading in all the data, again

setwd("~/data/xenopus_RNA/A10.5")
A10.5.1.tpm <- readRDS("A10.5.1_tpm.RDS")
A10.5.2.tpm <- readRDS("A10.5.2_tpm.RDS")
A10.5.3.tpm <- readRDS("A10.5.3_tpm.RDS")
A10.5.4.tpm <- readRDS("A10.5.4_tpm.RDS")

setwd("~/data/xenopus_RNA/A12")
A12.1.tpm <- readRDS("A12.1_tpm.RDS")
A12.2.tpm <- readRDS("A12.2_tpm.RDS")
A12.3.tpm <- readRDS("A12.3_tpm.RDS")

setwd("~/data/xenopus_RNA/A19")
A19.1.tpm <- readRDS("A19.1_tpm.RDS")
A19.2.tpm <- readRDS("A19.2_tpm.RDS")
A19.3.tpm <- readRDS("A19.3_tpm.RDS")
A19.4.tpm <- readRDS("A19.4_tpm.RDS")

setwd("~/data/xenopus_RNA/C10.5")
C10.5.1.tpm <- readRDS("C10.5.1_tpm.RDS")
C10.5.2.tpm <- readRDS("C10.5.2_tpm.RDS")
C10.5.3.tpm <- readRDS("C10.5.3_tpm.RDS")
C10.5.4.tpm <- readRDS("C10.5.4_tpm.RDS")

setwd("~/data/xenopus_RNA/C12")
C12.1.tpm <- readRDS("C12.1_tpm.RDS")
C12.2.tpm <- readRDS("C12.2_tpm.RDS")
C12.3.tpm <- readRDS("C12.3_tpm.RDS")

setwd("~/data/xenopus_RNA/C19")
C19.1.tpm <- readRDS("C19.1_tpm.RDS")
C19.2.tpm <- readRDS("C19.2_tpm.RDS")
C19.3.tpm <- readRDS("C19.3_tpm.RDS")
C19.4.tpm <- readRDS("C19.4_tpm.RDS")

setwd("~/data/xenopus_RNA/D10.5")
D10.5.1.tpm <- readRDS("D10.5.1_tpm.RDS")
D10.5.2.tpm <- readRDS("D10.5.2_tpm.RDS")
D10.5.3.tpm <- readRDS("D10.5.3_tpm.RDS")

setwd("~/data/xenopus_RNA/D12")
D12.1.tpm <- readRDS("D12.1_tpm.RDS")
D12.2.tpm <- readRDS("D12.2_tpm.RDS")
D12.3.tpm <- readRDS("D12.3_tpm.RDS")

setwd("~/data/xenopus_RNA/D19")
D19.1.tpm <- readRDS("D19.1_tpm.RDS")
D19.2.tpm <- readRDS("D19.2_tpm.RDS")
D19.3.tpm <- readRDS("D19.3_tpm.RDS")
D19.4.tpm <- readRDS("D19.4_tpm.RDS")

#############
#####PCA#####
#############

setwd("~/data/xenopus_RNA/PCA")

#for PCA need the gene names as columns, then the TPM of each sample as the rows, so doing that below

#here double checking that the order of each sample is the same
A10.5.1.order <- A10.5.1.tpm[c(4)] 
A10.5.2.order <- A10.5.2.tpm[c(4)] 
A10.5.3.order <- A10.5.3.tpm[c(4)] 
A10.5.4.order <- A10.5.4.tpm[c(4)] 

A12.1.order <- A12.1.tpm[c(4)] 
A12.2.order <- A12.2.tpm[c(4)] 
A12.3.order <- A12.3.tpm[c(4)] 

A19.1.order <- A19.1.tpm[c(4)] 
A19.2.order <- A19.2.tpm[c(4)] 
A19.3.order <- A19.3.tpm[c(4)] 
A19.4.order <- A19.4.tpm[c(4)] 

C10.5.1.order <- C10.5.1.tpm[c(4)] 
C10.5.2.order <- C10.5.2.tpm[c(4)] 
C10.5.3.order <- C10.5.3.tpm[c(4)] 
C10.5.4.order <- C10.5.4.tpm[c(4)] 

C12.1.order <- C12.1.tpm[c(4)] 
C12.2.order <- C12.2.tpm[c(4)] 
C12.3.order <- C12.3.tpm[c(4)] 

C19.1.order <- C19.1.tpm[c(4)] 
C19.2.order <- C19.2.tpm[c(4)] 
C19.3.order <- C19.3.tpm[c(4)] 
C19.4.order <- C19.4.tpm[c(4)] 

D10.5.1.order <- D10.5.1.tpm[c(4)] 
D10.5.2.order <- D10.5.2.tpm[c(4)] 
D10.5.3.order <- D10.5.3.tpm[c(4)] 

D12.1.order <- D12.1.tpm[c(4)] 
D12.2.order <- D12.2.tpm[c(4)] 
D12.3.order <- D12.3.tpm[c(4)] 

D19.1.order <- D19.1.tpm[c(4)] 
D19.2.order <- D19.2.tpm[c(4)] 
D19.3.order <- D19.3.tpm[c(4)] 
D19.4.order <- D19.4.tpm[c(4)]

all.groups.order <- cbind(A10.5.1.order, A10.5.2.order, A10.5.3.order, A10.5.4.order, A12.1.order, A12.2.order,
                          A12.3.order, A19.1.order, A19.2.order, A19.3.order, A19.4.order, D10.5.1.order, 
                          D10.5.2.order, D10.5.3.order, D12.1.order, D12.2.order, D12.3.order, D19.1.order,
                          D19.2.order, D19.3.order, D19.4.order)

#yes the order of each sample is the same
#reformating the data to be as we said it needs to be above, columns as genes, rows as tpm of each sample

A10.5.1.pca <- A10.5.1.tpm[c(7)] 
A10.5.1.pca <- t(A10.5.1.pca)
A10.5.2.pca <- A10.5.2.tpm[c(7)] 
A10.5.2.pca <- t(A10.5.2.pca)
A10.5.3.pca <- A10.5.3.tpm[c(7)] 
A10.5.3.pca <- t(A10.5.3.pca)
A10.5.4.pca <- A10.5.4.tpm[c(7)]
A10.5.4.pca <- t(A10.5.4.pca)

A12.1.pca <- A12.1.tpm[c(7)] 
A12.1.pca <- t(A12.1.pca)
A12.2.pca <- A12.2.tpm[c(7)] 
A12.2.pca <- t(A12.2.pca)
A12.3.pca <- A12.3.tpm[c(7)] 
A12.3.pca <- t(A12.3.pca)

A19.1.pca <- A19.1.tpm[c(7)] 
A19.1.pca <- t(A19.1.pca)
A19.2.pca <- A19.2.tpm[c(7)] 
A19.2.pca <- t(A19.2.pca)
A19.3.pca <- A19.3.tpm[c(7)] 
A19.3.pca <- t(A19.3.pca)
A19.4.pca <- A19.4.tpm[c(7)]
A19.4.pca <- t(A19.4.pca)

C10.5.1.pca <- C10.5.1.tpm[c(7)] 
C10.5.1.pca <- t(C10.5.1.pca)
C10.5.2.pca <- C10.5.2.tpm[c(7)] 
C10.5.2.pca <- t(C10.5.2.pca)
C10.5.3.pca <- C10.5.3.tpm[c(7)] 
C10.5.3.pca <- t(C10.5.3.pca)
C10.5.4.pca <- C10.5.4.tpm[c(7)]
C10.5.4.pca <- t(C10.5.4.pca)

C12.1.pca <- C12.1.tpm[c(7)] 
C12.1.pca <- t(C12.1.pca)
C12.2.pca <- C12.2.tpm[c(7)] 
C12.2.pca <- t(C12.2.pca)
C12.3.pca <- C12.3.tpm[c(7)] 
C12.3.pca <- t(C12.3.pca)

C19.1.pca <- C19.1.tpm[c(7)] 
C19.1.pca <- t(C19.1.pca)
C19.2.pca <- C19.2.tpm[c(7)] 
C19.2.pca <- t(C19.2.pca)
C19.3.pca <- C19.3.tpm[c(7)] 
C19.3.pca <- t(C19.3.pca)
C19.4.pca <- C19.4.tpm[c(7)]
C19.4.pca <- t(C19.4.pca)

D10.5.1.pca <- D10.5.1.tpm[c(7)] 
D10.5.1.pca <- t(D10.5.1.pca)
D10.5.2.pca <- D10.5.2.tpm[c(7)] 
D10.5.2.pca <- t(D10.5.2.pca)
D10.5.3.pca <- D10.5.3.tpm[c(7)] 
D10.5.3.pca <- t(D10.5.3.pca)

D12.1.pca <- D12.1.tpm[c(7)] 
D12.1.pca <- t(D12.1.pca)
D12.2.pca <- D12.2.tpm[c(7)] 
D12.2.pca <- t(D12.2.pca)
D12.3.pca <- D12.3.tpm[c(7)] 
D12.3.pca <- t(D12.3.pca)

D19.1.pca <- D19.1.tpm[c(7)] 
D19.1.pca <- t(D19.1.pca)
D19.2.pca <- D19.2.tpm[c(7)] 
D19.2.pca <- t(D19.2.pca)
D19.3.pca <- D19.3.tpm[c(7)] 
D19.3.pca <- t(D19.3.pca)
D19.4.pca <- D19.4.tpm[c(7)]
D19.4.pca <- t(D19.4.pca)

#number of samples: 4x A10.5, 3x A12, 4x A19 (11), 4x C10.5, 3x C12, 4x C19 (11), 3x D10.5, 3x D12, 4x D19
#total number: 32

genes.order <- A10.5.1.tpm[4]
genes.order <- t(genes.order)

PCA.all.groups <- matrix(data = NA, nrow = 32, ncol = ncol(genes.order))
colnames(PCA.all.groups) <- genes.order

sample.order <- c("A10.5-1", "A10.5-2", "A10.5-3", "A10.5-4", "A12-1", "A12-2", "A12-3", "A19-1",
                  "A19-2", "A19-3", "A19-4", "C10.5-1", "C10.5-2", "C10.5-3", "C10.5-4", "C12-1",
                  "C12-2", "C12-3", "C19-1", "C19-2", "C19-3", "C19-4", "D10.5-1", "D10.5-2",
                  "D10.5-3", "D12-1", "D12-2", "D12-3", "D19-1", "D19-2", "D19-3", "D19-4")

rownames(PCA.all.groups) <- sample.order

PCA.all.groups[1,] <- A10.5.1.pca
PCA.all.groups[2,] <- A10.5.2.pca
PCA.all.groups[3,] <- A10.5.3.pca
PCA.all.groups[4,] <- A10.5.4.pca

PCA.all.groups[5,] <- A12.1.pca
PCA.all.groups[6,] <- A12.2.pca
PCA.all.groups[7,] <- A12.3.pca

PCA.all.groups[8,] <- A19.1.pca
PCA.all.groups[9,] <- A19.2.pca
PCA.all.groups[10,] <- A19.3.pca
PCA.all.groups[11,] <- A19.4.pca

PCA.all.groups[12,] <- C10.5.1.pca
PCA.all.groups[13,] <- C10.5.2.pca
PCA.all.groups[14,] <- C10.5.3.pca
PCA.all.groups[15,] <- C10.5.4.pca

PCA.all.groups[16,] <- C12.1.pca
PCA.all.groups[17,] <- C12.2.pca
PCA.all.groups[18,] <- C12.3.pca

PCA.all.groups[19,] <- C19.1.pca
PCA.all.groups[20,] <- C19.2.pca
PCA.all.groups[21,] <- C19.3.pca
PCA.all.groups[22,] <- C19.4.pca

PCA.all.groups[23,] <- D10.5.1.pca
PCA.all.groups[24,] <- D10.5.2.pca
PCA.all.groups[25,] <- D10.5.3.pca

PCA.all.groups[26,] <- D12.1.pca
PCA.all.groups[27,] <- D12.2.pca
PCA.all.groups[28,] <- D12.3.pca

PCA.all.groups[29,] <- D19.1.pca
PCA.all.groups[30,] <- D19.2.pca
PCA.all.groups[31,] <- D19.3.pca
PCA.all.groups[32,] <- D19.4.pca

setwd("~/data/xenopus_RNA/PCA_Heatmap")
saveRDS(PCA.all.groups, "PCA.all.groups.RDS")

setwd("~/data/xenopus_RNA/PCA_Heatmap")
PCA.all.groups <- readRDS("PCA.all.groups.RDS")
PCA.all.groups <- as.data.frame(PCA.all.groups)

PCA.groups <-c(rep("A10.5", 4), rep("A12", 3), rep("A19", 4), rep("C10.5", 4),
               rep("C12", 3),  rep("C19", 4), rep("D10.5", 3), rep("D12", 3),rep("D19", 4))
PCA.groups <- as.factor(PCA.groups)

Treatment <- c(rep("Alcohol", 11), rep("Control", 11), rep("DEAB", 10))
Treatment <- as.factor(Treatment)

PCA.groups.all <-c(rep("A10.5", 4), rep("A12", 3), rep("A19", 4), rep("C10.5", 4),
               rep("C12", 3),  rep("C19", 4), rep("D10.5", 3), rep("D12", 3),rep("D19", 4))
PCA.groups.all <- as.factor(PCA.groups.all)

library(ggbiplot)

PCA.all.groups <- PCA.all.groups[ , which(apply(PCA.all.groups, 2, var) != 0)]

PCA.all.groups.comp <- prcomp(PCA.all.groups, center = TRUE, scale. = TRUE)

PCA.all <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                groups = PCA.groups.all, labels = rownames(PCA.all.groups)) 

PCA.all.no.labels <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                    groups = PCA.groups.all) + geom_point(aes(shape=factor(PCA.groups.all)))

PCA.all.no.labels <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                              groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups, shape=Treatment), size = 3)

PCA <- ggbiplot(PCA.all.groups.comp, ellipse=T, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(PCA.all.groups.comp),  
                groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups, shape=Treatment), size = 5) +  
  scale_color_manual(name="Developmental Stage", values=c("red2", "darkorange1", "coral4", "springgreen1", "green1", "darkgreen", "pink2", "deeppink1", "darkviolet")) +
  scale_shape_manual(name="Treatment", values=c(15,16,17))+
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))


#############
###Heatmap###
#############
setwd("~/data/xenopus_RNA/PCA_Heatmap")
PCA.all.groups <- readRDS("PCA.all.groups.RDS")

#for the heatmap we need to have the samples as the columns and the rows as genes and their tpm counts

heatmap.all.groups <- t(PCA.all.groups)
saveRDS(heatmap.all.groups, "heatmap.all.groups.RDS")

###Heatmap2###
library("gplots")

heatmap <- heatmap.2(heatmap.all.groups)

heat_Data_matrix <- heatmap.2(
  heatmap.all.groups,                            # Which data matrix to use
  col = redgreen(100),                      # This can be reversed with greenred(100) 
  Rowv=TRUE,
  Colv=TRUE,                                # FALSE to supresses the column dendrogram
  margins=c(9,9),                           # White space on the edge of the image
  dendrogram="both",                        # "both","row","column","none"
  scale="row",                             # Should the values be standardized by row, column or none
  symkey=FALSE,                             # Unknown
  
  #RowSideColors=gene.colors,                 # Adds the color bar on the side
  #ColSideColors=gene.colors,                # Adds the color bar on the top
  
  xlab = "Samples",                            # X label
  ylab = "Genes",                             # Y label
  #main = "BPA Heatmap",                              # main/title label
  key=TRUE,                                      # Add a legend
  keysize=0.5,                                   # Numeric indicating the size of the legend
  density.info="none",                           # Add frequency information
  trace="none",                                  # Unknown
  cexRow=2,                                    # Font size for the X Row labels
  cexCol=1                                    # Font size for the Y column labels
)

################
#####ANOVA######
################
#ok so we have two factors here, treatment and then developmental stage, what we need to do is compare the groups at the same stage that are 
#subjected to the different treatments (ex control vs alcohol vs DEAB at 10.5), and also compare the samples that are part of the same treatment
#group but at different developmental stages (ex alcohol10.5 vs alcohol12 vs alcohol19). So we need to do a one way anova that either takes the 
#treatment or the developmental stage as the factor in the comparison

##########################################
###Getting the Data in the Right Format###
##########################################
#need to create a masterfile where we have the gene_id, length, chx, then the sample values for the raw counts, rpk and tpm

setwd("~/data/xenopus_RNA/A10.5")

A10.5.1.tpm <- readRDS("A10.5.1_tpm.RDS")

bindy <- A10.5.1.tpm[,1:4]

setwd("~/data/xenopus_RNA")

directories <- list.files()
directories <- directories[-grep("edgeR", directories)]
directories <- directories[-grep("RDS", directories)]
directories <- directories[-grep("PCA", directories)]
directories <- directories[-grep("gtf", directories)]

for(directory in directories){
  subdirectory <- paste("~/data/xenopus_RNA/", directory)
  subdirectory <- gsub(" ", "", subdirectory)
  setwd(subdirectory)
  files <- list.files()
  files <- files[grep("RDS", files)]
    for(file in files){
    sample <- readRDS(file)
    sample <- sample[,5:7]
    sample_name <- file
    sample_name <- gsub("_tpm.RDS", "", sample_name)
    column_names <- names(sample)
    names(sample)[1] <- paste(sample_name, "_", column_names[1])
    names(sample)[2] <- paste(sample_name, "_", column_names[2])
    names(sample)[3] <- paste(sample_name, "_", column_names[3])
    names(sample) <- gsub('\\s+', '', names(sample))
    bindy <- cbind(bindy, sample)
    }
}

setwd("~/data/xenopus_RNA/ANOVA")

saveRDS(bindy, "ANOVA_masterfile.RDS")

###getting the sum of the tpk across all the samples to figure out which genes have low read counts###

setwd("~/data/xenopus_RNA/ANOVA")

ANOVA_masterfile <- readRDS("ANOVA_masterfile.RDS")

library(dplyr)
library(tidyr)
library(stringr)
library(data.table)

setDT(ANOVA_masterfile)[ , PK := .GRP, by = .(gene_id, length, Chx, gene_name)]
ANOVA_masterfile$PK <- paste("AA", ANOVA_masterfile$PK, "AA")
ANOVA_masterfile$PK <- gsub(" ", "", ANOVA_masterfile$PK)
ANOVA_masterfile <- ANOVA_masterfile[,c(102,1:101)]

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(ANOVA_masterfile, "ANOVA_masterfile.RDS")

#######################################
###Formatting the Data for the ANOVA###
#######################################

setwd("~/data/xenopus_RNA/PCA_Heatmap")

#PCA.all.groups <- readRDS("PCA.all.groups.RDS")
#ANOVA_masterfile <- as.data.frame(PCA.all.groups)

ANOVA_rows <- rownames(ANOVA_masterfile)

ANOVA_masterfile$sample_ID <- rep(NA)
ANOVA_masterfile$sample_ID <- ANOVA_rows

#identifying genes with 0 reads and dropping them
genes <- ANOVA_masterfile[,c(1,2,4,5)]
samples <- ANOVA_masterfile[,grep("_tpm", colnames(ANOVA_masterfile))]
samples <- subset(ANOVA_masterfile, select=samples)

genes_samples <- cbind(genes, samples)

genes_samples$sum <- rowSums(genes_samples[,5:36])
genes_samples <- genes_samples[!genes_samples$sum == 0,]

#making the ANOVA dataframe with the format:
#gene - sample - time - exposure - tpm <- for each sample

genes_samples <- genes_samples[,c(4:36)]

library(tidyverse)

#transposing dataframe based on gene names
Tgene_samples <- genes_samples %>%
  gather(key = "sample_number", value = "value", - gene_name) 

Tgene_samples$sample_number <- gsub(".tpm", "", Tgene_samples$sample_number)

#getting exposure groups
Tgene_samples$exposure <- substr(Tgene_samples$sample_number, 1, 1)

Tgene_samples$exposure[which(Tgene_samples$exposure == "A")] <- "Alcohol"
Tgene_samples$exposure[which(Tgene_samples$exposure == "C")] <- "Control"
Tgene_samples$exposure[which(Tgene_samples$exposure == "D")] <- "DEAB"

#getting developing stage
Tgene_samples$development_stage <- gsub("A", "",
                                        gsub("C", "",
                                             gsub("D", "", Tgene_samples$sample_number)))

Tgene_samples$development_stage <- substring(Tgene_samples$development_stag, 1, nchar(Tgene_samples$development_stage) - 2)

#getting replicate number
Tgene_samples$replicate <- str_sub(Tgene_samples$sample_number, 1, 1)

n_last <- 0                                # Specify number of characters to extract
Tgene_samples$replicate <-substr(Tgene_samples$sample_number, nchar(Tgene_samples$sample_number) - n_last, nchar(Tgene_samples$sample_number))

Tgene_samples <- Tgene_samples[,c(1,6,5,4,3)]
names(Tgene_samples)[5] <-"tpm"

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(Tgene_samples, "ANOVA_df.RDS")

############################################
###Running the ANOVA on the whole dataset###
############################################

#reload the data
setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS") #this dataframe has 40269 transcripts because we removed all of those that showed no variance previously (in the PCA step)

ANOVA_df$replicate <- as.factor(ANOVA_df$replicate )
ANOVA_df$development_stage <- as.factor(ANOVA_df$development_stage )
ANOVA_df$exposure <- as.factor(ANOVA_df$exposure )
ANOVA_df$gene_name <- as.factor(ANOVA_df$gene_name )

#doing anova on the whole dataframe by exposure and development stage vs tpm 
ANOVA_aov <-
  ANOVA_df %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure*development_stage, data = .)), #important! Put numerical data first in the aov, then categorical data, 
                                                                            #if you don't do this the code will crash
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

print(test)
saveRDS(ANOVA_aov, "ANOVA_aov.RDS")

#now we need to find the significant genes in the whole dataset and then slice those into separate anova tests based on exposure or development stage
#reload the data
setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_aov2 <- readRDS("ANOVA_aov.RDS")
ANOVA_aov2 <- na.omit(ANOVA_aov2)

#here splitting the analysis into two parts: one based on the same exposure but different development stages (ex A10.5 v A12 v A19) <- stage dataframes
#and one with different exposures but same developmental stage (ex A10.5 v C10.5 v D10.5) <- exposure dataframes

ANOVA_aov_exposure <- ANOVA_aov2[ANOVA_aov2$term == "exposure",]
ANOVA_aov_stage <- ANOVA_aov2[ANOVA_aov2$term == "development_stage",]
ANOVA_aov_stage_exposure <- ANOVA_aov2[ANOVA_aov2$term == "exposure:development_stage",]

ANOVA_aov_stage_exposure_merge <- ANOVA_aov_stage_exposure

colnames(ANOVA_aov_stage_exposure_merge) <- c("gene_name", "term_dev_stage", "df_dev_stage", "sum_sq_dev_stage", "mean_seq_dev_stage", 
                                              "statistic_dev_stage", "p.value_dev_stage")

ANOVA_aov_exposure <- merge(ANOVA_aov_exposure, ANOVA_aov_stage_exposure_merge, by = "gene_name")
ANOVA_aov_exposure <- ANOVA_aov_exposure[ANOVA_aov_exposure$p.value_dev_stage > 0.05,]

ANOVA_aov_stage <- merge(ANOVA_aov_stage, ANOVA_aov_stage_exposure_merge, by = "gene_name")
ANOVA_aov_stage <- ANOVA_aov_stage[ANOVA_aov_stage$p.value_dev_stage > 0.05,] 

setwd("~/data/xenopus_RNA/ANOVA")

saveRDS(ANOVA_aov_exposure, "ANOVA_aov_exposure.RDS")
write.csv(ANOVA_aov_exposure, "ANOVA_aov_exposure.csv")
saveRDS(ANOVA_aov_stage, "ANOVA_aov_stage.RDS")
write.csv(ANOVA_aov_stage, "ANOVA_aov_stage.csv")
saveRDS(ANOVA_aov_stage_exposure, "ANOVA_aov_stage_exposure.RDS")
write.csv(ANOVA_aov_stage_exposure, "ANOVA_aov_stage_exposure.csv")

#went to excel here to run multiple testing correction on the data, genes that passed BH is the one we're going to run with

#getting genes that passed BH
setwd("~/data/xenopus_RNA/ANOVA")

ANOVA_aov_stage_MTC <- read.csv("ANOVA_aov_stage_testcorrected.csv")

ANOVA_aov_exposure_MTC <- read.csv("ANOVA_aov_exposure_testcorrected.csv")

ANOVA_aov_stage_exposure_MTC <- read.csv("ANOVA_aov_stage_exposure_testcorrected.csv")

ANOVA_aov_stage_passedBH <- ANOVA_aov_stage_MTC[ANOVA_aov_stage_MTC$BH.Passed == 1,]

ANOVA_aov_exposure_passedBH <- ANOVA_aov_exposure_MTC[ANOVA_aov_exposure_MTC$BH.Passed == 1,]

ANOVA_aov_stage_exposure_passedBH <- ANOVA_aov_stage_exposure_MTC[ANOVA_aov_stage_exposure_MTC$BH.Passed == 1,]

saveRDS(ANOVA_aov_stage_passedBH, "ANOVA_aov_stage_passedBH.RDS")
saveRDS(ANOVA_aov_exposure_passedBH, "ANOVA_aov_exposure_passedBH.RDS")
saveRDS(ANOVA_aov_stage_exposure_passedBH, "ANOVA_aov_stage_exposure_passedBH.RDS")

#getting the significant genes from both comparisons to run anova on
setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS")

ANOVA_aov_stage_passedBH <- readRDS("ANOVA_aov_stage_passedBH.RDS")
ANOVA_aov_exposure_passedBH <- readRDS("ANOVA_aov_exposure_passedBH.RDS")

ANOVA_df_sig_genes_stage <- ANOVA_df[ANOVA_df$gene_name %in% ANOVA_aov_stage_passedBH$gene_name,]

ANOVA_df_sig_genes_exposure <- ANOVA_df[ANOVA_df$gene_name %in% ANOVA_aov_exposure_passedBH$gene_name,] #this guy is the one we will use for multiple test correction: number of tests: 27500 or 27500 x 3

ANOVA_df_sig_genes_stage$replicate <- as.factor(ANOVA_df_sig_genes_stage$replicate )
ANOVA_df_sig_genes_stage$development_stage <- as.factor(ANOVA_df_sig_genes_stage$development_stage )
ANOVA_df_sig_genes_stage$exposure <- as.factor(ANOVA_df_sig_genes_stage$exposure )
ANOVA_df_sig_genes_stage$gene_name <- as.factor(ANOVA_df_sig_genes_stage$gene_name )

ANOVA_df_sig_genes_exposure$replicate <- as.factor(ANOVA_df_sig_genes_exposure$replicate )
ANOVA_df_sig_genes_exposure$development_stage <- as.factor(ANOVA_df_sig_genes_exposure$development_stage )
ANOVA_df_sig_genes_exposure$exposure <- as.factor(ANOVA_df_sig_genes_exposure$exposure )
ANOVA_df_sig_genes_exposure$gene_name <- as.factor(ANOVA_df_sig_genes_exposure$gene_name )

#######################################
###Running ANOVAs on each comparison###
#######################################

####################################################
###exposure differences at specific stages ANOVAs###
####################################################

library(emmeans)
library(tidyverse)
library(dplyr)

#stage_subset <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name %in% c("LOC108704873", "pcgf1.L", "LOC108699412", "mycbp.S", "akirin1.S"),]

#grabbing all the genes to run the lsmeans on (emmeans)
genes <- as.vector(unique(ANOVA_df_sig_genes_exposure$gene_name))

bindy10.5 <- matrix(NA, nrow = 1, ncol = 16)
bindy12 <- matrix(NA, nrow = 1, ncol = 16)
bindy19 <- matrix(NA, nrow = 1, ncol = 16)

isStage10.5FirstRun <- TRUE
isStage12FirstRun <- TRUE
isStage19FirstRun <- TRUE
#colnames_bindy_super <- c("gene_name", "estimate_Alcohol - Control", "SE_Alcohol - Control", "df_Alcohol - Control", "t.ratio_Alcohol - Control", 
#                           "p.value_Alcohol - Control", "estimate_Alcohol - DEAB", "SE_Alcohol - DEAB", "df_Alcohol - DEAB", "t.ratio_Alcohol - DEAB",    
#                           "p.value_Alcohol - DEAB", "estimate_Control - DEAB", "SE_Control - DEAB", "df_Control - DEAB", "t.ratio_Control - DEAB",    
#                          "p.value_Control - DEAB")

#colnames(bindy) <- colnames_bindy_super

#anova for testing different exposures same stage
for(gene in genes){
  
  ################
  ###stage 10.5### 
  ################
  
  stage_subset_aov_gene <- ANOVA_df_sig_genes_exposure[ANOVA_df_sig_genes_exposure$gene_name == gene,]
  
  stage_subset_aov_gene_10.5 <- stage_subset_aov_gene[stage_subset_aov_gene$development_stage == 10.5, ]
  
  anova_results_stage <- aov(tpm ~ exposure, data = stage_subset_aov_gene_10.5)
  
  emmeans_res <- emmeans(anova_results_stage, "exposure")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]

  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStage10.5FirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindy10.5) <- colnames_bindy
    isStage10.5FirstRun <- FALSE
  }
  bindy10.5 <- rbind(bindy10.5, emmeans_output_exposure)
  
  ##############
  ###stage 12###
  ##############
  
  stage_subset_aov_gene_12 <- stage_subset_aov_gene[stage_subset_aov_gene$development_stage == 12, ]
  
  anova_results_stage <- aov(tpm ~ exposure, data = stage_subset_aov_gene_12)
  
  emmeans_res <- emmeans(anova_results_stage, "exposure")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]
  
  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStage12FirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindy12) <- colnames_bindy
    isStage12FirstRun <- FALSE
  }
  bindy12 <- rbind(bindy12, emmeans_output_exposure)
  
  ##############
  ###stage 19###
  ##############
  
  stage_subset_aov_gene_19 <- stage_subset_aov_gene[stage_subset_aov_gene$development_stage == 19, ]
  
  anova_results_stage <- aov(tpm ~ exposure, data = stage_subset_aov_gene_19)
  
  emmeans_res <- emmeans(anova_results_stage, "exposure")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]
  
  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStage19FirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindy19) <- colnames_bindy
    isStage19FirstRun <- FALSE
  }
  bindy19 <- rbind(bindy19, emmeans_output_exposure)
  
}

bindy10.5 <- na.omit(bindy10.5)
bindy12 <- na.omit(bindy12)
bindy19 <- na.omit(bindy19)

saveRDS(bindy10.5, "stage10.5_anova.RDS")
saveRDS(bindy12, "stage12_anova.RDS")
saveRDS(bindy19, "stage19_anova.RDS")

write.csv(bindy10.5, "stage10.5_anova.csv")
write.csv(bindy12, "stage12_anova.csv")
write.csv(bindy19, "stage19_anova.csv")

#########################################################
###Reading Back in the Multiple-Test Corrected Results###
#########################################################

#went to excel here to run multiple testing correction on the data, genes that passed BH is the one we're going to run with, and then we're reloading in that data here

setwd("~/data/xenopus_RNA/ANOVA")

stage10.5_anova_MTC <- read.csv("stage10.5_anova_testcorrected.csv")
stage12_anova_MTC <- read.csv("stage12_anova_testcorrected.csv")
stage19_anova_MTC <- read.csv("stage19_anova_testcorrected.csv")

##########################################################
###Getting the FC and Chromosomes Back in the Dataframe###
##########################################################

################
###Stage 10.5###
################
setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS")

#A10.5
A10.5 <- ANOVA_df[ANOVA_df$development_stage == "10.5",]
A10.5 <- A10.5[A10.5$exposure == "Alcohol",]

A10.5.1 <- A10.5[A10.5$replicate == "1",]
A10.5.2 <- A10.5[A10.5$replicate == "2",]
A10.5.3 <- A10.5[A10.5$replicate == "3",]
A10.5.4 <- A10.5[A10.5$replicate == "4",]

A10.5.tpm <- cbind(A10.5.1, A10.5.2, A10.5.3, A10.5.4)
A10.5.tpm <- A10.5.tpm[,c(1:5,10,15,20)]

A10.5.tpm$avg_tpm <- rowMeans(A10.5.tpm[,5:8])
  
#C10.5
C10.5 <- ANOVA_df[ANOVA_df$development_stage == "10.5",]
C10.5 <- C10.5[C10.5$exposure == "Control",]

C10.5.1 <- C10.5[C10.5$replicate == "1",]
C10.5.2 <- C10.5[C10.5$replicate == "2",]
C10.5.3 <- C10.5[C10.5$replicate == "3",]
C10.5.4 <- C10.5[C10.5$replicate == "4",]

C10.5.tpm <- cbind(C10.5.1, C10.5.2, C10.5.3, C10.5.4)
C10.5.tpm <- C10.5.tpm[,c(1:5,10,15,20)]

C10.5.tpm$avg_tpm <- rowMeans(C10.5.tpm[,5:8])

#D10.5 
D10.5 <- ANOVA_df[ANOVA_df$development_stage == "10.5",]
D10.5 <- D10.5[D10.5$exposure == "DEAB",]

D10.5.1 <- D10.5[D10.5$replicate == "1",]
D10.5.2 <- D10.5[D10.5$replicate == "2",]
D10.5.3 <- D10.5[D10.5$replicate == "3",]

D10.5.tpm <- cbind(D10.5.1, D10.5.2, D10.5.3)
D10.5.tpm <- D10.5.tpm[,c(1:5,10,15)]

D10.5.tpm$avg_tpm <- rowMeans(D10.5.tpm[,5:7])

stage10.5.avg.tpms <- cbind(A10.5.tpm, C10.5.tpm, D10.5.tpm)

stage10.5.avg.tpms <- stage10.5.avg.tpms[,c(1,9,18,26)]

names(stage10.5.avg.tpms)[2] <- "alcohol_avg_tpm"
names(stage10.5.avg.tpms)[3] <- "control_avg_tpm" 
names(stage10.5.avg.tpms)[4] <- "deab_avg_tpm" 

#calculating the fold log2(FC)
#alcohol vs control
stage10.5.avg.tpms$alcohol_control_FC <- log2(stage10.5.avg.tpms$alcohol_avg_tpm/stage10.5.avg.tpms$control_avg_tpm)

#alcohol vs deab
stage10.5.avg.tpms$alcohol_deab_FC <- log2(stage10.5.avg.tpms$alcohol_avg_tpm/stage10.5.avg.tpms$deab_avg_tpm)

#deab vs control
stage10.5.avg.tpms$deab_control_FC <- log2(stage10.5.avg.tpms$deab_avg_tpm/stage10.5.avg.tpms$control_avg_tpm)

#removing scientific notation
stage10.5.avg.tpms$alcohol_avg_tpm<- format(as.numeric(stage10.5.avg.tpms$alcohol_avg_tpm), scientific = FALSE)
stage10.5.avg.tpms$control_avg_tpm <- format(as.numeric(stage10.5.avg.tpms$control_avg_tpm), scientific = FALSE)
stage10.5.avg.tpms$deab_avg_tpm <- format(as.numeric(stage10.5.avg.tpms$deab_avg_tpm), scientific = FALSE)

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(stage10.5.avg.tpms, "stage10.5.avg.tpms.RDS")

##############
###Stage 12###
##############

setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS")

#A12
A12 <- ANOVA_df[ANOVA_df$development_stage == "12",]
A12 <- A12[A12$exposure == "Alcohol",]

A12.1 <- A12[A12$replicate == "1",]
A12.2 <- A12[A12$replicate == "2",]
A12.3 <- A12[A12$replicate == "3",]

A12.tpm <- cbind(A12.1, A12.2, A12.3)
A12.tpm <- A12.tpm[,c(1:5,10,15)]

A12.tpm$avg_tpm <- rowMeans(A12.tpm[,5:7])

#C12
C12 <- ANOVA_df[ANOVA_df$development_stage == "12",]
C12 <- C12[C12$exposure == "Control",]

C12.1 <- C12[C12$replicate == "1",]
C12.2 <- C12[C12$replicate == "2",]
C12.3 <- C12[C12$replicate == "3",]

C12.tpm <- cbind(C12.1, C12.2, C12.3)
C12.tpm <- C12.tpm[,c(1:5,10,15)]

C12.tpm$avg_tpm <- rowMeans(C12.tpm[,5:7])

#D12 
D12 <- ANOVA_df[ANOVA_df$development_stage == "12",]
D12 <- D12[D12$exposure == "DEAB",]

D12.1 <- D12[D12$replicate == "1",]
D12.2 <- D12[D12$replicate == "2",]
D12.3 <- D12[D12$replicate == "3",]

D12.tpm <- cbind(D12.1, D12.2, D12.3)
D12.tpm <- D12.tpm[,c(1:5,10,15)]

D12.tpm$avg_tpm <- rowMeans(D12.tpm[,5:7])

stage12.avg.tpms <- cbind(A12.tpm, C12.tpm, D12.tpm)

stage12.avg.tpms <- stage12.avg.tpms[,c(1,8,16,24)]

names(stage12.avg.tpms)[2] <- "alcohol_avg_tpm"
names(stage12.avg.tpms)[3] <- "control_avg_tpm" 
names(stage12.avg.tpms)[4] <- "deab_avg_tpm" 

#calculating the fold log2(FC)
#alcohol vs control
stage12.avg.tpms$alcohol_control_FC <- log2(stage12.avg.tpms$alcohol_avg_tpm/stage12.avg.tpms$control_avg_tpm)

#alcohol vs deab
stage12.avg.tpms$alcohol_deab_FC <- log2(stage12.avg.tpms$alcohol_avg_tpm/stage12.avg.tpms$deab_avg_tpm)

#deab vs control
stage12.avg.tpms$deab_control_FC <- log2(stage12.avg.tpms$deab_avg_tpm/stage12.avg.tpms$control_avg_tpm)

#removing scientific notation
stage12.avg.tpms$alcohol_avg_tpm<- format(as.numeric(stage12.avg.tpms$alcohol_avg_tpm), scientific = FALSE)
stage12.avg.tpms$control_avg_tpm <- format(as.numeric(stage12.avg.tpms$control_avg_tpm), scientific = FALSE)
stage12.avg.tpms$deab_avg_tpm <- format(as.numeric(stage12.avg.tpms$deab_avg_tpm), scientific = FALSE)

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(stage12.avg.tpms, "stage12.avg.tpms.RDS")

##############
###Stage 19###
##############

setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS")

#A19
A19 <- ANOVA_df[ANOVA_df$development_stage == "19",]
A19 <- A19[A19$exposure == "Alcohol",]

A19.1 <- A19[A19$replicate == "1",]
A19.2 <- A19[A19$replicate == "2",]
A19.3 <- A19[A19$replicate == "3",]
A19.4 <- A19[A19$replicate == "4",]

A19.tpm <- cbind(A19.1, A19.2, A19.3, A19.4)
A19.tpm <- A19.tpm[,c(1:5,10,15,20)]

A19.tpm$avg_tpm <- rowMeans(A19.tpm[,5:8])

#C19
C19 <- ANOVA_df[ANOVA_df$development_stage == "19",]
C19 <- C19[C19$exposure == "Control",]

C19.1 <- C19[C19$replicate == "1",]
C19.2 <- C19[C19$replicate == "2",]
C19.3 <- C19[C19$replicate == "3",]
C19.4 <- C19[C19$replicate == "4",]

C19.tpm <- cbind(C19.1, C19.2, C19.3, C19.4)
C19.tpm <- C19.tpm[,c(1:5,10,15,20)]

C19.tpm$avg_tpm <- rowMeans(C19.tpm[,5:8])

#D19 
D19 <- ANOVA_df[ANOVA_df$development_stage == "19",]
D19 <- D19[D19$exposure == "DEAB",]

D19.1 <- D19[D19$replicate == "1",]
D19.2 <- D19[D19$replicate == "2",]
D19.3 <- D19[D19$replicate == "3",]
D19.4 <- D19[D19$replicate == "4",]

D19.tpm <- cbind(D19.1, D19.2, D19.3, D19.4)
D19.tpm <- D19.tpm[,c(1:5,10,15,20)]

D19.tpm$avg_tpm <- rowMeans(D19.tpm[,5:8])

stage19.avg.tpms <- cbind(A19.tpm, C19.tpm, D19.tpm)

stage19.avg.tpms <- stage19.avg.tpms[,c(1,8,16,24)]

names(stage19.avg.tpms)[2] <- "alcohol_avg_tpm"
names(stage19.avg.tpms)[3] <- "control_avg_tpm" 
names(stage19.avg.tpms)[4] <- "deab_avg_tpm" 

#calculating the fold log2(FC)
#alcohol vs control
stage19.avg.tpms$alcohol_control_FC <- log2(stage19.avg.tpms$alcohol_avg_tpm/stage19.avg.tpms$control_avg_tpm)

#alcohol vs deab
stage19.avg.tpms$alcohol_deab_FC <- log2(stage19.avg.tpms$alcohol_avg_tpm/stage19.avg.tpms$deab_avg_tpm)

#deab vs control
stage19.avg.tpms$deab_control_FC <- log2(stage19.avg.tpms$deab_avg_tpm/stage19.avg.tpms$control_avg_tpm)

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(stage19.avg.tpms, "stage19.avg.tpms.RDS")

###############################################################
###Add the Chromosomes Fixing Infinite Values and NaN Values###
###############################################################

###############
###Stage10.5###
###############

#getting the list of chromosomes in the genes in the MTC anova results

#using A10.5.1 sample to get the list of gene names and their chromosomes
setwd("~/data/xenopus_RNA/A10.5")
A10.5.1.tpm <- readRDS("A10.5.1_tpm.RDS")

genes_and_chromosomes <- A10.5.1.tpm[,c(3,4)]

setwd("~/data/xenopus_RNA/ANOVA")
saveRDS(genes_and_chromosomes, "genes_and_chromosomes.RDS")

#for infinite values, set FC to highest max value rounded up, ex if highest is 3.8 set these values to 4
#for NaN, same idea, round up to highest values, if 0/0 then 0

setwd("~/data/xenopus_RNA/ANOVA")

stage10.5_anova_MTC <- read.csv("stage10.5_anova_testcorrected.csv")

#stage 10.5 alcohol vs control

alcohol.vs.control <- stage10.5_anova_MTC[,1:11]

stage10.5.avg.tpms.alcohol.control <- stage10.5.avg.tpms[stage10.5.avg.tpms$gene_name %in% alcohol.vs.control$gene_name,]

stage10.5.avg.tpms.alcohol.control <- stage10.5.avg.tpms.alcohol.control[order(match(stage10.5.avg.tpms.alcohol.control$gene_name, alcohol.vs.control$gene_name)), ]

stage10.5.avg.tpms.alcohol.control.max <- stage10.5.avg.tpms.alcohol.control[!stage10.5.avg.tpms.alcohol.control$alcohol_control_FC == Inf,]

stage10.5.avg.tpms.alcohol.control.max <- max(stage10.5.avg.tpms.alcohol.control.max$alcohol_control_FC)

stage10.5.avg.tpms.alcohol.control$alcohol_control_FC[stage10.5.avg.tpms.alcohol.control$alcohol_control_FC == Inf] <- 4
stage10.5.avg.tpms.alcohol.control$alcohol_control_FC[stage10.5.avg.tpms.alcohol.control$alcohol_control_FC == -Inf] <- 4

alcohol.vs.control <- cbind(alcohol.vs.control, stage10.5.avg.tpms.alcohol.control[,c(2,3,5)])

#putting in the gene names and chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.control$gene_name,]
alcohol.vs.control_chromosomes <- alcohol.vs.control_chromosomes[order(match(alcohol.vs.control_chromosomes$gene_name, alcohol.vs.control$gene_name)), ]

alcohol.vs.control <- cbind(alcohol.vs.control, alcohol.vs.control_chromosomes$Chx)

alcohol.vs.control <- alcohol.vs.control[,c(1,15,2:14)]
names(alcohol.vs.control)[2] <- "Chromosome"
alcohol.vs.control$Chromosome <- gsub("Chr","",as.character(alcohol.vs.control$Chromosome))

#removing scientific notation from control tpm
alcohol.vs.control$control_avg_tpm <- format(as.numeric(alcohol.vs.control$control_avg_tpm), scientific = FALSE)

#stage 10.5 alcohol vs deab

alcohol.vs.deab <- stage10.5_anova_MTC[,12:22]

stage10.5.avg.tpms.alcohol.deab <- stage10.5.avg.tpms[stage10.5.avg.tpms$gene_name %in% alcohol.vs.deab$gene_name,]

stage10.5.avg.tpms.alcohol.deab <- stage10.5.avg.tpms.alcohol.deab[order(match(stage10.5.avg.tpms.alcohol.deab$gene_name, alcohol.vs.deab$gene_name)), ]

stage10.5.avg.tpms.alcohol.deab.max <- stage10.5.avg.tpms.alcohol.deab[!stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf,]
stage10.5.avg.tpms.alcohol.deab.max <- na.omit(stage10.5.avg.tpms.alcohol.deab.max)

stage10.5.avg.tpms.alcohol.deab.max <- max(stage10.5.avg.tpms.alcohol.deab.max$alcohol_deab_FC)

stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC[stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf] <- 4
stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC[stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC == -Inf] <- 4
stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC[is.na(stage10.5.avg.tpms.alcohol.deab$alcohol_deab_FC)] <- 0

alcohol.vs.deab <- cbind(alcohol.vs.deab, stage10.5.avg.tpms.alcohol.deab[,c(2,4,6)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.deab_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.deab$gene_name,]
alcohol.vs.deab_chromosomes <- alcohol.vs.deab_chromosomes[order(match(alcohol.vs.deab_chromosomes$gene_name, alcohol.vs.deab$gene_name)), ]

alcohol.vs.deab <- cbind(alcohol.vs.deab, alcohol.vs.deab_chromosomes$Chx)

alcohol.vs.deab <- alcohol.vs.deab[,c(1,15,2:14)]
names(alcohol.vs.deab)[2] <- "Chromosome"
alcohol.vs.deab$Chromosome <- gsub("Chr","",as.character(alcohol.vs.deab$Chromosome))

#stage 10.5 deab vs control

deab.vs.control <- stage10.5_anova_MTC[,23:33]

stage10.5.avg.tpms.deab.control <- stage10.5.avg.tpms[stage10.5.avg.tpms$gene_name %in% deab.vs.control$gene_name,]

stage10.5.avg.tpms.deab.control <- stage10.5.avg.tpms.deab.control[order(match(stage10.5.avg.tpms.deab.control$gene_name, deab.vs.control$gene_name)), ]

stage10.5.avg.tpms.deab.control.max <- stage10.5.avg.tpms.deab.control[!stage10.5.avg.tpms.deab.control$deab_control_FC == Inf,]

stage10.5.avg.tpms.deab.control.max <- max(stage10.5.avg.tpms.deab.control.max$deab_control_FC)

stage10.5.avg.tpms.deab.control$deab_control_FC[stage10.5.avg.tpms.deab.control$deab_control_FC == Inf] <- 4
stage10.5.avg.tpms.deab.control$deab_control_FC[stage10.5.avg.tpms.deab.control$deab_control_FC == -Inf] <- 4

deab.vs.control <- cbind(deab.vs.control, stage10.5.avg.tpms.deab.control[,c(4,3,7)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

deab.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% deab.vs.control$gene_name,]
deab.vs.control_chromosomes <- deab.vs.control_chromosomes[order(match(deab.vs.control_chromosomes$gene_name, deab.vs.control$gene_name)), ]

deab.vs.control <- cbind(deab.vs.control, deab.vs.control_chromosomes$Chx)

deab.vs.control <- deab.vs.control[,c(1,15,2:14)]
names(deab.vs.control)[2] <- "Chromosome"
deab.vs.control$Chromosome <- gsub("Chr","",as.character(deab.vs.control$Chromosome))

#removing scientific notation from control tpm
deab.vs.control$control_avg_tpm <- format(as.numeric(deab.vs.control$control_avg_tpm), scientific = FALSE)

#putting the dataframe back together

stage10.5_anova_MTC_FC_chx <- cbind(alcohol.vs.control, alcohol.vs.deab, deab.vs.control)

setwd("~/data/xenopus_RNA/ANOVA")
write.csv(stage10.5_anova_MTC_FC_chx, "stage10.5_anova_MTC_FC_chx.csv")
saveRDS(stage10.5_anova_MTC_FC_chx, "stage10.5_anova_MTC_FC_chx.RDS")

###############
###Stage12###
###############

#for infinite values, set FC to highest max value rounded up, ex if highest is 3.8 set these values to 4
#for NaN, same idea, round up to highest values, if 0/0 then 0

setwd("~/data/xenopus_RNA/ANOVA")

stage12_anova_MTC <- read.csv("stage12_anova_testcorrected.csv")

#stage 12 alcohol vs control

alcohol.vs.control <- stage12_anova_MTC[,1:11]

stage12.avg.tpms.alcohol.control <- stage12.avg.tpms[stage12.avg.tpms$gene_name %in% alcohol.vs.control$gene_name,]

stage12.avg.tpms.alcohol.control <- stage12.avg.tpms.alcohol.control[order(match(stage12.avg.tpms.alcohol.control$gene_name, alcohol.vs.control$gene_name)), ]

stage12.avg.tpms.alcohol.control.max <- stage12.avg.tpms.alcohol.control[!stage12.avg.tpms.alcohol.control$alcohol_control_FC == Inf,]
stage12.avg.tpms.alcohol.control.max <- na.omit(stage12.avg.tpms.alcohol.control.max)

stage12.avg.tpms.alcohol.control.max <- max(stage12.avg.tpms.alcohol.control.max$alcohol_control_FC)

stage12.avg.tpms.alcohol.control$alcohol_control_FC[stage12.avg.tpms.alcohol.control$alcohol_control_FC == Inf] <- 5
stage12.avg.tpms.alcohol.control$alcohol_control_FC[stage12.avg.tpms.alcohol.control$alcohol_control_FC == -Inf] <- 5
stage12.avg.tpms.alcohol.control$alcohol_control_FC[is.na(stage12.avg.tpms.alcohol.control$alcohol_control_FC)] <- 0

alcohol.vs.control <- cbind(alcohol.vs.control, stage12.avg.tpms.alcohol.control[,c(2,3,5)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.control$gene_name,]
alcohol.vs.control_chromosomes <- alcohol.vs.control_chromosomes[order(match(alcohol.vs.control_chromosomes$gene_name, alcohol.vs.control$gene_name)), ]

alcohol.vs.control <- cbind(alcohol.vs.control, alcohol.vs.control_chromosomes$Chx)

alcohol.vs.control <- alcohol.vs.control[,c(1,15,2:14)]
names(alcohol.vs.control)[2] <- "Chromosome"
alcohol.vs.control$Chromosome <- gsub("Chr","",as.character(alcohol.vs.control$Chromosome))

#stage 12 alcohol vs deab

alcohol.vs.deab <- stage12_anova_MTC[,12:22]

stage12.avg.tpms.alcohol.deab <- stage12.avg.tpms[stage12.avg.tpms$gene_name %in% alcohol.vs.deab$gene_name,]

stage12.avg.tpms.alcohol.deab <- stage12.avg.tpms.alcohol.deab[order(match(stage12.avg.tpms.alcohol.deab$gene_name, alcohol.vs.deab$gene_name)), ]

stage12.avg.tpms.alcohol.deab.max <- stage12.avg.tpms.alcohol.deab[!stage12.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf,]
stage12.avg.tpms.alcohol.deab.max <- na.omit(stage12.avg.tpms.alcohol.deab.max)

stage12.avg.tpms.alcohol.deab.max <- max(stage12.avg.tpms.alcohol.deab.max$alcohol_deab_FC)

stage12.avg.tpms.alcohol.deab$alcohol_deab_FC[stage12.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf] <- 5
stage12.avg.tpms.alcohol.deab$alcohol_deab_FC[stage12.avg.tpms.alcohol.deab$alcohol_deab_FC == -Inf] <- 5
stage12.avg.tpms.alcohol.deab$alcohol_deab_FC[is.na(stage12.avg.tpms.alcohol.deab$alcohol_deab_FC)] <- 0

alcohol.vs.deab <- cbind(alcohol.vs.deab, stage12.avg.tpms.alcohol.deab[,c(2,4,6)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.deab_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.deab$gene_name,]
alcohol.vs.deab_chromosomes <- alcohol.vs.deab_chromosomes[order(match(alcohol.vs.deab_chromosomes$gene_name, alcohol.vs.deab$gene_name)), ]

alcohol.vs.deab <- cbind(alcohol.vs.deab, alcohol.vs.deab_chromosomes$Chx)

alcohol.vs.deab <- alcohol.vs.deab[,c(1,15,2:14)]
names(alcohol.vs.deab)[2] <- "Chromosome"
alcohol.vs.deab$Chromosome <- gsub("Chr","",as.character(alcohol.vs.deab$Chromosome))

#stage 12 deab vs control

deab.vs.control <- stage12_anova_MTC[,23:33]

stage12.avg.tpms.deab.control <- stage12.avg.tpms[stage12.avg.tpms$gene_name %in% deab.vs.control$gene_name,]

stage12.avg.tpms.deab.control <- stage12.avg.tpms.deab.control[order(match(stage12.avg.tpms.deab.control$gene_name, deab.vs.control$gene_name)), ]

stage12.avg.tpms.deab.control.max <- stage12.avg.tpms.deab.control[!stage12.avg.tpms.deab.control$deab_control_FC == Inf,]
stage12.avg.tpms.deab.control.max <- na.omit(stage12.avg.tpms.deab.control.max)

stage12.avg.tpms.deab.control.max <- max(stage12.avg.tpms.deab.control.max$deab_control_FC)

stage12.avg.tpms.deab.control$deab_control_FC[stage12.avg.tpms.deab.control$deab_control_FC == Inf] <- 3
stage12.avg.tpms.deab.control$deab_control_FC[stage12.avg.tpms.deab.control$deab_control_FC == -Inf] <- 3
stage12.avg.tpms.deab.control$deab_control_FC[is.na(stage12.avg.tpms.deab.control$deab_control_FC)] <- 0

deab.vs.control <- cbind(deab.vs.control, stage12.avg.tpms.deab.control[,c(4,3,7)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

deab.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% deab.vs.control$gene_name,]
deab.vs.control_chromosomes <- deab.vs.control_chromosomes[order(match(deab.vs.control_chromosomes$gene_name, deab.vs.control$gene_name)), ]

deab.vs.control <- cbind(deab.vs.control, deab.vs.control_chromosomes$Chx)

deab.vs.control <- deab.vs.control[,c(1,15,2:14)]
names(deab.vs.control)[2] <- "Chromosome"
deab.vs.control$Chromosome <- gsub("Chr","",as.character(deab.vs.control$Chromosome))

#putting the dataframe back together

stage12_anova_MTC_FC_chx <- cbind(alcohol.vs.control, alcohol.vs.deab, deab.vs.control)

setwd("~/data/xenopus_RNA/ANOVA")
write.csv(stage12_anova_MTC_FC_chx, "stage12_anova_MTC_FC_chx.csv")
saveRDS(stage12_anova_MTC_FC_chx, "stage12_anova_MTC_FC_chx.RDS")

###############
###Stage19###
###############

#for infinite values, set FC to highest max value rounded up, ex if highest is 3.8 set these values to 4
#for NaN, same idea, round up to highest values, if 0/0 then 0

setwd("~/data/xenopus_RNA/ANOVA")

stage19_anova_MTC <- read.csv("stage19_anova_testcorrected.csv")

#stage 19 alcohol vs control

alcohol.vs.control <- stage19_anova_MTC[,1:11]

stage19.avg.tpms.alcohol.control <- stage19.avg.tpms[stage19.avg.tpms$gene_name %in% alcohol.vs.control$gene_name,]

stage19.avg.tpms.alcohol.control <- stage19.avg.tpms.alcohol.control[order(match(stage19.avg.tpms.alcohol.control$gene_name, alcohol.vs.control$gene_name)), ]

stage19.avg.tpms.alcohol.control.max <- stage19.avg.tpms.alcohol.control[!stage19.avg.tpms.alcohol.control$alcohol_control_FC == Inf,]
stage19.avg.tpms.alcohol.control.max <- na.omit(stage19.avg.tpms.alcohol.control.max)

stage19.avg.tpms.alcohol.control.max <- max(stage19.avg.tpms.alcohol.control.max$alcohol_control_FC)

stage19.avg.tpms.alcohol.control$alcohol_control_FC[stage19.avg.tpms.alcohol.control$alcohol_control_FC == Inf] <- 4
stage19.avg.tpms.alcohol.control$alcohol_control_FC[stage19.avg.tpms.alcohol.control$alcohol_control_FC == -Inf] <- 4
stage19.avg.tpms.alcohol.control$alcohol_control_FC[is.na(stage19.avg.tpms.alcohol.control$alcohol_control_FC)] <- 0

alcohol.vs.control <- cbind(alcohol.vs.control, stage19.avg.tpms.alcohol.control[,c(2,3,5)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.control$gene_name,]
alcohol.vs.control_chromosomes <- alcohol.vs.control_chromosomes[order(match(alcohol.vs.control_chromosomes$gene_name, alcohol.vs.control$gene_name)), ]

alcohol.vs.control <- cbind(alcohol.vs.control, alcohol.vs.control_chromosomes$Chx)

alcohol.vs.control <- alcohol.vs.control[,c(1,15,2:14)]
names(alcohol.vs.control)[2] <- "Chromosome"
alcohol.vs.control$Chromosome <- gsub("Chr","",as.character(alcohol.vs.control$Chromosome))

#stage 19 alcohol vs deab

alcohol.vs.deab <- stage19_anova_MTC[,12:22]

stage19.avg.tpms.alcohol.deab <- stage19.avg.tpms[stage19.avg.tpms$gene_name %in% alcohol.vs.deab$gene_name,]

stage19.avg.tpms.alcohol.deab <- stage19.avg.tpms.alcohol.deab[order(match(stage19.avg.tpms.alcohol.deab$gene_name, alcohol.vs.deab$gene_name)), ]

stage19.avg.tpms.alcohol.deab.max <- stage19.avg.tpms.alcohol.deab[!stage19.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf,]
stage19.avg.tpms.alcohol.deab.max <- na.omit(stage19.avg.tpms.alcohol.deab.max)

stage19.avg.tpms.alcohol.deab.max <- max(stage19.avg.tpms.alcohol.deab.max$alcohol_deab_FC)

stage19.avg.tpms.alcohol.deab$alcohol_deab_FC[stage19.avg.tpms.alcohol.deab$alcohol_deab_FC == Inf] <- 5
stage19.avg.tpms.alcohol.deab$alcohol_deab_FC[stage19.avg.tpms.alcohol.deab$alcohol_deab_FC == -Inf] <- 5
stage19.avg.tpms.alcohol.deab$alcohol_deab_FC[is.na(stage19.avg.tpms.alcohol.deab$alcohol_deab_FC)] <- 0

alcohol.vs.deab <- cbind(alcohol.vs.deab, stage19.avg.tpms.alcohol.deab[,c(2,4,6)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

alcohol.vs.deab_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% alcohol.vs.deab$gene_name,]
alcohol.vs.deab_chromosomes <- alcohol.vs.deab_chromosomes[order(match(alcohol.vs.deab_chromosomes$gene_name, alcohol.vs.deab$gene_name)), ]

alcohol.vs.deab <- cbind(alcohol.vs.deab, alcohol.vs.deab_chromosomes$Chx)

alcohol.vs.deab <- alcohol.vs.deab[,c(1,15,2:14)]
names(alcohol.vs.deab)[2] <- "Chromosome"
alcohol.vs.deab$Chromosome <- gsub("Chr","",as.character(alcohol.vs.deab$Chromosome))

#stage 19 deab vs control

deab.vs.control <- stage19_anova_MTC[,23:33]

stage19.avg.tpms.deab.control <- stage19.avg.tpms[stage19.avg.tpms$gene_name %in% deab.vs.control$gene_name,]

stage19.avg.tpms.deab.control <- stage19.avg.tpms.deab.control[order(match(stage19.avg.tpms.deab.control$gene_name, deab.vs.control$gene_name)), ]

stage19.avg.tpms.deab.control.max <- stage19.avg.tpms.deab.control[!stage19.avg.tpms.deab.control$deab_control_FC == Inf,]
stage19.avg.tpms.deab.control.max <- na.omit(stage19.avg.tpms.deab.control.max)

stage19.avg.tpms.deab.control.max <- max(stage19.avg.tpms.deab.control.max$deab_control_FC)

stage19.avg.tpms.deab.control$deab_control_FC[stage19.avg.tpms.deab.control$deab_control_FC == Inf] <- 4
stage19.avg.tpms.deab.control$deab_control_FC[stage19.avg.tpms.deab.control$deab_control_FC == -Inf] <- 4
stage19.avg.tpms.deab.control$deab_control_FC[is.na(stage19.avg.tpms.deab.control$deab_control_FC)] <- 0

deab.vs.control <- cbind(deab.vs.control, stage19.avg.tpms.deab.control[,c(4,3,7)])

#putting in the chromosomes

setwd("~/data/xenopus_RNA/ANOVA")
genes_and_chromosomes <- readRDS("genes_and_chromosomes.RDS")

deab.vs.control_chromosomes <- genes_and_chromosomes[genes_and_chromosomes$gene_name %in% deab.vs.control$gene_name,]
deab.vs.control_chromosomes <- deab.vs.control_chromosomes[order(match(deab.vs.control_chromosomes$gene_name, deab.vs.control$gene_name)), ]

deab.vs.control <- cbind(deab.vs.control, deab.vs.control_chromosomes$Chx)

deab.vs.control <- deab.vs.control[,c(1,15,2:14)]
names(deab.vs.control)[2] <- "Chromosome"
deab.vs.control$Chromosome <- gsub("Chr","",as.character(deab.vs.control$Chromosome))

#putting the dataframe back together

stage19_anova_MTC_FC_chx <- cbind(alcohol.vs.control, alcohol.vs.deab, deab.vs.control)

setwd("~/data/xenopus_RNA/ANOVA")
write.csv(stage19_anova_MTC_FC_chx, "stage19_anova_MTC_FC_chx.csv")
saveRDS(stage19_anova_MTC_FC_chx, "stage19_anova_MTC_FC_chx.RDS")

###################################################
###stage differences at the same exposure ANOVAs###
###################################################

library(emmeans)
library(tidyverse)
library(dplyr)

#stage_subset <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name %in% c("LOC108704873", "pcgf1.L", "LOC108699412", "mycbp.S", "akirin1.S"),]

#grabbing all the genes to run the lsmeans on (emmeans)
genes <- as.vector(unique(ANOVA_df_sig_genes_stage$gene_name))

bindyalcohol <- matrix(NA, nrow = 1, ncol = 16)
bindycontrol <- matrix(NA, nrow = 1, ncol = 16)
bindydeab <- matrix(NA, nrow = 1, ncol = 16)

isStageAlcoholFirstRun <- TRUE
isStageControlFirstRun <- TRUE
isStageDEABFirstRun <- TRUE
#colnames_bindy_super <- c("gene_name", "estimate_Alcohol - Control", "SE_Alcohol - Control", "df_Alcohol - Control", "t.ratio_Alcohol - Control", 
#                           "p.value_Alcohol - Control", "estimate_Alcohol - DEAB", "SE_Alcohol - DEAB", "df_Alcohol - DEAB", "t.ratio_Alcohol - DEAB",    
#                           "p.value_Alcohol - DEAB", "estimate_Control - DEAB", "SE_Control - DEAB", "df_Control - DEAB", "t.ratio_Control - DEAB",    
#                          "p.value_Control - DEAB")

#colnames(bindy) <- colnames_bindy_super

#anova for testing different exposures same stage
for(gene in genes){
  
  #############
  ###alcohol### 
  #############
  
  stage_subset_aov_gene <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name == gene,]
  
  stage_subset_aov_gene_alcohol <- stage_subset_aov_gene[stage_subset_aov_gene$exposure == "Alcohol", ]
  
  anova_results_exposure <- aov(tpm ~ development_stage, data = stage_subset_aov_gene_alcohol)
  
  emmeans_res <- emmeans(anova_results_exposure, "development_stage")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]
  
  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStageAlcoholFirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindyalcohol) <- colnames_bindy
    isStageAlcoholFirstRun <- FALSE
  }
  bindyalcohol <- rbind(bindyalcohol, emmeans_output_exposure)
  
  #############
  ###control### 
  #############
  
  stage_subset_aov_gene <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name == gene,]
  
  stage_subset_aov_gene_control <- stage_subset_aov_gene[stage_subset_aov_gene$exposure == "Control", ]
  
  anova_results_exposure <- aov(tpm ~ development_stage, data = stage_subset_aov_gene_control)
  
  emmeans_res <- emmeans(anova_results_exposure, "development_stage")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]
  
  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStageControlFirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindycontrol) <- colnames_bindy
    isStageControlFirstRun <- FALSE
  }
  bindycontrol <- rbind(bindycontrol, emmeans_output_exposure)
  
  ##########
  ###deab### 
  ##########
  
  stage_subset_aov_gene <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name == gene,]
  
  stage_subset_aov_gene_DEAB <- stage_subset_aov_gene[stage_subset_aov_gene$exposure == "DEAB", ]
  
  anova_results_exposure <- aov(tpm ~ development_stage, data = stage_subset_aov_gene_DEAB)
  
  emmeans_res <- emmeans(anova_results_exposure, "development_stage")
  test_res <- pairs(emmeans_res)
  test_res <- as.data.frame(test_res)
  
  row1 <- test_res[1,]
  comparison1 <- row1[1,1]
  colnames(row1) <- paste(colnames(row1), comparison1, sep="_")
  row1$gene_name <- gene
  row1 <- row1[,c(7,2:6)]
  
  row2 <- test_res[2,]
  comparison2 <- row2[1,1]
  colnames(row2) <- paste(colnames(row2), comparison2, sep="_")
  row2 <- row2[,2:6]
  
  row3 <- test_res[3,]
  comparison3 <- row3[1,1]
  colnames(row3) <- paste(colnames(row3), comparison3, sep="_")
  row3 <- row3[,2:6]
  
  emmeans_output_exposure <- cbind(row1, row2, row3)
  
  if(isStageDEABFirstRun == TRUE) {
    colnames_bindy <- colnames(emmeans_output_exposure)
    colnames(bindydeab) <- colnames_bindy
    isStageDEABFirstRun <- FALSE
  }
  bindydeab <- rbind(bindydeab, emmeans_output_exposure)
  
}

saveRDS(bindyalcohol, "alcohol_anova.RDS")
saveRDS(bindycontrol, "control_anova.RDS")
saveRDS(bindydeab, "deab_anova.RDS")

write.csv(bindyalcohol, "bindyalcohol.csv")
write.csv(bindycontrol, "bindycontrol.csv")
write.csv(bindydeab, "bindydeab.csv")

alcohol_anova_MTC <- read.csv("alcohol_anova_testcorrected.csv")
control_anova_MTC <- read.csv("control_anova_testcorrected.csv")
deab_anova_MTC <- read.csv("deab_anova_testcorrected.csv")

##########################################################
###Getting the FC and Chromosomes Back in the Dataframe###
##########################################################

###############################################################
###Add the Chromosomes Fixing Infinite Values and NaN Values###
###############################################################


####################
###OLD CODE BELOW###
####################

################################################################
###ANOVA loop for exposure differences at the same time point###
################################################################


#grabbing all the genes to run the lsmeans on (emmeans)
genes <- unique(ANOVA_df_sig_genes_exposure$gene_name)
genes <- as.data.frame(genes)

#anova for testing different stages same exposure
for(gene in genes){
  stage_subset_aov_gene <- ANOVA_df_sig_genes_exposure[ANOVA_df_sig_genes_exposure$gene_name == gene,]
  
  anova_results_stage <- aov(tpm ~ development_stage, data = stage_subset_aov_gene)
  print(paste("gene", gene, ":"))
  
  emmeans_res <- emmeans(anova_results_stage, "development_stage")
  test_res <- test(emmeans_res)
  print(test_res$p.value)
}

stage_subset_anova <-
  stage10.5_subset_sig_genes %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         anova_result = map(fit, summary),
         lsmeans_raw = map(fit[1], lsmeans),
         lsmeans_res = map(lsmeans_raw, pluck(1)),
         lsmeans = map(lsmeans_res, as.data.frame),
         model_tidy = map(fit, broom::tidy)) 

comparison_aov <- 
  comparison %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)), 
         #When running aov, make sure the numberical data is first (tpm) and then categorical data (factor), if you don't do this the code will crash
         anova_result = map(fit, summary), #map runs a function over a whole nested data
         tukey_raw = map(fit[1], TukeyHSD), #getting the p-value per group comparison from the anova via Post-Hoc analysis
         tukey_res = map(tukey_raw, pluck(1)), #grabbing the p-value specifically
         tukey = map(tukey_res, as.data.frame), #turning the nested tukey object into a dataframe
         model_tidy = map(fit, broom::tidy)) #cleaning up the anova_result data

rownames_lsmeans <- rownames(stage10.5_subset_anova[[7]][[1]])

lsmeans_columns <- 
  stage10.5_subset_anova %>%
  select(gene_name, lsmeans) %>%
  unnest(cols = c(lsmeans))

lsmeans1 = lsmeans_columns[seq(1, nrow(lsmeans_columns), 3), ]
lsmeans1_comparison <- rownames_lsmeans[1]
colnames(lsmeans1) <- paste(colnames(lsmeans1), lsmeans1_comparison, sep="_")
names(lsmeans1)[1] <- "gene_name"

lsmeans2 = lsmeans_columns[seq(2, nrow(lsmeans_columns), 3), ]
lsmeans2_comparison <- rownames_lsmeans[2]
colnames(lsmeans2) <- paste(colnames(lsmeans2), lsmeans2_comparison, sep="_")
names(lsmeans2)[1] <- "gene_name"

lsmeans3 = lsmeans_columns[seq(3, nrow(lsmeans_columns), 3), ]
lsmeans3_comparison <- rownames_lsmeans[3]
colnames(lsmeans3) <- paste(colnames(lsmeans3), lsmeans3_comparison, sep="_")
names(lsmeans3)[1] <- "gene_name"

df_list <- list(stage10.5_subset_anova, lsmeans1, lsmeans2, lsmeans3)   

stage10.5_subset_anova <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 

anova_overall <- 
  stage10.5_subset_anova %>%
  select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy)) 

tested_factor = anova_overall[seq(1, nrow(anova_overall), 2), ]
tested_factor_title <- unique(tested_factor$term)
colnames(tested_factor) <- paste(colnames(tested_factor), tested_factor_title, sep="_")
names(tested_factor)[1] <- "gene_name"

residual_factor = anova_overall[seq(2, nrow(anova_overall), 2), ]
residual_factor_title <- unique(residual_factor$term)
colnames(residual_factor) <- paste(colnames(residual_factor), residual_factor_title, sep="_")
names(residual_factor)[1] <- "gene_name"

df_list <- list(stage10.5_subset_anova, tested_factor, residual_factor)   
stage10.5_subset_anova <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 

stage10.5_subset_anova <- stage10.5_subset_anova[,c(1,9:32)]

stage10.5_subset_anova <-
  stage10.5_subset %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         anova_result = map(fit, summary),
         tukey_raw = map(fit[1], TukeyHSD),
         tukey_res = map(tukey_raw, pluck(1)),
         tukey = map(tukey_res, as.data.frame),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy, tukey) %>%
  unnest(cols = c(model_tidy ) ) %>%
  unnest(cols = c(tukey))


test2 <- test[1,]
rowz <- rownames(test2)
columz <- names(test2)
new_columnz <- paste(columz, rowz)
colnames(test2) <- new_columnz

test3 <- test[2,]
rowz <- rownames(test3)
columz <- names(test3)
new_columnz <- paste(columz, rowz)
colnames(test3) <- new_columnz

test4 <- test[3,]
rowz <- rownames(test4)
columz <- names(test4)
new_columnz <- paste(columz, rowz)
colnames(test4) <- new_columnz

#getting the various comparisons we need with only the significant genes included
stage10.5 <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$development_stage == "10.5",]
stage12 <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$development_stage == "12",]
stage19 <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$development_stage == "19",]

alcohol_exposure <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$exposure == "Alcohol",]
control_exposure <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$exposure == "Control",]
deab_exposure <- ANOVA_df_sig_genes[ANOVA_df_sig_genes$exposure == "DEAB",]

stage10.5_subset <- ANOVA_df_sig_genes_stage[ANOVA_df_sig_genes_stage$gene_name %in% c("LOC108704873", "pcgf1.L", "LOC108699412", "mycbp.S", "akirin1.S"),]

#getting the list of files
setwd("~/data/xenopus_RNA/ANOVA")
files <- list.files()
files <- files[grep("sig_genes", files)]
files <- files[grep("stage", files)]
files <- files[-grep("subset", files)]

comparison <- stage10.5_subset_sig_genes

#running the anova on each comparison on the genes with a p-value < 0.05 from the overall anova
for(file in files){
  comparison <- readRDS(file)
  comparison_aov <- 
    comparison %>%
    group_by(gene_name) %>%
    nest() %>%
    mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)), 
           #When running aov, make sure the numberical data is first (tpm) and then categorical data (factor), if you don't do this the code will crash
           anova_result = map(fit, summary), #map runs a function over a whole nested data
           tukey_raw = map(fit[1], TukeyHSD), #getting the p-value per group comparison from the anova via Post-Hoc analysis
           tukey_res = map(tukey_raw, pluck(1)), #grabbing the p-value specifically
           tukey = map(tukey_res, as.data.frame), #turning the nested tukey object into a dataframe
           model_tidy = map(fit, broom::tidy)) #cleaning up the anova_result data
  
  rownames_tukey <- rownames(comparison_aov[[7]][[1]]) #grabbing the order in which the comparisons are done, then using that below to label the data properly
  
  tukey_columns <- #unnesting the Post-Hoc dataframe
    comparison_aov %>%
    select(gene_name, tukey) %>%
    unnest(cols = c(tukey))
  
  #labeling them according to the comparison and then adding them back to the dataframe
  tukey1 = tukey_columns[seq(1, nrow(tukey_columns), 3), ]
  tukey1_comparison <- rownames_tukey[1]
  colnames(tukey1) <- paste(colnames(tukey1), tukey1_comparison, sep="_")
  names(tukey1)[1] <- "gene_name"
  
  tukey2 = tukey_columns[seq(2, nrow(tukey_columns), 3), ]
  tukey2_comparison <- rownames_tukey[2]
  colnames(tukey2) <- paste(colnames(tukey2), tukey2_comparison, sep="_")
  names(tukey2)[1] <- "gene_name"
  
  tukey3 = tukey_columns[seq(3, nrow(tukey_columns), 3), ]
  tukey3_comparison <- rownames_tukey[3]
  colnames(tukey3) <- paste(colnames(tukey3), tukey3_comparison, sep="_")
  names(tukey3)[1] <- "gene_name"
  
  #merging all the data together
  df_list <- list(comparison_aov, tukey1, tukey2, tukey3)   
  comparison_aov <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 
  
  anova_overall <- 
    comparison_aov %>%
    select(gene_name, model_tidy) %>%
    unnest(cols = c(model_tidy)) 
  
  tested_factor = anova_overall[seq(1, nrow(anova_overall), 2), ]
  tested_factor_title <- unique(tested_factor$term)
  colnames(tested_factor) <- paste(colnames(tested_factor), tested_factor_title, sep="_")
  names(tested_factor)[1] <- "gene_name"
  
  residual_factor = anova_overall[seq(2, nrow(anova_overall), 2), ]
  residual_factor_title <- unique(residual_factor$term)
  colnames(residual_factor) <- paste(colnames(residual_factor), residual_factor_title, sep="_")
  names(residual_factor)[1] <- "gene_name"
  
  df_list <- list(comparison_aov, tested_factor, residual_factor)   
  comparison_aov <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 
  
  comparison_aov <- comparison_aov[,c(1,9:32)]
  
  #setting up the name in which the file will be saved
  save_name <- file
  save_name <- gsub("_subset_sig_genes.RDS", "", save_name)
  save_name <- paste(save_name, "_aov.RDS")
  save_name <- gsub(" ", "", save_name)
  
  saveRDS(comparison_aov, save_name)
  
}

###########################################################################
###ANOVA loop for developmental stage differences with the same exposure###
###########################################################################

#getting the list of files
setwd("~/data/xenopus_RNA/ANOVA")
files <- list.files()
files <- files[grep("sig_genes", files)]
files <- files[-grep("stage", files)]

#running the anova on each comparison on the genes with a p-value < 0.05 from the overall anova
for(file in files){
  comparison <- readRDS(file)
  comparison_aov <- 
    comparison %>%
    group_by(gene_name) %>%
    nest() %>%
    mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)), 
           #When running aov, make sure the numberical data is first (tpm) and then categorical data (factor), if you don't do this the code will crash
           anova_result = map(fit, summary), #map runs a function over a whole nested data
           tukey_raw = map(fit[1], TukeyHSD), #getting the p-value per group comparison from the anova via Post-Hoc analysis
           tukey_res = map(tukey_raw, pluck(1)), #grabbing the p-value specifically
           tukey = map(tukey_res, as.data.frame), #turning the nested tukey object into a dataframe
           model_tidy = map(fit, broom::tidy)) #cleaning up the anova_result data
  
  rownames_tukey <- rownames(comparison_aov[[7]][[1]]) #grabbing the order in which the comparisons are done, then using that below to label the data properly
  
  tukey_columns <- #unnesting the Post-Hoc dataframe
    comparison_aov %>%
    select(gene_name, tukey) %>%
    unnest(cols = c(tukey))
  
  #labeling them according to the comparison and then adding them back to the dataframe
  tukey1 = tukey_columns[seq(1, nrow(tukey_columns), 3), ]
  tukey1_comparison <- rownames_tukey[1]
  colnames(tukey1) <- paste(colnames(tukey1), tukey1_comparison, sep="_")
  names(tukey1)[1] <- "gene_name"
  
  tukey2 = tukey_columns[seq(2, nrow(tukey_columns), 3), ]
  tukey2_comparison <- rownames_tukey[2]
  colnames(tukey2) <- paste(colnames(tukey2), tukey2_comparison, sep="_")
  names(tukey2)[1] <- "gene_name"
  
  tukey3 = tukey_columns[seq(3, nrow(tukey_columns), 3), ]
  tukey3_comparison <- rownames_tukey[3]
  colnames(tukey3) <- paste(colnames(tukey3), tukey3_comparison, sep="_")
  names(tukey3)[1] <- "gene_name"
  
  #merging all the data together
  df_list <- list(comparison_aov, tukey1, tukey2, tukey3)   
  comparison_aov <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 
  
  anova_overall <- 
    comparison_aov %>%
    select(gene_name, model_tidy) %>%
    unnest(cols = c(model_tidy)) 
  
  tested_factor = anova_overall[seq(1, nrow(anova_overall), 2), ]
  tested_factor_title <- unique(tested_factor$term)
  colnames(tested_factor) <- paste(colnames(tested_factor), tested_factor_title, sep="_")
  names(tested_factor)[1] <- "gene_name"
  
  residual_factor = anova_overall[seq(2, nrow(anova_overall), 2), ]
  residual_factor_title <- unique(residual_factor$term)
  colnames(residual_factor) <- paste(colnames(residual_factor), residual_factor_title, sep="_")
  names(residual_factor)[1] <- "gene_name"
  
  df_list <- list(comparison_aov, tested_factor, residual_factor)   
  comparison_aov <- Reduce(function(x, y) merge(x, y, all=TRUE, by = "gene_name"), df_list) 
  
  comparison_aov <- comparison_aov[,c(1,9:32)]
  
  #setting up the name in which the file will be saved
  save_name <- file
  save_name <- gsub("_subset_sig_genes.RDS", "", save_name)
  save_name <- paste(save_name, "_aov.RDS")
  save_name <- gsub(" ", "", save_name)
  
  saveRDS(comparison_aov, save_name)
  
}

#multiple testing threshold
0.05/(31003*6)

stage10.5_aov <-
  stage10.5 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy),
         tukey = map(fit[1], TukeyHSD)) %>%
  mutate(tukey = TukeyHSD(ANOVA_aov[[3]])) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

saveRDS(stage10.5_aov, "stage10.5_aov.RDS")

stage12_aov <-
  stage12 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

saveRDS(stage12_aov, "stage12_aov.RDS")

stage19_aov <-
  stage19 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

saveRDS(stage19_aov, "stage19_aov.RDS")

alcohol_aov <- 
  alcohol_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

saveRDS(alcohol_aov, "alcohol_aov.RDS")

control_aov <- 
  control_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

saveRDS(control_aov, "control_aov.RDS")

deab_aov <- 
  deab_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

#save all the things
setwd("~/data/xenopus_RNA/ANOVA")

saveRDS(stage10.5_aov, "stage10.5_aov.RDS")
saveRDS(stage12_aov, "stage12_aov.RDS")
saveRDS(stage19_aov, "stage19_aov.RDS")

saveRDS(alcohol_aov, "alcohol_aov.RDS")
saveRDS(control_aov, "control_aov.RDS")
saveRDS(deab_aov, "deab_aov.RDS")

#reference data for formating the data for ANOVA: library("palmerpenguins")

#The ANOVA needs the data to be in a particular structure:
#each sample is a row, the columns are all the genes with the tpm as the cells, kinda like a PCA, all the samples need to be grouped into their respective treatment and development group in one 
#column

library(tidyverse)
library(purrr)

stage10.5 <- ANOVA_df[ANOVA_df$development_stage == 10.5,]
stage12 <- ANOVA_df[ANOVA_df$development_stage == 12,]
stage19 <- ANOVA_df[ANOVA_df$development_stage == 19,]

alcohol_exposure <- ANOVA_df[ANOVA_df$exposure == "Alcohol",]
control_exposure <- ANOVA_df[ANOVA_df$exposure == "Control",]
deab_exposure <- ANOVA_df[ANOVA_df$exposure == "DEAB",]

###Stage 10.5###

setwd("~/data/xenopus_RNA/ANOVA")

s10.5 <- readRDS("tpm_s10.5.RDS")
s12 <- readRDS("tpm_s12.RDS")
s19 <- readRDS("tpm_s19.RDS")

s10.5 <- readRDS("tpm_s10.5.RDS")
s10.5 <- readRDS("tpm_s10.5.RDS")
s10.5 <- readRDS("tpm_s10.5.RDS")


s10.5 <- s10.5[,2:13]

Ts10.5 <- t(s10.5)
colnames(Ts10.5) <- Ts10.5[1,]
Ts10.5 <- Ts10.5[-1,]
Ts10.5 <- as.data.frame(Ts10.5)

samplegroups <- c(rep("A10.5", 4), rep("C10.5", 4), rep("D10.5", 3))
samplegroups <- as.data.frame(samplegroups)

Ts10.5$samplegroups <- cbind(samplegroups, Ts10.5)

Ts10.5 <- Ts10.5$samplegroups
Ts10.5 <- 

#######################
###Running the ANOVA###
#######################

resultsdf <- Ts10.5

#make dataframe to add results of ANOVA to
resultsdf[nrow(resultsdf)+3,] <- NA
rownumber <- nrow(resultsdf)
rownames(resultsdf)[rownumber-2] <- "number_of_zeros"
rownames(resultsdf)[rownumber-1] <- "statistic"
rownames(resultsdf)[rownumber] <- "p_value"

i<-2

for(i in 2:ncol(resultsdf)){
  anova_data <- Ts10.5[,c(1,i)]
  res_aov <- aov(anova_data[,2] ~ anova_data[,1], data = anova_data)
  result <- tryCatch(
    shapiro.test(res_aov$residuals),
    warning = function(w) {
      return(NULL)
    },
    error = function(e) {
      return(NULL)
    }
  )
  if (!is.null(result)) {
    resultsdf[rownumber-1, i] <- result$statistic
    resultsdf[rownumber, i] <- result$p.value
  }
  resultsdf[rownumber-2, i] <- colSums(anova_data[]==0)
}

colSums(anova_data==0.0)

value <- anova_data[1,2]
typeof(value)

#######################
###Code from Brenden###
#######################

#reload the data
setwd("~/data/xenopus_RNA/ANOVA")
ANOVA_df <- readRDS("ANOVA_df.RDS")

ANOVA_df$replicate <- as.factor(ANOVA_df$replicate )
ANOVA_df$development_stage <- as.factor(ANOVA_df$development_stage )
ANOVA_df$exposure <- as.factor(ANOVA_df$exposure )
ANOVA_df$gene_name <- as.factor(ANOVA_df$gene_name )


library(tidyverse)
library(purrr)

data("iris")

stage10.5 <- ANOVA_df[ANOVA_df$development_stage == 10.5,]
stage12 <- ANOVA_df[ANOVA_df$development_stage == 12,]
stage19 <- ANOVA_df[ANOVA_df$development_stage == 19,]

alcohol_exposure <- ANOVA_df[ANOVA_df$exposure == "Alcohol",]
control_exposure <- ANOVA_df[ANOVA_df$exposure == "Control",]
deab_exposure <- ANOVA_df[ANOVA_df$exposure == "DEAB",]

#running the anovas
stage10.5_aov <-
  stage10.5 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )


stage12_aov <-
  stage12 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

stage19_aov <-
  stage19 %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ exposure, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

alcohol_aov <- 
  alcohol_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

control_aov <- 
  control_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

deab_aov <- 
  deab_exposure %>%
  group_by(gene_name) %>%
  nest() %>%
  mutate(fit = map(data, ~aov(tpm ~ development_stage, data = .)),
         model_tidy = map(fit, broom::tidy)) %>%
  dplyr::select(gene_name, model_tidy) %>%
  unnest(cols = c(model_tidy) )

###############################################
####grabbing columns based on a shared name####
###############################################

tpm <- ANOVA_masterfile[,grep("tpm", colnames(ANOVA_masterfile))]

tpm <- ANOVA_masterfile[, ..tpm]

###############################################

tpm$sum <- rowSums(tpm[,1:32])

ANOVA_masterfile$sum <- tpm$sum

bindy <- ANOVA_masterfile[,1:5]

tpm <- cbind(bindy, tpm)

minibindy <- ANOVA_masterfile[,c(1,5)]

#Stage 10.5 Groups#

s10.5 <- tpm[,grep("10.5", colnames(tpm))]

s10.5 <- tpm[, ..s10.5]

s10.5 <- cbind(minibindy, s10.5)

#Stage 12 Groups#

s12 <- tpm[,grep("12", colnames(tpm))]

s12 <- tpm[, ..s12]

s12 <- cbind(minibindy, s12)

#Stage 19 Groups#

s19 <- tpm[,grep("19", colnames(tpm))]

s19 <- tpm[, ..s19]

s19 <- cbind(minibindy, s19)

#Alcohol Groups

alcohol <- tpm[,grep("A", colnames(tpm))]

alcohol <- tpm[, ..alcohol]

alcohol <- cbind(minibindy, alcohol)

#Control Groups

control <- tpm[,grep("C", colnames(tpm))]

control <- tpm[, ..control]

control <- control[,2:12]

control <- cbind(minibindy, control)

#DEAB Groups

DEAB <- tpm[,grep("D", colnames(tpm))]

DEAB <- tpm[, ..DEAB]

DEAB <- cbind(minibindy, DEAB)

#save all the things
setwd("~/data/xenopus_RNA/ANOVA")

saveRDS(ANOVA_masterfile, "ANOVA_masterfile.RDS")
saveRDS(tpm, "tpm_all_samples.RDS")
saveRDS(s10.5, "tpm_s10.5.RDS")
saveRDS(s12, "tpm_s12.RDS")
saveRDS(s19, "tpm_s19.RDS")
saveRDS(alcohol, "tpm_alcohol.RDS")
saveRDS(control, "control.RDS")
saveRDS(DEAB, "DEAB.RDS")


