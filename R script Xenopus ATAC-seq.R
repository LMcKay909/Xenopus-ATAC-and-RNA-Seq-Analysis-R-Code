##ATAC-seq data code
#Leo McKay
#23-04-11
#This is the mastercode, it contains a sample of every piece of code used to complete the ATAC-seq analysis in R

#first we need to bin all the data together so we can make a heatmap to see how the data clusters and see how biologically relevant the data is
#to do this we first need to separate the data by chromosome, bin each individual chromosome (add the chromosome to the binID for chx positions that are the same
#between chromosomes) then rbind the results together to make the overall counts matrix, then we need to remove rows with only zeros, then heatmap the results

###################################################################
#####loading in data and editing it to remove all MT sequences#####
###################################################################

#clear history
rm(list=ls())

ATACcolnames <- c("Chr", "Start", "End", "Peak.Number.and.Dataset", "Score")

################
####controls####
################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C10.5/before editing")

C10.5.1 <- read.table("C10.5-1_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.1noMT <- C10.5.1[!C10.5.1$chr == "MT",]
names(C10.5.1noMT)[7] <- "log10.pvalue"
names(C10.5.1noMT)[9] <- "log10.qvalue"

C10.5.2 <- read.table("C10.5-2_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.2noMT <- C10.5.2[!C10.5.2$chr == "MT",]
names(C10.5.2noMT)[7] <- "log10.pvalue"
names(C10.5.2noMT)[9] <- "log10.qvalue"

C10.5.3 <- read.table("C10.5-3_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.3noMT <- C10.5.3[!C10.5.3$chr == "MT",]
names(C10.5.3noMT)[7] <- "log10.pvalue"
names(C10.5.3noMT)[9] <- "log10.qvalue"

C10.5.4 <- read.table("C10.5-4_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.4noMT <- C10.5.4[!C10.5.4$chr == "MT",]
names(C10.5.4noMT)[7] <- "log10.pvalue"
names(C10.5.4noMT)[9] <- "log10.qvalue"

C10.5.5 <- read.table("C10.5-5_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.5noMT <- C10.5.5[!C10.5.5$chr == "MT",]
names(C10.5.5noMT)[7] <- "log10.pvalue"
names(C10.5.5noMT)[9] <- "log10.qvalue"

C10.5.6 <- read.table("C10.5-6_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.6noMT <- C10.5.6[!C10.5.6$chr == "MT",]
names(C10.5.6noMT)[7] <- "log10.pvalue"
names(C10.5.6noMT)[9] <- "log10.qvalue"

C10.5.7 <- read.table("C10.5-7_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.7noMT <- C10.5.7[!C10.5.7$chr == "MT",]
names(C10.5.7noMT)[7] <- "log10.pvalue"
names(C10.5.7noMT)[9] <- "log10.qvalue"

C10.5.8 <- read.table("C10.5-8_Q30_Peaks_in_tabular_format.tabular", header = T)
C10.5.8noMT <- C10.5.8[!C10.5.8$chr == "MT",]
names(C10.5.8noMT)[7] <- "log10.pvalue"
names(C10.5.8noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C10.5/noMT")

write.csv(C10.5.1noMT, "C10.5.1noMT.csv")
saveRDS(C10.5.1noMT, "./C10.5.1noMT.RDS")

write.csv(C10.5.2noMT, "C10.5.2noMT.csv")
saveRDS(C10.5.2noMT, "./C10.5.2noMT.RDS")

write.csv(C10.5.3noMT, "C10.5.3noMT.csv")
saveRDS(C10.5.3noMT, "./C10.5.3noMT.RDS")

write.csv(C10.5.4noMT, "C10.5.4noMT.csv")
saveRDS(C10.5.4noMT, "./C10.5.4noMT.RDS")

write.csv(C10.5.5noMT, "C10.5.5noMT.csv")
saveRDS(C10.5.5noMT, "./C10.5.5noMT.RDS")

write.csv(C10.5.6noMT, "C10.5.6noMT.csv")
saveRDS(C10.5.6noMT, "./C10.5.6noMT.RDS")

write.csv(C10.5.7noMT, "C10.5.7noMT.csv")
saveRDS(C10.5.7noMT, "./C10.5.7noMT.RDS")

write.csv(C10.5.8noMT, "C10.5.8noMT.csv")
saveRDS(C10.5.8noMT, "./C10.5.8noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C12/before editing")

C12.1 <- read.table("C12-1_Q30_Peaks_in_tabular_format.tabular", header = T)
C12.1noMT <- C12.1[!C12.1$chr == "MT",]
names(C12.1noMT)[7] <- "log10.pvalue"
names(C12.1noMT)[9] <- "log10.qvalue"

C12.2 <- read.table("C12-2_Q30_Peaks_in_tabular_format.tabular", header = T)
C12.2noMT <- C12.2[!C12.2$chr == "MT",]
names(C12.2noMT)[7] <- "log10.pvalue"
names(C12.2noMT)[9] <- "log10.qvalue"

C12.3 <- read.table("C12-3_Q30_Peaks_in_tabular_format.tabular", header = T)
C12.3noMT <- C12.3[!C12.3$chr == "MT",]
names(C12.3noMT)[7] <- "log10.pvalue"
names(C12.3noMT)[9] <- "log10.qvalue"

C12.4 <- read.table("C12-4_Q30_Peaks_in_tabular_format.tabular", header = T)
C12.4noMT <- C12.4[!C12.4$chr == "MT",]
names(C12.4noMT)[7] <- "log10.pvalue"
names(C12.4noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C12/noMT")

write.csv(C12.1noMT, "C12.1noMT.csv")
saveRDS(C12.1noMT, "./C12.1noMT.RDS")

write.csv(C12.2noMT, "C12.2noMT.csv")
saveRDS(C12.2noMT, "./C12.2noMT.RDS")

write.csv(C12.3noMT, "C12.3noMT.csv")
saveRDS(C12.3noMT, "./C12.3noMT.RDS")

write.csv(C12.4noMT, "C12.4noMT.csv")
saveRDS(C12.4noMT, "./C12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C19/before editing")

C19.1 <- read.table("C19-1_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.1noMT <- C19.1[!C19.1$chr == "MT",]
names(C19.1noMT)[7] <- "log10.pvalue"
names(C19.1noMT)[9] <- "log10.qvalue"

C19.2 <- read.table("C19-2_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.2noMT <- C19.2[!C19.2$chr == "MT",]
names(C19.2noMT)[7] <- "log10.pvalue"
names(C19.2noMT)[9] <- "log10.qvalue"

C19.3 <- read.table("C19-3_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.3noMT <- C19.3[!C19.3$chr == "MT",]
names(C19.3noMT)[7] <- "log10.pvalue"
names(C19.3noMT)[9] <- "log10.qvalue"

C19.4 <- read.table("C19-4_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.4noMT <- C19.4[!C19.4$chr == "MT",]
names(C19.4noMT)[7] <- "log10.pvalue"
names(C19.4noMT)[9] <- "log10.qvalue"

C19.5 <- read.table("C19-5_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.5noMT <- C19.5[!C19.5$chr == "MT",]
names(C19.5noMT)[7] <- "log10.pvalue"
names(C19.5noMT)[9] <- "log10.qvalue"

C19.6 <- read.table("C19-6_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.6noMT <- C19.6[!C19.6$chr == "MT",]
names(C19.6noMT)[7] <- "log10.pvalue"
names(C19.6noMT)[9] <- "log10.qvalue"

C19.7 <- read.table("C19-7_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.7noMT <- C19.7[!C19.7$chr == "MT",]
names(C19.7noMT)[7] <- "log10.pvalue"
names(C19.7noMT)[9] <- "log10.qvalue"

C19.8 <- read.table("C19-8_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.8noMT <- C19.8[!C19.8$chr == "MT",]
names(C19.8noMT)[7] <- "log10.pvalue"
names(C19.8noMT)[9] <- "log10.qvalue"

C19.9 <- read.table("C19-9_Q30_Peaks_in_tabular_format.tabular", header = T)
C19.9noMT <- C19.9[!C19.9$chr == "MT",]
names(C19.9noMT)[7] <- "log10.pvalue"
names(C19.9noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C19/noMT")

write.csv(C19.1noMT, "C19.1noMT.csv")
saveRDS(C19.1noMT, "./C19.1noMT.RDS")

write.csv(C19.2noMT, "C19.2noMT.csv")
saveRDS(C19.2noMT, "./C19.2noMT.RDS")

write.csv(C19.3noMT, "C19.3noMT.csv")
saveRDS(C19.3noMT, "./C19.3noMT.RDS")

write.csv(C19.4noMT, "C19.4noMT.csv")
saveRDS(C19.4noMT, "./C19.4noMT.RDS")

write.csv(C19.5noMT, "C19.5noMT.csv")
saveRDS(C19.5noMT, "./C19.5noMT.RDS")

write.csv(C19.6noMT, "C19.6noMT.csv")
saveRDS(C19.6noMT, "./C19.6noMT.RDS")

write.csv(C19.7noMT, "C19.7noMT.csv")
saveRDS(C19.7noMT, "./C19.7noMT.RDS")

write.csv(C19.8noMT, "C19.8noMT.csv")
saveRDS(C19.8noMT, "./C19.8noMT.RDS")

write.csv(C19.9noMT, "C19.9noMT.csv")
saveRDS(C19.9noMT, "./C19.9noMT.RDS")

###############
####alcohol####
###############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A10.5/before editing")

A10.5.1 <- read.table("A10.5-1_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.1noMT <- A10.5.1[!A10.5.1$chr == "MT",]
names(A10.5.1noMT)[7] <- "log10.pvalue"
names(A10.5.1noMT)[9] <- "log10.qvalue"

A10.5.2 <- read.table("A10.5-2_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.2noMT <- A10.5.2[!A10.5.2$chr == "MT",]
names(A10.5.2noMT)[7] <- "log10.pvalue"
names(A10.5.2noMT)[9] <- "log10.qvalue"

A10.5.3 <- read.table("A10.5-3_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.3noMT <- A10.5.3[!A10.5.3$chr == "MT",]
names(A10.5.3noMT)[7] <- "log10.pvalue"
names(A10.5.3noMT)[9] <- "log10.qvalue"

A10.5.4 <- read.table("A10.5-4_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.4noMT <- A10.5.4[!A10.5.4$chr == "MT",]
names(A10.5.4noMT)[7] <- "log10.pvalue"
names(A10.5.4noMT)[9] <- "log10.qvalue"

A10.5.5 <- read.table("A10.5-5_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.5noMT <- A10.5.5[!A10.5.5$chr == "MT",]
names(A10.5.5noMT)[7] <- "log10.pvalue"
names(A10.5.5noMT)[9] <- "log10.qvalue"

A10.5.6 <- read.table("A10.5-6_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.6noMT <- A10.5.6[!A10.5.6$chr == "MT",]
names(A10.5.6noMT)[7] <- "log10.pvalue"
names(A10.5.6noMT)[9] <- "log10.qvalue"

A10.5.7 <- read.table("A10.5-7_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.7noMT <- A10.5.7[!A10.5.7$chr == "MT",]
names(A10.5.7noMT)[7] <- "log10.pvalue"
names(A10.5.7noMT)[9] <- "log10.qvalue"

A10.5.8 <- read.table("A10.5-8_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.8noMT <- A10.5.8[!A10.5.8$chr == "MT",]
names(A10.5.8noMT)[7] <- "log10.pvalue"
names(A10.5.8noMT)[9] <- "log10.qvalue"

A10.5.9 <- read.table("A10.5-9_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.9noMT <- A10.5.9[!A10.5.9$chr == "MT",]
names(A10.5.9noMT)[7] <- "log10.pvalue"
names(A10.5.9noMT)[9] <- "log10.qvalue"

A10.5.10 <- read.table("A10.5-10_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.10noMT <- A10.5.10[!A10.5.10$chr == "MT",]
names(A10.5.10noMT)[7] <- "log10.pvalue"
names(A10.5.10noMT)[9] <- "log10.qvalue"

A10.5.11 <- read.table("A10.5-11_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.11noMT <- A10.5.11[!A10.5.11$chr == "MT",]
names(A10.5.11noMT)[7] <- "log10.pvalue"
names(A10.5.11noMT)[9] <- "log10.qvalue"

A10.5.12 <- read.table("A10.5-12_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.12noMT <- A10.5.12[!A10.5.12$chr == "MT",]
names(A10.5.12noMT)[7] <- "log10.pvalue"
names(A10.5.12noMT)[9] <- "log10.qvalue"

A10.5.13 <- read.table("A10.5-13_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.13noMT <- A10.5.13[!A10.5.13$chr == "MT",]
names(A10.5.13noMT)[7] <- "log10.pvalue"
names(A10.5.13noMT)[9] <- "log10.qvalue"

A10.5.14 <- read.table("A10.5-14_Q30_Peaks_in_tabular_format.tabular", header = T)
A10.5.14noMT <- A10.5.14[!A10.5.14$chr == "MT",]
names(A10.5.14noMT)[7] <- "log10.pvalue"
names(A10.5.14noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A10.5/noMT")

write.csv(A10.5.1noMT, "A10.5.1noMT.csv")
saveRDS(A10.5.1noMT, "./A10.5.1noMT.RDS")

write.csv(A10.5.2noMT, "A10.5.2noMT.csv")
saveRDS(A10.5.2noMT, "./A10.5.2noMT.RDS")

write.csv(A10.5.3noMT, "A10.5.3noMT.csv")
saveRDS(A10.5.3noMT, "./A10.5.3noMT.RDS")

write.csv(A10.5.4noMT, "A10.5.4noMT.csv")
saveRDS(A10.5.4noMT, "./A10.5.4noMT.RDS")

write.csv(A10.5.5noMT, "A10.5.5noMT.csv")
saveRDS(A10.5.5noMT, "./A10.5.5noMT.RDS")

write.csv(A10.5.6noMT, "A10.5.6noMT.csv")
saveRDS(A10.5.6noMT, "./A10.5.6noMT.RDS")

write.csv(A10.5.7noMT, "A10.5.7noMT.csv")
saveRDS(A10.5.7noMT, "./A10.5.7noMT.RDS")

write.csv(A10.5.8noMT, "A10.5.8noMT.csv")
saveRDS(A10.5.8noMT, "./A10.5.8noMT.RDS")

write.csv(A10.5.9noMT, "A10.5.9noMT.csv")
saveRDS(A10.5.9noMT, "./A10.5.9noMT.RDS")

write.csv(A10.5.10noMT, "A10.5.10noMT.csv")
saveRDS(A10.5.10noMT, "./A10.5.10noMT.RDS")

write.csv(A10.5.11noMT, "A10.5.11noMT.csv")
saveRDS(A10.5.11noMT, "./A10.5.11noMT.RDS")

write.csv(A10.5.12noMT, "A10.5.12noMT.csv")
saveRDS(A10.5.12noMT, "./A10.5.12noMT.RDS")

write.csv(A10.5.13noMT, "A10.5.13noMT.csv")
saveRDS(A10.5.13noMT, "./A10.5.13noMT.RDS")

write.csv(A10.5.14noMT, "A10.5.14noMT.csv")
saveRDS(A10.5.14noMT, "./A10.5.14noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A12/before editing")

A12.1 <- read.table("A12-1_Q30_Peaks_in_tabular_format.tabular", header = T)
A12.1noMT <- A12.1[!A12.1$chr == "MT",]
names(A12.1noMT)[7] <- "log10.pvalue"
names(A12.1noMT)[9] <- "log10.qvalue"

A12.2 <- read.table("A12-2_Q30_Peaks_in_tabular_format.tabular", header = T)
A12.2noMT <- A12.2[!A12.2$chr == "MT",]
names(A12.2noMT)[7] <- "log10.pvalue"
names(A12.2noMT)[9] <- "log10.qvalue"

A12.3 <- read.table("A12-3_Q30_Peaks_in_tabular_format.tabular", header = T)
A12.3noMT <- A12.3[!A12.3$chr == "MT",]
names(A12.3noMT)[7] <- "log10.pvalue"
names(A12.3noMT)[9] <- "log10.qvalue"

A12.4 <- read.table("A12-4_Q30_Peaks_in_tabular_format.tabular", header = T)
A12.4noMT <- A12.4[!A12.4$chr == "MT",]
names(A12.4noMT)[7] <- "log10.pvalue"
names(A12.4noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A12/noMT")

write.csv(A12.1noMT, "A12.1noMT.csv")
saveRDS(A12.1noMT, "./A12.1noMT.RDS")

write.csv(A12.2noMT, "A12.2noMT.csv")
saveRDS(A12.2noMT, "./A12.2noMT.RDS")

write.csv(A12.3noMT, "A12.3noMT.csv")
saveRDS(A12.3noMT, "./A12.3noMT.RDS")

write.csv(A12.4noMT, "A12.4noMT.csv")
saveRDS(A12.4noMT, "./A12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A19/before editing")

A19.1 <- read.table("A19-1_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.1noMT <- A19.1[!A19.1$chr == "MT",]
names(A19.1noMT)[7] <- "log10.pvalue"
names(A19.1noMT)[9] <- "log10.qvalue"

A19.2 <- read.table("A19-2_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.2noMT <- A19.2[!A19.2$chr == "MT",]
names(A19.2noMT)[7] <- "log10.pvalue"
names(A19.2noMT)[9] <- "log10.qvalue"

A19.3 <- read.table("A19-3_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.3noMT <- A19.3[!A19.3$chr == "MT",]
names(A19.3noMT)[7] <- "log10.pvalue"
names(A19.3noMT)[9] <- "log10.qvalue"

A19.4 <- read.table("A19-4_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.4noMT <- A19.4[!A19.4$chr == "MT",]
names(A19.4noMT)[7] <- "log10.pvalue"
names(A19.4noMT)[9] <- "log10.qvalue"

A19.5 <- read.table("A19-5_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.5noMT <- A19.5[!A19.5$chr == "MT",]
names(A19.5noMT)[7] <- "log10.pvalue"
names(A19.5noMT)[9] <- "log10.qvalue"

A19.6 <- read.table("A19-6_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.6noMT <- A19.6[!A19.6$chr == "MT",]
names(A19.6noMT)[7] <- "log10.pvalue"
names(A19.6noMT)[9] <- "log10.qvalue"

A19.7 <- read.table("A19-7_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.7noMT <- A19.7[!A19.7$chr == "MT",]
names(A19.7noMT)[7] <- "log10.pvalue"
names(A19.7noMT)[9] <- "log10.qvalue"

A19.8 <- read.table("A19-8_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.8noMT <- A19.8[!A19.8$chr == "MT",]
names(A19.8noMT)[7] <- "log10.pvalue"
names(A19.8noMT)[9] <- "log10.qvalue"

A19.9 <- read.table("A19-9_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.9noMT <- A19.9[!A19.9$chr == "MT",]
names(A19.9noMT)[7] <- "log10.pvalue"
names(A19.9noMT)[9] <- "log10.qvalue"

A19.10 <- read.table("A19-10_Q30_Peaks_in_tabular_format.tabular", header = T)
A19.10noMT <- A19.10[!A19.10$chr == "MT",]
names(A19.10noMT)[7] <- "log10.pvalue"
names(A19.10noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A19/noMT")

write.csv(A19.1noMT, "A19.1noMT.csv")
saveRDS(A19.1noMT, "./A19.1noMT.RDS")

write.csv(A19.2noMT, "A19.2noMT.csv")
saveRDS(A19.2noMT, "./A19.2noMT.RDS")

write.csv(A19.3noMT, "A19.3noMT.csv")
saveRDS(A19.3noMT, "./A19.3noMT.RDS")

write.csv(A19.4noMT, "A19.4noMT.csv")
saveRDS(A19.4noMT, "./A19.4noMT.RDS")

write.csv(A19.5noMT, "A19.5noMT.csv")
saveRDS(A19.5noMT, "./A19.5noMT.RDS")

write.csv(A19.6noMT, "A19.6noMT.csv")
saveRDS(A19.6noMT, "./A19.6noMT.RDS")

write.csv(A19.7noMT, "A19.7noMT.csv")
saveRDS(A19.7noMT, "./A19.7noMT.RDS")

write.csv(A19.8noMT, "A19.8noMT.csv")
saveRDS(A19.8noMT, "./A19.8noMT.RDS")

write.csv(A19.9noMT, "A19.9noMT.csv")
saveRDS(A19.9noMT, "./A19.9noMT.RDS")

write.csv(A19.10noMT, "A19.10noMT.csv")
saveRDS(A19.10noMT, "./A19.10noMT.RDS")

##########
###DEAB###
##########

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D10.5/before editing")

D10.5.1 <- read.table("D10.5-1_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.1noMT <- D10.5.1[!D10.5.1$chr == "MT",]
names(D10.5.1noMT)[7] <- "log10.pvalue"
names(D10.5.1noMT)[9] <- "log10.qvalue"

D10.5.2 <- read.table("D10.5-2_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.2noMT <- D10.5.2[!D10.5.2$chr == "MT",]
names(D10.5.2noMT)[7] <- "log10.pvalue"
names(D10.5.2noMT)[9] <- "log10.qvalue"

D10.5.3 <- read.table("D10.5-3_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.3noMT <- D10.5.3[!D10.5.3$chr == "MT",]
names(D10.5.3noMT)[7] <- "log10.pvalue"
names(D10.5.3noMT)[9] <- "log10.qvalue"

D10.5.4 <- read.table("D10.5-4_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.4noMT <- D10.5.4[!D10.5.4$chr == "MT",]
names(D10.5.4noMT)[7] <- "log10.pvalue"
names(D10.5.4noMT)[9] <- "log10.qvalue"

D10.5.5 <- read.table("D10.5-5_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.5noMT <- D10.5.5[!D10.5.5$chr == "MT",]
names(D10.5.5noMT)[7] <- "log10.pvalue"
names(D10.5.5noMT)[9] <- "log10.qvalue"

D10.5.6 <- read.table("D10.5-6_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.6noMT <- D10.5.6[!D10.5.6$chr == "MT",]
names(D10.5.6noMT)[7] <- "log10.pvalue"
names(D10.5.6noMT)[9] <- "log10.qvalue"

D10.5.7 <- read.table("D10.5-7_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.7noMT <- D10.5.7[!D10.5.7$chr == "MT",]
names(D10.5.7noMT)[7] <- "log10.pvalue"
names(D10.5.7noMT)[9] <- "log10.qvalue"

D10.5.8 <- read.table("D10.5-8_Q30_Peaks_in_tabular_format.tabular", header = T)
D10.5.8noMT <- D10.5.8[!D10.5.8$chr == "MT",]
names(D10.5.8noMT)[7] <- "log10.pvalue"
names(D10.5.8noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D10.5/noMT")

write.csv(D10.5.1noMT, "D10.5.1noMT.csv")
saveRDS(D10.5.1noMT, "./D10.5.1noMT.RDS")

write.csv(D10.5.2noMT, "D10.5.2noMT.csv")
saveRDS(D10.5.2noMT, "./D10.5.2noMT.RDS")

write.csv(D10.5.3noMT, "D10.5.3noMT.csv")
saveRDS(D10.5.3noMT, "./D10.5.3noMT.RDS")

write.csv(D10.5.4noMT, "D10.5.4noMT.csv")
saveRDS(D10.5.4noMT, "./D10.5.4noMT.RDS")

write.csv(D10.5.5noMT, "D10.5.5noMT.csv")
saveRDS(D10.5.5noMT, "./D10.5.5noMT.RDS")

write.csv(D10.5.6noMT, "D10.5.6noMT.csv")
saveRDS(D10.5.6noMT, "./D10.5.6noMT.RDS")

write.csv(D10.5.7noMT, "D10.5.7noMT.csv")
saveRDS(D10.5.7noMT, "./D10.5.7noMT.RDS")

write.csv(D10.5.8noMT, "D10.5.8noMT.csv")
saveRDS(D10.5.8noMT, "./D10.5.8noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D12/before editing")

D12.1 <- read.table("D12-1_Q30_Peaks_in_tabular_format.tabular", header = T)
D12.1noMT <- D12.1[!D12.1$chr == "MT",]
names(D12.1noMT)[7] <- "log10.pvalue"
names(D12.1noMT)[9] <- "log10.qvalue"

D12.2 <- read.table("D12-2_Q30_Peaks_in_tabular_format.tabular", header = T)
D12.2noMT <- D12.2[!D12.2$chr == "MT",]
names(D12.2noMT)[7] <- "log10.pvalue"
names(D12.2noMT)[9] <- "log10.qvalue"

D12.3 <- read.table("D12-3_Q30_Peaks_in_tabular_format.tabular", header = T)
D12.3noMT <- D12.3[!D12.3$chr == "MT",]
names(D12.3noMT)[7] <- "log10.pvalue"
names(D12.3noMT)[9] <- "log10.qvalue"

D12.4 <- read.table("D12-4_Q30_Peaks_in_tabular_format.tabular", header = T)
D12.4noMT <- D12.4[!D12.4$chr == "MT",]
names(D12.4noMT)[7] <- "log10.pvalue"
names(D12.4noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D12/noMT")

write.csv(D12.1noMT, "D12.1noMT.csv")
saveRDS(D12.1noMT, "./D12.1noMT.RDS")

write.csv(D12.2noMT, "D12.2noMT.csv")
saveRDS(D12.2noMT, "./D12.2noMT.RDS")

write.csv(D12.3noMT, "D12.3noMT.csv")
saveRDS(D12.3noMT, "./D12.3noMT.RDS")

write.csv(D12.4noMT, "D12.4noMT.csv")
saveRDS(D12.4noMT, "./D12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D19/before editing")

D19.1 <- read.table("D19-1_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.1noMT <- D19.1[!D19.1$chr == "MT",]
names(D19.1noMT)[7] <- "log10.pvalue"
names(D19.1noMT)[9] <- "log10.qvalue"

D19.2 <- read.table("D19-2_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.2noMT <- D19.2[!D19.2$chr == "MT",]
names(D19.2noMT)[7] <- "log10.pvalue"
names(D19.2noMT)[9] <- "log10.qvalue"

D19.3 <- read.table("D19-3_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.3noMT <- D19.3[!D19.3$chr == "MT",]
names(D19.3noMT)[7] <- "log10.pvalue"
names(D19.3noMT)[9] <- "log10.qvalue"

D19.4 <- read.table("D19-4_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.4noMT <- D19.4[!D19.4$chr == "MT",]
names(D19.4noMT)[7] <- "log10.pvalue"
names(D19.4noMT)[9] <- "log10.qvalue"

D19.5 <- read.table("D19-5_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.5noMT <- D19.5[!D19.5$chr == "MT",]
names(D19.5noMT)[7] <- "log10.pvalue"
names(D19.5noMT)[9] <- "log10.qvalue"

D19.6 <- read.table("D19-6_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.6noMT <- D19.6[!D19.6$chr == "MT",]
names(D19.6noMT)[7] <- "log10.pvalue"
names(D19.6noMT)[9] <- "log10.qvalue"

D19.7 <- read.table("D19-7_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.7noMT <- D19.7[!D19.7$chr == "MT",]
names(D19.7noMT)[7] <- "log10.pvalue"
names(D19.7noMT)[9] <- "log10.qvalue"

D19.8 <- read.table("D19-8_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.8noMT <- D19.8[!D19.8$chr == "MT",]
names(D19.8noMT)[7] <- "log10.pvalue"
names(D19.8noMT)[9] <- "log10.qvalue"

D19.9 <- read.table("D19-9_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.9noMT <- D19.9[!D19.9$chr == "MT",]
names(D19.9noMT)[7] <- "log10.pvalue"
names(D19.9noMT)[9] <- "log10.qvalue"

D19.10 <- read.table("D19-10_Q30_Peaks_in_tabular_format.tabular", header = T)
D19.10noMT <- D19.10[!D19.10$chr == "MT",]
names(D19.10noMT)[7] <- "log10.pvalue"
names(D19.10noMT)[9] <- "log10.qvalue"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D19/noMT")

write.csv(D19.1noMT, "D19.1noMT.csv")
saveRDS(D19.1noMT, "./D19.1noMT.RDS")

write.csv(D19.2noMT, "D19.2noMT.csv")
saveRDS(D19.2noMT, "./D19.2noMT.RDS")

write.csv(D19.3noMT, "D19.3noMT.csv")
saveRDS(D19.3noMT, "./D19.3noMT.RDS")

write.csv(D19.4noMT, "D19.4noMT.csv")
saveRDS(D19.4noMT, "./D19.4noMT.RDS")

write.csv(D19.5noMT, "D19.5noMT.csv")
saveRDS(D19.5noMT, "./D19.5noMT.RDS")

write.csv(D19.6noMT, "D19.6noMT.csv")
saveRDS(D19.6noMT, "./D19.6noMT.RDS")

write.csv(D19.7noMT, "D19.7noMT.csv")
saveRDS(D19.7noMT, "./D19.7noMT.RDS")

write.csv(D19.8noMT, "D19.8noMT.csv")
saveRDS(D19.8noMT, "./D19.8noMT.RDS")

write.csv(D19.9noMT, "D19.9noMT.csv")
saveRDS(D19.9noMT, "./D19.9noMT.RDS")

write.csv(D19.10noMT, "D19.10noMT.csv")
saveRDS(D19.10noMT, "./D19.10noMT.RDS")

##########################################################
######reloading data without mitochondrial sequences######
##########################################################

##############
###controls###
##############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C10.5/noMT")

C10.5.1noMT <- readRDS("C10.5.1noMT.RDS")

C10.5.2noMT <- readRDS("C10.5.2noMT.RDS")

C10.5.3noMT <- readRDS("C10.5.3noMT.RDS")

C10.5.4noMT <- readRDS("C10.5.4noMT.RDS")

C10.5.5noMT <- readRDS("C10.5.5noMT.RDS")

C10.5.6noMT <- readRDS("C10.5.6noMT.RDS")

C10.5.7noMT <- readRDS("C10.5.7noMT.RDS")

C10.5.8noMT <- readRDS("C10.5.8noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C12/noMT")

C12.1noMT <- readRDS("C12.1noMT.RDS")

C12.2noMT <- readRDS("C12.2noMT.RDS")

C12.3noMT <- readRDS("C12.3noMT.RDS")

C12.4noMT <- readRDS("C12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/C19/noMT")

C19.1noMT <- readRDS("C19.1noMT.RDS")

C19.2noMT <- readRDS("C19.2noMT.RDS")

C19.3noMT <- readRDS("C19.3noMT.RDS")

C19.4noMT <- readRDS("C19.4noMT.RDS")

C19.5noMT <- readRDS("C19.5noMT.RDS")

C19.6noMT <- readRDS("C19.6noMT.RDS")

C19.7noMT <- readRDS("C19.7noMT.RDS")

C19.8noMT <- readRDS("C19.8noMT.RDS")

C19.9noMT <- readRDS("C19.9noMT.RDS")

#############
###alcohol###
##############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A10.5/noMT")

A10.5.1noMT <- readRDS("A10.5.1noMT.RDS")

A10.5.2noMT <- readRDS("A10.5.2noMT.RDS")

A10.5.3noMT <- readRDS("A10.5.3noMT.RDS")

A10.5.4noMT <- readRDS("A10.5.4noMT.RDS")

A10.5.5noMT <- readRDS("A10.5.5noMT.RDS")

A10.5.6noMT <- readRDS("A10.5.6noMT.RDS")

A10.5.7noMT <- readRDS("A10.5.7noMT.RDS")

A10.5.8noMT <- readRDS("A10.5.8noMT.RDS")

A10.5.9noMT <- readRDS("A10.5.9noMT.RDS")

A10.5.10noMT <- readRDS("A10.5.10noMT.RDS")

A10.5.11noMT <- readRDS("A10.5.11noMT.RDS")

A10.5.12noMT <- readRDS("A10.5.12noMT.RDS")

A10.5.13noMT <- readRDS("A10.5.13noMT.RDS")

A10.5.14noMT <- readRDS("A10.5.14noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A12/noMT")

A12.1noMT <- readRDS("A12.1noMT.RDS")

A12.2noMT <- readRDS("A12.2noMT.RDS")

A12.3noMT <- readRDS("A12.3noMT.RDS")

A12.4noMT <- readRDS("A12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/A19/noMT")

A19.1noMT <- readRDS("A19.1noMT.RDS")

A19.2noMT <- readRDS("A19.2noMT.RDS")

A19.3noMT <- readRDS("A19.3noMT.RDS")

A19.4noMT <- readRDS("A19.4noMT.RDS")

A19.5noMT <- readRDS("A19.5noMT.RDS")

A19.6noMT <- readRDS("A19.6noMT.RDS")

A19.7noMT <- readRDS("A19.7noMT.RDS")

A19.8noMT <- readRDS("A19.8noMT.RDS")

A19.9noMT <- readRDS("A19.9noMT.RDS")

A19.10noMT <- readRDS("A19.10noMT.RDS")

##########
###DEAB###
##########

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D10.5/noMT")

D10.5.1noMT <- readRDS("D10.5.1noMT.RDS")

D10.5.2noMT <- readRDS("D10.5.2noMT.RDS")

D10.5.3noMT <- readRDS("D10.5.3noMT.RDS")

D10.5.4noMT <- readRDS("D10.5.4noMT.RDS")

D10.5.5noMT <- readRDS("D10.5.5noMT.RDS")

D10.5.6noMT <- readRDS("D10.5.6noMT.RDS")

D10.5.7noMT <- readRDS("D10.5.7noMT.RDS")

D10.5.8noMT <- readRDS("D10.5.8noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D12/noMT")

D12.1noMT <- readRDS("D12.1noMT.RDS")

D12.2noMT <- readRDS("D12.2noMT.RDS")

D12.3noMT <- readRDS("D12.3noMT.RDS")

D12.4noMT <- readRDS("D12.4noMT.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/D19/noMT")

D19.1noMT <- readRDS("D19.1noMT.RDS")

D19.2noMT <- readRDS("D19.2noMT.RDS")

D19.3noMT <- readRDS("D19.3noMT.RDS")

D19.4noMT <- readRDS("D19.4noMT.RDS")

D19.5noMT <- readRDS("D19.5noMT.RDS")

D19.6noMT <- readRDS("D19.6noMT.RDS")

D19.7noMT <- readRDS("D19.7noMT.RDS")

D19.8noMT <- readRDS("D19.8noMT.RDS")

D19.9noMT <- readRDS("D19.9noMT.RDS")

D19.10noMT <- readRDS("D19.10noMT.RDS")

#######################################################################################################
#####Finding max values from all samples in chr and scaffolds for the purpose of binning the reads#####
#######################################################################################################

library(data.table)

##############
###controls###
##############

###C10.5###

C10.5.1noMT.max <- setDT(C10.5.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.2noMT.max <- setDT(C10.5.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.3noMT.max <- setDT(C10.5.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.4noMT.max <- setDT(C10.5.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.5noMT.max <- setDT(C10.5.5noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.6noMT.max <- setDT(C10.5.6noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.7noMT.max <- setDT(C10.5.7noMT)[order(-end, chr), head(.SD, 1), by = chr]

C10.5.8noMT.max <- setDT(C10.5.8noMT)[order(-end, chr), head(.SD, 1), by = chr]

###C12###

C12.1noMT.max <- setDT(C12.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

C12.2noMT.max <- setDT(C12.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

C12.3noMT.max <- setDT(C12.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

C12.4noMT.max <- setDT(C12.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

###C19###

C19.1noMT.max <- setDT(C19.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.2noMT.max <- setDT(C19.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.3noMT.max <- setDT(C19.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.4noMT.max <- setDT(C19.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.5noMT.max <- setDT(C19.5noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.6noMT.max <- setDT(C19.6noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.7noMT.max <- setDT(C19.7noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.8noMT.max <- setDT(C19.8noMT)[order(-end, chr), head(.SD, 1), by = chr]

C19.9noMT.max <- setDT(C19.9noMT)[order(-end, chr), head(.SD, 1), by = chr]

#############
###alcohol###
#############

###A10.5###

A10.5.1noMT.max <- setDT(A10.5.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.2noMT.max <- setDT(A10.5.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.3noMT.max <- setDT(A10.5.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.4noMT.max <- setDT(A10.5.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.5noMT.max <- setDT(A10.5.5noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.6noMT.max <- setDT(A10.5.6noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.7noMT.max <- setDT(A10.5.7noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.8noMT.max <- setDT(A10.5.8noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.9noMT.max <- setDT(A10.5.9noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.10noMT.max <- setDT(A10.5.10noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.11noMT.max <- setDT(A10.5.11noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.12noMT.max <- setDT(A10.5.12noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.13noMT.max <- setDT(A10.5.13noMT)[order(-end, chr), head(.SD, 1), by = chr]

A10.5.14noMT.max <- setDT(A10.5.14noMT)[order(-end, chr), head(.SD, 1), by = chr]

###A12###

A12.1noMT.max <- setDT(A12.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

A12.2noMT.max <- setDT(A12.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

A12.3noMT.max <- setDT(A12.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

A12.4noMT.max <- setDT(A12.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

###A19###

A19.1noMT.max <- setDT(A19.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.2noMT.max <- setDT(A19.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.3noMT.max <- setDT(A19.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.4noMT.max <- setDT(A19.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.5noMT.max <- setDT(A19.5noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.6noMT.max <- setDT(A19.6noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.7noMT.max <- setDT(A19.7noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.8noMT.max <- setDT(A19.8noMT)[order(-end, chr), head(.SD, 1), by = chr]

A19.9noMT.max <- setDT(A19.9noMT)[order(-end, chr), head(.SD, 1), by = chr]

##########
###DEAB###
##########

###D10.5###

D10.5.1noMT.max <- setDT(D10.5.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.2noMT.max <- setDT(D10.5.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.3noMT.max <- setDT(D10.5.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.4noMT.max <- setDT(D10.5.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.5noMT.max <- setDT(D10.5.5noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.6noMT.max <- setDT(D10.5.6noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.7noMT.max <- setDT(D10.5.7noMT)[order(-end, chr), head(.SD, 1), by = chr]

D10.5.8noMT.max <- setDT(D10.5.8noMT)[order(-end, chr), head(.SD, 1), by = chr]

###D12###

D12.1noMT.max <- setDT(D12.1noMT)[order(-end, chr), head(.SD, 1), by = chr]

D12.2noMT.max <- setDT(D12.2noMT)[order(-end, chr), head(.SD, 1), by = chr]

D12.3noMT.max <- setDT(D12.3noMT)[order(-end, chr), head(.SD, 1), by = chr]

D12.4noMT.max <- setDT(D12.4noMT)[order(-end, chr), head(.SD, 1), by = chr]

###D19###

D19.1.noMT.max <- setDT(D19.1.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.2.noMT.max <- setDT(D19.2.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.3.noMT.max <- setDT(D19.3.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.4.noMT.max <- setDT(D19.4.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.5.noMT.max <- setDT(D19.5.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.6.noMT.max <- setDT(D19.6.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.7.noMT.max <- setDT(D19.7.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.8.noMT.max <- setDT(D19.8.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.9.noMT.max <- setDT(D19.9.noMT)[order(-end, chr), head(.SD, 1), by = chr]

D19.10.noMT.max <- setDT(D19.10.noMT)[order(-end, chr), head(.SD, 1), by = chr]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R")

max_vals_all_samples <- rbind(C10.5.1noMT.max, C10.5.2noMT.max, C10.5.3noMT.max, C10.5.4noMT.max, C10.5.5noMT.max, C10.5.6noMT.max, C10.5.7noMT.max, C10.5.8noMT.max, 
                              C12.1noMT.max, C12.2noMT.max, C12.3noMT.max, C12.4noMT.max, C19.1noMT.max, C19.2noMT.max, C19.3noMT.max, C19.4noMT.max, C19.5noMT.max, C19.6noMT.max, 
                              C19.7noMT.max, C19.8noMT.max, C19.9noMT.max, A10.5.1noMT.max, A10.5.2noMT.max, A10.5.3noMT.max, A10.5.4noMT.max,A10.5.5noMT.max, A10.5.6noMT.max, A10.5.7noMT.max, 
                              A10.5.8noMT.max, A10.5.9noMT.max, A10.5.10noMT.max, A10.5.11noMT.max, A10.5.12noMT.max, A10.5.13noMT.max, A10.5.14noMT.max, A12.1noMT.max, 
                              A12.2noMT.max, A12.3noMT.max, A12.4noMT.max, A19.1noMT.max, A19.2noMT.max, A19.3noMT.max, A19.4noMT.max, A19.5noMT.max, A19.6noMT.max, A19.7noMT.max, 
                              A19.8noMT.max, A19.9noMT.max, D10.5.1noMT.max, D10.5.2noMT.max, D10.5.3noMT.max, D10.5.4noMT.max, D10.5.5noMT.max, D10.5.6noMT.max, D10.5.7noMT.max, 
                              D10.5.8noMT.max, D12.1noMT.max, D12.2noMT.max, D12.3noMT.max, D12.4noMT.max, D19.1.noMT.max, D19.2.noMT.max, D19.3.noMT.max, D19.4.noMT.max, 
                              D19.6.noMT.max, D19.7.noMT.max, D19.8.noMT.max, D19.9.noMT.max, D19.10.noMT.max) 

max_vals_all_samples <- setDT(max_vals_all_samples)[order(-end, chr), head(.SD, 1), by = chr]
max_vals_all_samples <- max_vals_all_samples[,c(1,3)]

saveRDS(max_vals_all_samples, "./max_vals_all_samples.RDS")
write.csv(max_vals_all_samples, "max_vals_all_samples.csv")

##############################################################################
#####Separating into separate chromosomes and scaffolds to bin the reads######
##############################################################################

library(GenomicRanges)

#to tile genome need to make a seq info object from genomic ranges package
#source for sizes of chromosomes: https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_017654675.1/
#creating reference file for xenopus chromosomes and sizes (xensizes)
xensizes <- Seqinfo(seqnames=c("Chr1L", "Chr1S", "Chr2L", "Chr5L", "Chr2S", "Chr6L", "Chr3L", "Chr4L", "Chr5S", "Chr7L", "Chr9_10L", "Chr6S", "Chr8L", "Chr4S", "Chr3S", 
                               "Chr9_10S", "Chr7S", "Chr8S", "Sca1", "Sca2", "Sca3", "Sca5", "Sca7", "Sca6", "Sca9", "Sca14", "Sca12", "Sca15", "Sca18", "Sca17", "Sca19", 
                               "Sca13", "Sca11", "Sca4", "Sca22", "Sca20", "Sca21", "Sca8", "Sca23", "Sca25", "Sca24", "Sca26", "Sca27", "Sca29", "Sca28", "Sca10", "Sca30", 
                               "Sca32", "Sca33", "Sca31", "Sca16", "Sca35", "Sca36"),
                    seqlengths=c(233740000, 202413000, 190999800, 171415400, 169305600, 164223600, 161426200, 155250400, 143394000, 139837400, 137811800, 137316000, 135449000, 
                                 132731200, 131962800, 117266400, 113060200, 103978000, 611200, 51800, 49800, 44400, 42800, 42600, 27200, 26400, 26200, 25400, 22200, 22000, 
                                 20000, 19400, 18400, 17000, 16400, 16000, 15200, 14200, 13400, 12800, 12400, 11800, 10000, 8800, 8600, 7400, 6200, 5000, 4800, 4600, 4400, 3000, 
                                 1000),
                    isCircular=c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                                 FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                                 FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
                    genome="Xenopus_laevis_v10.1")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R")

saveRDS(xensizes, "./xensizes.RDS")

xensizes <- readRDS("xensizes.RDS")

#####################################################################
#####Code to Bin ATAC-Seq Peak Files into Bins of a Defined Size#####
#####################################################################

#the dataset to be inputted is found on the ##ATAC-seq data code xenopus v10.1, the ATAC-seq reds without mitochondrial reads
#it is important to note that samples won't always have reads in every scaffold, so you may see the "Error: invalid 'times' argument", but that's fine, its just because that 
#particular sample didn't have reads in that scaffold so the computer is noting that it can't create binned reads for that scaffold because there's nothing to bin without reads
#so we force it to run through that error and it just makes a blank dataset with 0's in it, which is good so we can create a master dataset of all the reads

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R")

xensizes <- readRDS("xensizes.RDS")
chromosomes <- xensizes@seqnames

#this code sets the R session to not put things in scientific notation, this will stop the bins from appearing in scientific notation and messing up with merging
options(scipen = 999)

library(GenomicRanges)
library(stringr)
library(dplyr)
library(tidyr)
library(data.table)

groups <- c("C10.5", "A10.5", "D10.5", "C12", "A12", "D12", "C19", "A19", "D19")

for(group in groups) {
  directory = paste0("~/data/xenopus_ATAC_New/V10.1/Q30/", group, "/noMT")
  setwd(directory)
  files = list.files(pattern="RDS")
  
  for(file in files) {
    file_directory <- paste0(directory, "/", file)
    sample <- readRDS(file_directory)
    for(chromosome in chromosomes) {
      #this creates a binned object along the length of the chromosome
      binsize = 200 #size of the bins going forward
      binschromosome = tileGenome(xensizes[chromosome], tilewidth=binsize, cut.last.tile.in.chrom=TRUE)
      binschromosome <- as.data.frame(binschromosome)
      binschromosome <- binschromosome[c(1,2)]
      binschromosome$end <- binschromosome$start + binsize-1
      
      #we will merge the datasets based on this shared column in both of them (overallbin)
      binschromosome$overallbin <-paste(binschromosome$start, binschromosome$end, sep=",")
      
      #creating breaks along the chromosome to bin the reads, interval is the bins created by the tileGenome function on the desired chromosome
      interval <- binschromosome$start
      
      #this function will find the bin that each read is in based on its starting position
      #here pick a dataset to bin
      sample_and_chromosome <- sample[sample$chr == chromosome,]
      
      sample_and_chromosome$overallbin <- cut(sample_and_chromosome$start, breaks = interval, dig.lab = 50) 
      #dig.lab stops R from putting values into scientific notation, this avoids scientific notation and messing up the merging later because the labels
      #in the shared column would be different
      #ceiling rounds up to the nearest integer
      
      sample_and_chromosome$number_of_bins <- ceiling(sample_and_chromosome$length/binsize)
      
      #editing the first bin column so we can merge it into the master dataframe later based on the bin the read is located in
      sample_and_chromosome$overallbin <-gsub("]", "", as.character(sample_and_chromosome$overallbin))
      
      sample_and_chromosome$overallbin <- substring(sample_and_chromosome$overallbin, 2)
      
      #editing the end (removing 1) of the bin size so the bins don't overlap
      output <- str_split_fixed(sample_and_chromosome$overallbin, ",", 2)
      output <- as.data.frame(output)
      output$V2 <- as.numeric(output$V2)
      output$V2 <- output$V2-1
      sample_and_chromosome$overallbin <-paste(output$V1, output$V2, sep=",")
      sample_and_chromosome$binstart <- output$V1
      sample_and_chromosome$binend <- output$V2
      sample_and_chromosome$binstart <- as.numeric(sample_and_chromosome$binstart)
      sample_and_chromosome$binend <- as.numeric(sample_and_chromosome$binend)
      
      
      #assigning principal key to the dataset so we can add replicate numbers 
      setDT(sample_and_chromosome)[ , PK := .GRP, by = .(chr, start, end, length, abs_summit, pileup, log10.pvalue, log10.qvalue, name, overallbin, number_of_bins,
                                                         binstart, binend)]
      sample_and_chromosome$PK <- paste0('AA', sample_and_chromosome$PK, 'AA')
      
      #creating replicate rows based on the number of bins a read is located within then changing the overallbin size column accordingly
      #this code forces the code to run through errors
      result <- try(sample_and_chromosome[rep(seq(nrow(sample_and_chromosome)), sample_and_chromosome$number_of_bins),])
      if (!inherits(result, "try-error")) {
        sample_and_chromosome <- sample_and_chromosome[rep(seq(nrow(sample_and_chromosome)), sample_and_chromosome$number_of_bins),]
      }
      
      result <- try(sample_and_chromosome %>%
                      group_by(PK) %>%
                      mutate(bin=1:length(PK)))
      if (!inherits(result, "try-error")) {
        sample_and_chromosome <- sample_and_chromosome %>%
          group_by(PK) %>%
          mutate(bin=1:length(PK))
      }
      
      sample_and_chromosome$addinglengthfactor <- (sample_and_chromosome$bin-1)*binsize
      sample_and_chromosome$binstart <- sample_and_chromosome$binstart + sample_and_chromosome$addinglengthfactor
      sample_and_chromosome$binend <- sample_and_chromosome$binend + sample_and_chromosome$addinglengthfactor
      sample_and_chromosome$overallbin <- paste(sample_and_chromosome$binstart, sample_and_chromosome$binend, sep=",")
      
      sample_and_chromosome <- sample_and_chromosome[c(1:12,16)]
      
      #this merges the datasets based on the overallbin
      sample_and_chromosome.merged <- merge(sample_and_chromosome, binschromosome, by = "overallbin", all = T)
      
      sample_and_chromosome.merged <- sample_and_chromosome.merged[,1:13]
      
      #getting the overall counts per bin for the heatmap
      sample_and_chromosome.counts <- table(sample_and_chromosome.merged$overallbin)
      sample_and_chromosome.counts <- as.data.frame(sample_and_chromosome.counts)
      
      sample_and_chromosome.merged$is.interted.read <- ifelse(is.na(sample_and_chromosome.merged$chr), paste("No"), paste("Yes"))
      sample_and_chromosome.no.read <- sample_and_chromosome.merged[sample_and_chromosome.merged$is.interted.read == "No",]
      
      reduce.by.1 <- sample_and_chromosome.counts[sample_and_chromosome.counts$Var1 %in% sample_and_chromosome.no.read$overallbin,]
      sample_and_chromosome.counts <- sample_and_chromosome.counts[!sample_and_chromosome.counts$Var1 %in% reduce.by.1$Var1,]
      reduce.by.1$Freq <- reduce.by.1$Freq-1
      sample_and_chromosome.counts <- rbind(sample_and_chromosome.counts, reduce.by.1)
      reorder <- str_split_fixed(sample_and_chromosome.counts$Var1, ",", 2)
      sample_and_chromosome.counts <- cbind(sample_and_chromosome.counts, reorder)
      sample_and_chromosome.counts$`1` <- as.numeric(sample_and_chromosome.counts$`1`)
      sample_and_chromosome.counts <- sample_and_chromosome.counts[order(sample_and_chromosome.counts$`1`),]
      
      sample_and_chromosome.counts <- sample_and_chromosome.counts[1:2]
      colnames(sample_and_chromosome.counts) <- c("overall.bin", "overall.count")
      sample_and_chromosome.counts$sample.read.present <- ifelse(sample_and_chromosome.counts$overall.count >= 1, paste (1), paste (0))
      
      file_name_no_suffix <- str_sub(file, end=-9)
      names(sample_and_chromosome.counts)[3] <- paste0(file_name_no_suffix, ".read.present")
      
      
      setwd(paste0("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/", group, "/", file_name_no_suffix))
      
      short_chromosome <- chromosome
      if(substr(chromosome, 1, 3) == "Chr") {
        short_chromosome <- substr(chromosome, start=4, nchar(chromosome))
      }
      
      merged_name <- paste0(file_name_no_suffix,"noMT.", short_chromosome, ".RDS")
      saveRDS(sample_and_chromosome.merged, merged_name)
      
      counts_name <- paste0(file_name_no_suffix,"noMT.", short_chromosome, ".counts.RDS")
      sample_and_chromosome.counts <- na.omit(sample_and_chromosome.counts)
      saveRDS(sample_and_chromosome.counts, counts_name)
    }
  }
}

##################################################################################################
#####Combining Binned Data for the Whole Dataset to Make a Master Datasheet of all the Counts#####
##################################################################################################

#####Editing the Data to be Able to Heatmap and PCA it, we will use this data to make figures, we like figures#####

rm(list = ls(all.names = TRUE))

chromosomes = c("1L", "1S", "2L", "5L", "2S", "6L", "3L", "4L", "5S", "7L", "9_10L", "6S", "8L", "4S", "3S", 
                "9_10S", "7S", "8S", "Sca1", "Sca2", "Sca3", "Sca5", "Sca7", "Sca6", "Sca9", "Sca14", "Sca12", 
                "Sca15", "Sca18", "Sca17", "Sca19",  "Sca13", "Sca11", "Sca4", "Sca22", "Sca20", "Sca21", "Sca8", 
                "Sca23", "Sca25", "Sca24", "Sca26", "Sca27", "Sca29", "Sca28", "Sca10", "Sca30", "Sca32", "Sca33", 
                "Sca31", "Sca16", "Sca35", "Sca36")
gc()

superboundy <- NULL
groups <- c("C10.5", "A10.5", "D10.5", "C12", "A12", "D12", "C19", "A19", "D19")
errors <- ""


for(chromosome in chromosomes){
  boundy <- NULL
  for(group in groups){
    directory = paste0("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/", group)
    setwd(directory)
    subdirectories = list.dirs()
    subdirectories <- subdirectories[!subdirectories == "."]
    for(subdirectory in subdirectories){
      setwd(directory)
      setwd(subdirectory)
      file = list.files(pattern=paste0(chromosome,".counts.RDS"))
      sample <- readRDS(file)
      ifelse(is.null(boundy), sample <- sample[c(1,2)], sample <- as.data.frame(sample[2]))
      sample_name <- subdirectory
      sample_name <- substr(sample_name, 3, nchar(sample_name))
      ifelse(is.null(boundy), names(sample)[2] <- paste0(sample_name, ".overall.count"), names(sample)[1] <- 
               paste0(sample_name, ".overall.count"))
      
      if(is.null(boundy)){
        boundy <- sample
      } 
      else{
        if(nrow(boundy) != nrow(sample)){
          errors <- paste(errors, "error!! for ", file, '\n')
          nametopaste <- paste0(sample_name, ".overall.count")
          boundy$dummy <- rep(NA)
          names(boundy)[ncol(boundy)] <- nametopaste
        }
        else {
          boundy <- cbind(boundy, sample)
        }
      }
      
    }
  }
  boundy$overall.bin <- paste0(boundy$overall.bin, ".", chromosome)
  ifelse(is.null(superboundy), superboundy <- boundy, superboundy <- rbind(superboundy, boundy))
}

superboundy$sum <- rowSums(superboundy[2:length(superboundy)])
overall.counts <- superboundy[superboundy$sum != 0, ]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")

saveRDS(overall.counts, "overall.counts.RDS")

#########################################################
#####Formatting Data for PCA on the binned reads data####
#########################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
overall.counts <- readRDS("overall.counts.RDS")

samples <- colnames(overall.counts)
samples <- as.data.frame(samples)

Toverall.counts <- t(overall.counts)
Toverall.counts <- as.data.frame(Toverall.counts)
names(Toverall.counts) <- Toverall.counts[1,]

Toverall.counts[,c(1:70)] <- sapply(Toverall.counts[,c(1:70)], as.numeric)

tsamples <- rownames(Toverall.counts)
tsamples <- as.data.frame(tsamples)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts, "Toverall.counts.RDS")

Toverall.counts.NV <- Toverall.counts[ , which(apply(Toverall.counts, 2, var) != 0)]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts.NV, "Toverall.counts.NV.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
Toverall.counts.NV <-readRDS("Toverall.counts.NV.RDS")

#########################################
#####PCA HERE on all the binned data#####
#########################################

Toverall.counts.pca <- prcomp(Toverall.counts.NV, center = TRUE, scale. = TRUE)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts.pca, "Toverall.counts.pca.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
Toverall.counts.NV <-readRDS("Toverall.counts.NV.RDS")
Toverall.counts.pca <- readRDS("Toverall.counts.pca.RDS")
sampleinfo <- read.csv("sampleinfo.csv")

library(devtools)
library(ggbiplot)

ATACgroups <- sampleinfo$group2
ATACgroups <- as.factor(ATACgroups)

ATACgroupimage <- ggbiplot(Toverall.counts.pca, ellipse=TRUE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(Toverall.counts.NV),  
                           groups=ATACgroups)

###############################################################
###PCA WHEN DROPPING SAMPLES HERE ON THE ALL THE BINNED DATA###
###############################################################

overall.counts.dropped <- overall.counts[,c(1:6,8:32,35,36,39:42,44,48:52,55,57:59,61:70)]

samples <- colnames(overall.counts.dropped)
samples <- as.data.frame(samples)

Toverall.counts.dropped <- t(overall.counts.dropped)
Toverall.counts.dropped <- as.data.frame(Toverall.counts.dropped)
names(Toverall.counts.dropped) <- Toverall.counts.dropped[1,]

Toverall.counts.dropped[,c(1:57)] <- sapply(Toverall.counts.dropped[,c(1:57)], as.numeric)

tsamples <- rownames(Toverall.counts.dropped)
tsamples <- as.data.frame(tsamples)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts.dropped, "Toverall.counts.dropped.RDS")

Toverall.counts.dropped.NV <- Toverall.counts.dropped[ , which(apply(Toverall.counts.dropped, 2, var) != 0)]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts.dropped.NV, "Toverall.counts.dropped.NV.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
Toverall.counts.dropped.NV <-readRDS("Toverall.counts.dropped.NV.RDS")

Toverall.counts.dropped.pca <- prcomp(Toverall.counts.dropped.NV, center = TRUE, scale. = TRUE)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
saveRDS(Toverall.counts.dropped.pca, "Toverall.counts.dropped.pca.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together")
Toverall.counts.dropped.NV <-readRDS("Toverall.counts.dropped.NV.RDS")
Toverall.counts.dropped.pca <- readRDS("Toverall.counts.dropped.pca.RDS")
sampleinfo <- read.csv("sampleinfodropped.csv")

library(devtools)
library(ggbiplot)

ATACgroups <- sampleinfo$group2
ATACgroups <- as.factor(ATACgroups)

ATACgroupimage <- ggbiplot(Toverall.counts.dropped.pca, ellipse=TRUE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(Toverall.counts.dropped.NV),  
                           groups=ATACgroups)

################################################
#####FIGURING OUT WHICH SAMPLES WE CAN DROP#####
################################################

#we need to drop bad samples to be able to PCA it and heatmap properly, so what we are going to do is filter our data based on the log10(qvalue) >= 2, then unbin the data, 
#lump it together (bin) it again (based on the start and end positions of the reads, not into 200 bp sized bins across the whole chromosome) then count the number of reads 
#each sample has compared to the others

#taking binned data and unbinning it
library(data.table)
library(dplyr)
library(stringr)

groups <- c("C10.5", "A10.5", "D10.5", "C12", "A12", "D12", "C19", "A19", "D19")

for(group in groups) {
  directory = paste0("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/", group)
  setwd(directory)
  subdirectories = list.dirs()
  subdirectories <- subdirectories[!subdirectories == "."]
  subdirectories <- subdirectories[- grep("editted bin files", subdirectories)]
  for(subdirectory in subdirectories){
    setwd(directory)
    setwd(subdirectory)
    files = list.files(pattern="RDS")
    files <- files[- grep("counts", files)]
    for(file in files){
      setwd(directory)
      setwd(subdirectory)
      sample <- readRDS(file)
      bins <- table(sample$overallbin)
      bins <- as.data.frame(bins)
      bins <- bins[bins$Freq > 1,]
      above1 <- sample[sample$overallbin %in% bins$Var1,]
      sample <- sample[!sample$overallbin %in% above1$overallbin,]
      toaddback <- above1 %>% group_by(overallbin) %>% slice(which.max(fold_enrichment))
      sample <- sample[!sample$overallbin %in% bins$Var1,]
      sample <- rbind(sample, toaddback)
      sample <- sample[!is.na(sample$overallbin),]
      chr <- sample$chr
      chr <- unique(chr)
      chr <- na.omit(chr)
      #this part makes sure you can add in chr for scaffolds if there are no reads for that scaffold in a particular file
      altchr <- str_sub(file, -9, -1)
      altchr <-  str_replace(altchr, ".RDS", "")
      altchr <- ifelse(substr(altchr, start = 1, stop = 1) == ".", str_replace(altchr, ".", ""), altchr <- altchr)
      altchr <-  str_replace(altchr, " ", "")
      ifelse(length(chr) == 0, chr <- altchr, chr <- chr)
      ifelse(is.na(sample$chr), sample$chr <- paste(chr), paste(chr))
      sample$binstart <- str_extract(sample$overallbin, "[^,]+")
      sample$binstart <- as.numeric(sample$binstart)
      sample <- sample[order(sample$binstart),]
      sample$overallbin.chr <-  paste(sample$overallbin, ",", sample$chr)
      sample[is.na(sample)] <- 0
      savedirectory = list.dirs()
      savedirectory <- savedirectory[!savedirectory == "."]
      setwd(savedirectory)
      name_sample_file <- file
      name_sample_file <- str_sub(name_sample_file, 1, -5)
      name_sample_file <- paste0(name_sample_file, ".edited.bins.RDS")
      saveRDS(sample, name_sample_file)
    }
  }
}

#####reload data and format it for ANOVA#####

library(data.table)
library(dplyr)
library(stringr)
library(tidyverse)

#code below puts all the binned ATAC-Seq reads into one file for each sample

groups <- c("C10.5", "A10.5", "D10.5", "C12", "A12", "D12", "C19", "A19", "D19")

for(group in groups) {
  directory = paste0("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/", group)
  setwd(directory)
  subdirectories = list.dirs()
  subdirectories <- subdirectories[!subdirectories == "."]
  subdirectories <- subdirectories[grep("editted bin files", subdirectories)]
  for(subdirectory in subdirectories){
    setwd(directory)
    setwd(subdirectory)
    files = list.files(pattern="RDS")
    sample_name <- files
    sample_name <- gsub("(noMT).*", "\\1", sample_name)
    sample_name <- str_replace(sample_name, "noMT", "")
    sample_name <- unique(sample_name)
    sample <- list.files(pattern = ".RDS") %>%
      map(readRDS) %>% 
      bind_rows()
    name_sample_file <- file
    setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova")
    sample_name <- paste(sample_name, ".all.ATAC.reads.RDS")
    sample_name <- str_replace(sample_name, " ", "") 
    saveRDS(sample, sample_name)
  }
}

#Formatting the one file of all ATAC-seq reads for ANOVA
#we need each file to have the same number of rows, the first column needs to be the bins, the following columns are the fold-enrichment
#for each sample

#making sure all samples have the same number of rows
#finding how many rows each sample file has
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova")
files = list.files(pattern="RDS")
bindy <- data.frame(matrix(ncol = 1, nrow = 1))
files <- files[- grep("rowcounts", files)]

for(file in files){
  sample <- readRDS(file)
  sample_name <- file
  rows_sample <- nrow(sample)
  names(rows_sample) <- paste(sample_name, "rows")
  bindy <- cbind(bindy, rows_sample)
  names(bindy)[length(names(bindy))]<-sample_name 
  rownames(bindy) <- "number.of.rows"
}

bindy <- bindy[, -which(names(bindy) == "matrix.ncol...1..nrow...1.")]

saveRDS(bindy, "rowcounts_new.RDS")

#using a correct masterfile to remove bad rows from other files
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova")
masterfile <- readRDS("A10.5.1.all.ATAC.reads.RDS")
files = list.files(pattern="RDS")
files <- files[- grep("rowcounts", files)]

for(file in files){
  sample <- readRDS(file)
  sample_name <- file
  diffy <- setdiff(sample$overallbin.chr, masterfile$overallbin.chr)
  diffy <- as.data.frame(diffy)
  ifelse(length(diffy) == 0, sample <-sample, sample <- sample[!sample$overallbin.chr %in% diffy$diffy,])
  saveRDS(sample, sample_name)
}

#making a new dataframe to get the information we need to run the anova

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova")
files <- list.files()
files <- files[- grep("rowcounts", files)]
files <- files[- grep("test", files)]

bindy <- data.frame(matrix(ncol = 1, nrow = 1))

for(file in files){
  sample <- readRDS(file)
  sample_name <- file
  sample_name <- gsub(".all.ATAC.reads.RDS", "", sample_name)
  names(sample)[16] <- paste(sample_name, "overallbin_chr")
  names(sample)[8] <- paste(sample_name, "fold_enrichment")
  bindy <- cbind(bindy, sample[16])
  bindy <- cbind(bindy, sample[8])
}  

bindy <- bindy[, -which(names(bindy) == "matrix.ncol...1..nrow...1.")]

saveRDS(bindy, "samplebins.pvals.RDS")

##############################################################################################################################
###AT THIS POINT SAMPLES WERE FILTERED BASED ON LOG10(QVALUE) >=2, NEED TO REWRITE CODE TO DO THAT HERE AS I CAN'T FIND IT?###
##############################################################################################################################

####################################
#####Code to Lump Bins Together#####
####################################
#this creates a dataset with all the reads for every sample grouped in a big bin which spans the smallest start and largest end
#for all the samples
#grab by chr: start, end, fold enrichment and name (PK)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")

chm_names = c("Chr1L", "Chr1S", "Chr2L", "Chr5L", "Chr2S", "Chr6L", "Chr3L", "Chr4L", "Chr5S", "Chr7L", "Chr9_10L", 
              "Chr6S", "Chr8L", "Chr4S", "Chr3S","Chr9_10S", "Chr7S", "Chr8S", "Sca1", "Sca2", "Sca3", "Sca5", "Sca7", "Sca6", "Sca9", "Sca14", 
              "Sca12", "Sca15", "Sca18", "Sca17", "Sca19","Sca13", "Sca11", "Sca4", "Sca22", "Sca20", 
              "Sca21", "Sca8", "Sca23", "Sca25", "Sca24", "Sca26", "Sca27", "Sca29", "Sca28", "Sca10", "Sca30", 
              "Sca32", "Sca33", "Sca31", "Sca16", "Sca35", "Sca36")

#loading in all the files
files <- list.files()

for(file in files) {
  RDS <- readRDS(file)
  RDS$visited <- rep(FALSE)
  saveRDS(RDS, file = file)
}

files <- list.files()

#getting the name of the files, then how many files there are to create the blank dataframe we are going to put the data into
file_names <- gsub(".all.ATAC.reads.qval.RDS", "", files)
length_names <- length(file_names)
length_names <- length_names*4+1

#making the blank data frame based on above
bucket_df <- matrix(data = NA, nrow = 1, ncol = length_names)
bucket_df <- as.data.frame(bucket_df)
names(bucket_df)[1] <- "Chr"

#setting the names of the blank dataframe
for(index in 1:length(file_names)){
  file_name <- file_names[index]
  names(bucket_df)[(index-1)*4 + 2] <- paste0(file_name, ".start")
  names(bucket_df)[(index-1)*4 + 3] <- paste0(file_name, ".end")
  names(bucket_df)[(index-1)*4 + 4] <- paste0(file_name, ".fold_enrichment")
  names(bucket_df)[(index-1)*4 + 5] <- paste0(file_name, ".name")
}

#loop to bucket reads together into the blank dataframe
for(chm_name in chm_names) { 
  for(file1 in files) {
    RDS1 <- readRDS(file1)
    #this is making sure we can save the file again without dropping anything and making sure that we know all lines were examined for overlaps
    original_RDS1 <- RDS1
    RDS1 <- RDS1[RDS1$chr == chm_name,]
    #here were making sure RDS1 still has rows to read, if not to skip it
    if(nrow(RDS1) > 0) {
      for(index1 in 1:nrow(RDS1)) {
        line1 <- RDS1[index1,]
        #here were creating a visited column to make sure no reads are taken more than once
        if(line1$visited == FALSE) { 
          original_RDS1[match(line1$name,original_RDS1$name),]$visited <- TRUE
          bucket_df[nrow(bucket_df)+1,] <- 0
          
          insert_row <- nrow(bucket_df)
          bucket_df[insert_row, 1] <- line1$chr
          
          
          file_name <- gsub(".all.ATAC.reads.qval.RDS", "", file1)
          
          #putting the proper names into the blank dataframe
          #start position
          start_name <- paste0(file_name, ".start")
          start_col <- grep(start_name, colnames(bucket_df))
          bucket_df[insert_row, start_col] <- line1$start.x
          #end position
          start_name <- paste0(file_name, ".end")
          start_col <- grep(start_name, colnames(bucket_df))
          bucket_df[insert_row, start_col] <- line1$end.x
          #fold enrichment
          start_name <- paste0(file_name, ".fold_enrichment")
          start_col <- grep(start_name, colnames(bucket_df))
          bucket_df[insert_row, start_col] <- line1$fold_enrichment
          #the unique name of that read in that specific file
          start_name <- paste0(file_name, ".name")
          start_col <- grep(start_name, colnames(bucket_df))
          bucket_df[insert_row, start_col] <- line1$name
          
          
          for(file2 in files) {
            #make sure file2 is not file1
            if(file2 != file1){
              RDS2 <- readRDS(file2)
              original_RDS2 <- RDS2
              RDS2 <- RDS2[RDS2$chr == chm_name,]
              #here were making sure RDS2 still has rows to read, if not to skip it
              if(nrow(RDS2) > 0) {
                for(index2 in 1:nrow(RDS2)){
                  line2 <- RDS2[index2,]
                  if(line2$visited == FALSE) {
                    
                    #here if an overlap is true in a unvisited line of RDS2 we take the overlapped read and put it beside the first file's read in the blank dataframe
                    overlap <- FALSE
                    if((line1$start.x <= line2$end.x && line1$end.x >= line2$start.x) || (line2$start.x <= line1$end.x && line2$end.x >= line1$start.x)){
                      overlap <- TRUE
                    }
                    
                    #if the overlap was true, set visited to true based on the row that the overlap was found
                    if(overlap){
                      original_RDS2[match(line2$name,original_RDS2$name),]$visited <- TRUE
                      
                      file_name_2 <- gsub(".all.ATAC.reads.qval.RDS", "", file2)
                      names(bucket_df)
                      
                      #putting the proper names into the blank dataframe
                      #start position
                      start_name <- paste0(file_name_2, ".start")
                      start_col <- grep(start_name, colnames(bucket_df))
                      bucket_df[insert_row, start_col] <- line2$start.x
                      #end position
                      start_name <- paste0(file_name_2, ".end")
                      start_col <- grep(start_name, colnames(bucket_df))
                      bucket_df[insert_row, start_col] <- line2$end.x
                      #fold enrichment
                      start_name <- paste0(file_name_2, ".fold_enrichment")
                      start_col <- grep(start_name, colnames(bucket_df))
                      bucket_df[insert_row, start_col] <- line2$fold_enrichment
                      #the unique name of that read in that specific file
                      start_name <- paste0(file_name_2, ".name")
                      start_col <- grep(start_name, colnames(bucket_df))
                      bucket_df[insert_row, start_col] <- line2$name
                    }
                  }
                }
              }
              #saving the 2nd file with all the updated visited parameters
              saveRDS(original_RDS2, file = file2)
            }
          }
          #saving the 1st file with all the updated visited parameters
          saveRDS(original_RDS1, file = file1)
        }
      }
    }
  }
}

bucket_df <- na.omit(bucket_df)

saveRDS(bucket_df, "bucket_df.RDS")

write.csv(bucket_df, "bucket_df.csv")

#here we are adding the smallest start and biggest end found across each row to create the masterbin sizes
bucket_df$bucket_start <- rep(NA)
bucket_df$bucket_end <- rep(NA)

start_seq <- seq(2,length(bucket_df), by=4)
end_seq <- seq(3,length(bucket_df), by=4)

for(index in 1:nrow(bucket_df)) {
  min_start<- min(bucket_df[index, start_seq][bucket_df[index, start_seq] > 0])
  max_end <- max(bucket_df[index, end_seq])
  bucket_df[index,]$bucket_start <- min_start
  bucket_df[index,]$bucket_end <- max_end
}

#put the big bucket columns at the front
bucket_df_reordered <- bucket_df[,c(1,286,287,2:285)]

#getting column names
enrichment_seq <- seq(6,length(bucket_df), by=4)
notenrichment_seq <- 4:length(bucket_df_reordered)
diffy <- notenrichment_seq[!notenrichment_seq %in% enrichment_seq]

bucket_df_reordered <- bucket_df_reordered[,c(1:3,enrichment_seq,diffy)]

bucketnames <- names(bucket_df)
bucketnames_reordered <- names(bucket_df_reordered)

bucket_names_sorted <- bucket_df_reordered %>% arrange(Chr, bucket_start)

#assigning primary key to the dataset based on the Chr, the overall bucket start and end

library(dplyr)
library(tidyr)
library(stringr)
library(data.table)

setDT(bucket_names_sorted)[ , PK := .GRP, by = .(Chr, bucket_start, bucket_end)]

bucket_names_sorted <- bucket_names_sorted[,c(288,1:287)]
bucket_names_sorted$PK <- paste(bucket_names_sorted$Chr,"_", bucket_names_sorted$PK)
bucket_names_sorted$PK <- gsub(" ", "", bucket_names_sorted$PK)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")
saveRDS(bucket_names_sorted, "bucket_names_sorted.RDS")

#Filtering out rows and samples from the data with getting the row/column sums and row/column counts

bucket_names_sorted$enrichment_sum <- rowSums(bucket_names_sorted[,c(5:75)])
bucket_names_sorted$counts <- rowSums(bucket_names_sorted[,c(5:75)]>0)

countsdf <- bucket_names_sorted[,c(1:75,289,290)]
write.csv(countsdf, "countsdf.csv")

counts_per_sample <- matrix(data= NA, nrow =2, ncol = 71)
counts_per_sample <- as.data.frame(counts_per_sample)
write.csv(counts_per_sample, "counts_per_sample.csv")
saveRDS(countsdf, "countsdf.RDS")

##########################################################################################################################################################################
###Here we went into excel to see what were the counts per row as well as per sample, we found out which samples to drop based on their counts. Samples with 37 or less### 
#counts will be dropped, exception is C19.6 to keep the C19 group with 3 samples#########################################################################################
###########################################################################################################################################################################

countsdf <- readRDS("countsdf.RDS")
samples.to.drop <- read.csv("samples to drop.csv")
samples.to.drop <- na.omit(samples.to.drop)

under37 <- samples.to.drop[samples.to.drop$All.Chr < 37,]
above37 <- samples.to.drop[samples.to.drop$All.Chr > 37,]

good.samples <- countsdf[-c(6:8,14:18,20,26,27,29,32,38,45,47:49,51,53,55:57,67,69,70,72:77)]

good.samples$counts <- rowSums(good.samples[,c(5:45)]>0)

###drop rows with counts below 
good.samples <- good.samples[good.samples$counts >9,]

saveRDS(good.samples, "good.samples.RDS")

########################################
#####PCA and Heatmap on lumped data#####
########################################

####################################################
#####PCA on all the data before cutting samples#####
####################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")

bucket_names_sorted <- readRDS("bucket_names_sorted.RDS")

PCAdf <- bucket_names_sorted[,c(1,5:75)]

saveRDS(PCAdf, "PCAdf.RDS")

tPCAdf <- t(PCAdf)
tPCAdf <- as.data.frame(tPCAdf)

colnames(tPCAdf) <- tPCAdf[1,]
tPCAdf <- tPCAdf[2:8611,]

tPCAdf <- mutate_all(tPCAdf, function(x) as.numeric(as.character(x)))

tPCAdf <- na.omit(tPCAdf)

tPCAdf.pca <- prcomp(tPCAdf, center = TRUE, scale. = TRUE)

sampleinfo <- read.csv("SampleInfoforPCA.csv")
xenopusgroups <- sampleinfo$Overall_Group
xenopusgroups <- as.factor(xenopusgroups)

library(devtools)
library(plyr)
library(dplyr)
library(ggbiplot)

PCAimage <- ggbiplot(tPCAdf.pca,ellipse=TRUE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCAdf), groups=xenopusgroups)

##############################################
#####PCA on data with bad samples dropped#####
##############################################
library(dplyr)

#rerun the filtering code first before starting this again to add in the samples that need to kept

good.samples <- readRDS("good.samples.RDS")

good.samplesPCA <- good.samples[,c(1,5:45)]

saveRDS(good.samplesPCA, "good.samplesPCA.RDS")

Tgood.samplesPCA <- t(good.samplesPCA)
Tgood.samplesPCA <- as.data.frame(Tgood.samplesPCA)

colnames(Tgood.samplesPCA) <- Tgood.samplesPCA[1,]
Tgood.samplesPCA <- Tgood.samplesPCA[2:45,]

Tgood.samplesPCA <- mutate_all(Tgood.samplesPCA, function(x) as.numeric(as.character(x)))

Tgood.samplesPCA <- na.omit(Tgood.samplesPCA)

Tgood.samplesPCA.pca <- prcomp(Tgood.samplesPCA, center = TRUE, scale. = TRUE)

sampleinfo <- read.csv("SampleInfoforPCAGoodSamples.csv")

xenopusgroups <- sampleinfo$Overall_Group
xenopusgroups <- as.factor(xenopusgroups)

library(devtools)
library(plyr)
library(dplyr)
library(ggbiplot)

PCAimage <- ggbiplot(Tgood.samplesPCA.pca, ellipse=TRUE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(Tgood.samplesPCA.pca),  
                     groups=xenopusgroups)

PCAimage <- ggbiplot(Tgood.samplesPCA.pca, ellipse=FALSE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(Tgood.samplesPCA),  
                     groups=xenopusgroups)

################
###scree plot###
################

#calculate total variance explained by each principal component
var_explained = Tgood.samplesPCA.pca$sdev^2 / sum(Tgood.samplesPCA.pca$sdev^2)

#create scree plot, this shows that the data is not so great...
library(ggplot2)

qplot(c(1:41), var_explained) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Variance Explained") +
  ggtitle("Scree Plot") +
  ylim(0, 1)

###################################
#####Trying heatmap2 old data#####
###################################

#library(gplots)

#heatmapdf <- bucket_names_sorted[,c(1,2,5:75)]

#remove all "fold_enrichment" from the titles
#names(heatmapdf) <- sub(".fold_enrichment", "", names(heatmapdf))

#heatmapdfmatrix <- heatmapdf[,c(3:73)]

##########################
####Heatmap2 new data#####
##########################

#This code still needs work done to get the image right

library(gplots)

#rerun the filtering code first before starting this again to add in the samples that need to kept
good.samples <- readRDS("good.samples.RDS")

heatmapdf <- good.samples[,c(1,5:45)]
names(heatmapdf) <- sub(".fold_enrichment", "", names(heatmapdf))

heatmapdf <- as.matrix(heatmapdf)
rownames(heatmapdf) <- heatmapdf[,1]

heatmapdf <- heatmapdf[,2:42]

mode(heatmapdf) = "numeric"

require(graphics)
require(grDevices)

jpeg(file="heatmap2.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <- heatmap.2(heatmapdf, col =grDevices::heat.colors(25), Rowv = TRUE, Colv = TRUE, margins=c(9,9), 
                          dendrogram = "both", scale = "row", symkey=FALSE, ylab = "PK", xlab = "Sample")
#plot(heatmapimage)
dev.off()

#################################################################################################
#####Creating Files to Create Images of Chromosome with Reads Highlighted: A Type of Heatmap#####
#################################################################################################

###############################################################
###Using the Qvalue Filtered Data Here With  Dropped Samples###
###############################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")

good.samples <- readRDS("good.samples.RDS")

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")


#separating out the samples into their respective groups

#add back the PK, chr, start and end positions

addmeback <- good.samples[,1:4]

#############
###Alcohol###
#############

A10.5_qval_samples <- good.samples[,grep("A10.5", colnames(good.samples))]
  
A10.5_qval_samples <- cbind(addmeback, A10.5_qval_samples)

A10.5_qval_samples$count <- rowSums(A10.5_qval_samples[5:10] > 0)

A10.5_qval_samples_at_least_1 <- A10.5_qval_samples[A10.5_qval_samples$count >= 1,]

A12_qval_samples <- good.samples[,grep("A12", colnames(good.samples))]

A12_qval_samples <- cbind(addmeback, A12_qval_samples)

A12_qval_samples$count <- rowSums(A12_qval_samples[5:7] > 0)

A12_qval_samples_at_least_1 <- A12_qval_samples[A12_qval_samples$count >= 1,]

A19_qval_samples <- good.samples[,grep("A19", colnames(good.samples))]

A19_qval_samples <- cbind(addmeback, A19_qval_samples)

A19_qval_samples$count <- rowSums(A19_qval_samples[5:10] > 0)

A19_qval_samples_at_least_1 <- A19_qval_samples[A19_qval_samples$count >= 1,]

#############
###Control###
#############

C10.5_qval_samples <- good.samples[,grep("C10.5", colnames(good.samples))]

C10.5_qval_samples <- cbind(addmeback, C10.5_qval_samples)

C10.5_qval_samples$count <- rowSums(C10.5_qval_samples[5:11] > 0)

C10.5_qval_samples_at_least_1 <- C10.5_qval_samples[C10.5_qval_samples$count >= 1,]

C12_qval_samples <- good.samples[,grep("C12", colnames(good.samples))]

C12_qval_samples <- cbind(addmeback, C12_qval_samples)

C12_qval_samples$count <- rowSums(C12_qval_samples[5:8] > 0)

C12_qval_samples_at_least_1 <- C12_qval_samples[C12_qval_samples$count >= 1,]

C19_qval_samples <- good.samples[,grep("C19", colnames(good.samples))]

C19_qval_samples <- cbind(addmeback, C19_qval_samples)

C19_qval_samples$count <- rowSums(C19_qval_samples[5:7] > 0)

C19_qval_samples_at_least_1 <- C19_qval_samples[C19_qval_samples$count >= 1,]

##########
###DEAB###
##########

D10.5_qval_samples <- good.samples[,grep("D10.5", colnames(good.samples))]

D10.5_qval_samples <- cbind(addmeback, D10.5_qval_samples)

D10.5_qval_samples$count <- rowSums(D10.5_qval_samples[5:9] > 0)

D10.5_qval_samples_at_least_1 <- D10.5_qval_samples[D10.5_qval_samples$count >= 1,]

D12_qval_samples <- good.samples[,grep("D12", colnames(good.samples))]

D12_qval_samples <- cbind(addmeback, D12_qval_samples)

D12_qval_samples$count <- rowSums(D12_qval_samples[5:8] > 0)

D12_qval_samples_at_least_1 <- D12_qval_samples[D12_qval_samples$count >= 1,]

D19_qval_samples <- good.samples[,grep("D19", colnames(good.samples))]

D19_qval_samples <- cbind(addmeback, D19_qval_samples)

D19_qval_samples$count <- rowSums(D19_qval_samples[5:7] > 0)

D19_qval_samples_at_least_1 <- D19_qval_samples[D19_qval_samples$count >= 1,]

#save all the things
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

saveRDS(A10.5_qval_samples, "A10.5_qval_samples.RDS")
saveRDS(A12_qval_samples, "A12_qval_samples.RDS")
saveRDS(A19_qval_samples, "A19_qval_samples.RDS")

saveRDS(A10.5_qval_samples_at_least_1, "A10.5_qval_samples_at_least_1.RDS")
saveRDS(A12_qval_samples_at_least_1, "A12_qval_samples_at_least_1.RDS")
saveRDS(A19_qval_samples_at_least_1, "A19_qval_samples_at_least_1.RDS")

saveRDS(C10.5_qval_samples, "C10.5_qval_samples.RDS")
saveRDS(C12_qval_samples, "C12_qval_samples.RDS")
saveRDS(C19_qval_samples, "C19_qval_samples.RDS")

saveRDS(C10.5_qval_samples_at_least_1, "C10.5_qval_samples_at_least_1.RDS")
saveRDS(C12_qval_samples_at_least_1, "C12_qval_samples_at_least_1.RDS")
saveRDS(C19_qval_samples_at_least_1, "C19_qval_samples_at_least_1.RDS")

saveRDS(D10.5_qval_samples, "D10.5_qval_samples.RDS")
saveRDS(D12_qval_samples, "D12_qval_samples.RDS")
saveRDS(D19_qval_samples, "D19_qval_samples.RDS")

saveRDS(D10.5_qval_samples_at_least_1, "D10.5_qval_samples_at_least_1.RDS")
saveRDS(D12_qval_samples_at_least_1, "D12_qval_samples_at_least_1.RDS")
saveRDS(D19_qval_samples_at_least_1, "D19_qval_samples_at_least_1.RDS")

###################################################
###Making the Figure with the qval filtered data###
###################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

A10.5_qval_samples_at_least_1 <- readRDS("A10.5_qval_samples_at_least_1.RDS")
A12_qval_samples_at_least_1 <- readRDS("A12_qval_samples_at_least_1.RDS")
A19_qval_samples_at_least_1 <- readRDS("A19_qval_samples_at_least_1.RDS")

C10.5_qval_samples_at_least_1 <- readRDS("C10.5_qval_samples_at_least_1.RDS")
C12_qval_samples_at_least_1 <- readRDS("C12_qval_samples_at_least_1.RDS")
C19_qval_samples_at_least_1 <- readRDS("C19_qval_samples_at_least_1.RDS")

D10.5_qval_samples_at_least_1 <- readRDS("D10.5_qval_samples_at_least_1.RDS")
D12_qval_samples_at_least_1 <- readRDS("D12_qval_samples_at_least_1.RDS")
D19_qval_samples_at_least_1 <- readRDS("D19_qval_samples_at_least_1.RDS")


chm_name = c("Chr1L", "Chr1S", "Chr2L", "Chr5L", "Chr2S", "Chr6L", "Chr3L", "Chr4L", "Chr5S", "Chr7L", "Chr9_10L", "Chr6S", "Chr8L", "Chr4S", "Chr3S", 
             "Chr9_10S", "Chr7S", "Chr8S", "Sca1", "Sca2", "Sca3", "Sca5", "Sca7", "Sca6", "Sca9", "Sca14", 
             "Sca12", "Sca15", "Sca18", "Sca17", "Sca19","Sca13", "Sca11", "Sca4", "Sca22", "Sca20", 
             "Sca21", "Sca8", "Sca23", "Sca25", "Sca24", "Sca26", "Sca27", "Sca29", "Sca28", "Sca10", "Sca30", 
             "Sca32", "Sca33", "Sca31", "Sca16", "Sca35", "Sca36")

chm_length = c(233740000, 202413000, 190999800, 171415400, 169305600, 164223600, 161426200, 155250400, 143394000, 139837400, 137811800, 137316000, 135449000, 
               132731200, 131962800, 117266400, 113060200, 103978000, 611200, 51800, 49800, 44400, 42800, 42600, 27200, 26400, 26200, 25400, 22200, 22000, 
               20000, 19400, 18400, 17000, 16400, 16000, 15200, 14200, 13400, 12800, 12400, 11800, 10000, 8800, 8600, 7400, 6200, 5000, 4800, 4600, 4400, 3000, 
               1000)

#to zoom set the chm length for the desired chromosome to a new length as per this code here:
chm_length_zoom_start <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                           0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)

chm_length_zoom_end <- c(233740000, 202413000, 190999800, 171415400, 169305600, 164223600, 161426200, 155250400, 143394000, 139837400, 137811800, 137316000, 135449000, 
                         132731200, 131962800, 117266400, 113060200, 103978000, 611200, 51800, 49800, 44400, 42800, 42600, 27200, 26400, 26200, 25400, 22200, 22000, 
                         20000, 19400, 18400, 17000, 16400, 16000, 15200, 14200, 13400, 12800, 12400, 11800, 10000, 8800, 8600, 7400, 6200, 5000, 4800, 4600, 4400, 3000, 
                         1000)

i<-1

for(i in 1:length(chm_name)){
  plot.new() 
  curr_chm_length <- chm_length[i]
  #filter all 
  filter_chm <- chm_name[i]
  pdf(paste0("plot",filter_chm,".pdf"))
  
  height_bottom = 0
  height_top = 0.1 
  
  ##zoom parameters
  ###TO ZOOM IN CHANGE THE CHR_START PARAMETER HERE TO WHATEVER IS NEEDED!!!!!!###
  chr_start = chm_length_zoom_start[i]
  chr_end = chm_length_zoom_end[i]
  Chr.length = chr_end - chr_start
  
  C10.5_qval_samples_at_least_1.Chr <- C10.5_qval_samples_at_least_1[C10.5_qval_samples_at_least_1$Chr == filter_chm,]
  A10.5_qval_samples_at_least_1.Chr <- A10.5_qval_samples_at_least_1[A10.5_qval_samples_at_least_1$Chr == filter_chm,]
  D10.5_qval_samples_at_least_1.Chr <- D10.5_qval_samples_at_least_1[D10.5_qval_samples_at_least_1$Chr == filter_chm,]
  C12_qval_samples_at_least_1.Chr <- C12_qval_samples_at_least_1[C12_qval_samples_at_least_1$Chr == filter_chm,]
  A12_qval_samples_at_least_1.Chr <- A12_qval_samples_at_least_1[A12_qval_samples_at_least_1$Chr == filter_chm,]
  D12_qval_samples_at_least_1.Chr <- D12_qval_samples_at_least_1[D12_qval_samples_at_least_1$Chr == filter_chm,]
  C19_qval_samples_at_least_1.Chr <- C19_qval_samples_at_least_1[C19_qval_samples_at_least_1$Chr == filter_chm,]
  A19_qval_samples_at_least_1.Chr <- A19_qval_samples_at_least_1[A19_qval_samples_at_least_1$Chr == filter_chm,]
  D19_qval_samples_at_least_1.Chr <- D19_qval_samples_at_least_1[D19_qval_samples_at_least_1$Chr == filter_chm,]
  
  C10.5_qval_samples_at_least_1.Chr <- C10.5_qval_samples_at_least_1.Chr[C10.5_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  C10.5_qval_samples_at_least_1.Chr <- C10.5_qval_samples_at_least_1.Chr[C10.5_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  A10.5_qval_samples_at_least_1.Chr <- A10.5_qval_samples_at_least_1.Chr[A10.5_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  A10.5_qval_samples_at_least_1.Chr <- A10.5_qval_samples_at_least_1.Chr[A10.5_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  D10.5_qval_samples_at_least_1.Chr <- D10.5_qval_samples_at_least_1.Chr[D10.5_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  D10.5_qval_samples_at_least_1.Chr <- D10.5_qval_samples_at_least_1.Chr[D10.5_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  C12_qval_samples_at_least_1.Chr <- C12_qval_samples_at_least_1.Chr[C12_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  C12_qval_samples_at_least_1.Chr <- C12_qval_samples_at_least_1.Chr[C12_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  A12_qval_samples_at_least_1.Chr <- A12_qval_samples_at_least_1.Chr[A12_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  A12_qval_samples_at_least_1.Chr <- A12_qval_samples_at_least_1.Chr[A12_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  D12_qval_samples_at_least_1.Chr <- D12_qval_samples_at_least_1.Chr[D12_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  D12_qval_samples_at_least_1.Chr <- D12_qval_samples_at_least_1.Chr[D12_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  C19_qval_samples_at_least_1.Chr <- C19_qval_samples_at_least_1.Chr[C19_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  C19_qval_samples_at_least_1.Chr <- C19_qval_samples_at_least_1.Chr[C19_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  A19_qval_samples_at_least_1.Chr <- A19_qval_samples_at_least_1.Chr[A19_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  A19_qval_samples_at_least_1.Chr <- A19_qval_samples_at_least_1.Chr[A19_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  D19_qval_samples_at_least_1.Chr <- D19_qval_samples_at_least_1.Chr[D19_qval_samples_at_least_1.Chr$bucket_start > chr_start,]
  D19_qval_samples_at_least_1.Chr <- D19_qval_samples_at_least_1.Chr[D19_qval_samples_at_least_1.Chr$bucket_start < chr_end,]
  
  left1 = C10.5_qval_samples_at_least_1.Chr[1, "bucket_start"]/Chr.length
  right1 = C10.5_qval_samples_at_least_1.Chr[1, "bucket_end"]/Chr.length
  
  #left = height_bottom
  #right = height_top
  #height_top = left1
  #height_bottom = right1
  
  left1 = 0.15
  right1 = 0.22
  
  Chr.length = chr_end - chr_start
  index = chr_end
  
  startInd = 0
  endInd = Chr.length
  
  plot.new()
  segments(0.15, 0.15, 0.15, 0.85, col = rgb(0,0,0), lwd = 3) #4th value in rgb() is opacity
  
  text(0.1, 0.85, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85, 0.15, 0.85, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07, 0.15, 0.85-0.07, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*2, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*2, 0.15, 0.85-0.07*2, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*3, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*3, 0.15, 0.85-0.07*3, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*4, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*4, 0.15, 0.85-0.07*4, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*5, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*5, 0.15, 0.85-0.07*5, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*6, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*6, 0.15, 0.85-0.07*6, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*7, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*7, 0.15, 0.85-0.07*7, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*8, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*8, 0.15, 0.85-0.07*8, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*9, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.85-0.07*9, 0.15, 0.85-0.07*9, col = rgb(0,0,0,0.25))
  
  text(0.1, 0.85-0.07*10, formatC(index, format = "e", digits = 2), cex = 0.5)
  index = index - Chr.length * 0.1
  segments(0.85, 0.15, 0.15, 0.15, col = rgb(0,0,0,0.25))
  
  Title <- filter_chm
  ifelse(substr(Title,1,3) == "Sca", Title <- Title, Title <- paste0(filter_chm))
  
  text(0.5, 1, Title, cex = 2)
  
  text(0, 0.5, "Basepair Position", cex = 1, srt=-90)
  
  
  colour = "green"
  for(index in C10.5_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    print(height_top)
    print(height_bottom)
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "C10.5", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  
  colour = "red"
  for(index in A10.5_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "A10.5", col = colour, srt=-90)
  
  
  colour = "blue"
  left1 = right1
  right1 = right1 + 0.07
  for(index in D10.5_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "D10.5", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "darkgreen"
  for(index in C12_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "C12", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "darkred"
  for(index in A12_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "A12", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "darkblue"
  for(index in D12_qval_samples_at_least_1.Chr[, "bucket_start"]){
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "D12", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "lightgreen"
  for(index in C19_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "C19", col = colour, srt=-90)
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "orange"
  for(index in A19_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "A19", col = colour, srt=-90)
  
  
  left1 = right1
  right1 = right1 + 0.07
  colour = "lightblue"
  for(index in D19_qval_samples_at_least_1.Chr[, "bucket_start"]){
    print(index)
    height_top = (index-chr_start)/Chr.length*0.7+0.15
    height_bottom = height_top+0.0025
    polygon(c(left1, left1, right1, right1), c(height_bottom, height_top, height_top, height_bottom), col = colour, border = NA)
  }
  text(left1*0.5+right1*0.5, 0.05, "D19", col = colour, srt=-90)
  
  dev.off()
  
}

#########################################################################################
###Using the qval data with at least one read to try to make the heatmap and PCA again###
#########################################################################################

##############################################################################
###Using average enrichment value of the qval data with at least one read ###
##############################################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

A10.5_qval_samples_at_least_1 <- readRDS("A10.5_qval_samples_at_least_1.RDS")
A12_qval_samples_at_least_1 <- readRDS("A12_qval_samples_at_least_1.RDS")
A19_qval_samples_at_least_1 <- readRDS("A19_qval_samples_at_least_1.RDS")

C10.5_qval_samples_at_least_1 <- readRDS("C10.5_qval_samples_at_least_1.RDS")
C12_qval_samples_at_least_1 <- readRDS("C12_qval_samples_at_least_1.RDS")
C19_qval_samples_at_least_1 <- readRDS("C19_qval_samples_at_least_1.RDS")

D10.5_qval_samples_at_least_1 <- readRDS("D10.5_qval_samples_at_least_1.RDS")
D12_qval_samples_at_least_1 <- readRDS("D12_qval_samples_at_least_1.RDS")
D19_qval_samples_at_least_1 <- readRDS("D19_qval_samples_at_least_1.RDS")

#ok so we need to make a dataset where the samples are binned into one because otherwise I don't think we'll see anything yet again, so let's try to give that a whirl
#lets try taking the average of the enrichment values for the PCA and heatmap and go from there

A10.5_qval_samples_at_least_1$avg_enrichment <- rowSums(A10.5_qval_samples_at_least_1[5:10])/6

A10.5_qval_heatmap.avg <- A10.5_qval_samples_at_least_1[,c(1:4,12)]
names(A10.5_qval_heatmap.avg)[5] <- "A10.5_avg_enrichment"

C10.5_qval_samples_at_least_1$avg_enrichment <- rowSums(C10.5_qval_samples_at_least_1[5:11])/7

C10.5_qval_heatmap.avg <- C10.5_qval_samples_at_least_1[,c(1:4,13)]
names(C10.5_qval_heatmap.avg)[5] <- "C10.5_avg_enrichment"

D10.5_qval_samples_at_least_1$avg_enrichment <- rowSums(D10.5_qval_samples_at_least_1[5:9])/5

D10.5_qval_heatmap.avg <- D10.5_qval_samples_at_least_1[,c(1:4,11)]
names(D10.5_qval_heatmap.avg)[5] <- "D10.5_avg_enrichment"

A12_qval_samples_at_least_1$avg_enrichment <- rowSums(A12_qval_samples_at_least_1[5:7])/3

A12_qval_heatmap.avg <- A12_qval_samples_at_least_1[,c(1:4,9)]
names(A12_qval_heatmap.avg)[5] <- "A12_avg_enrichment"

C12_qval_samples_at_least_1$avg_enrichment <- rowSums(C12_qval_samples_at_least_1[5:8])/4

C12_qval_heatmap.avg <- C12_qval_samples_at_least_1[,c(1:4,10)]
names(C12_qval_heatmap.avg)[5] <- "C12_avg_enrichment"

D12_qval_samples_at_least_1$avg_enrichment <- rowSums(D12_qval_samples_at_least_1[5:8])/4

D12_qval_heatmap.avg <- D12_qval_samples_at_least_1[,c(1:4,10)]
names(D12_qval_heatmap.avg)[5] <- "D12_avg_enrichment"

A19_qval_samples_at_least_1$avg_enrichment <- rowSums(A19_qval_samples_at_least_1[5:10])/6

A19_qval_heatmap.avg <- A19_qval_samples_at_least_1[,c(1:4,12)]
names(A19_qval_heatmap.avg)[5] <- "A19_avg_enrichment"

C19_qval_samples_at_least_1$avg_enrichment <- rowSums(C19_qval_samples_at_least_1[5:7])/3

C19_qval_heatmap.avg <- C19_qval_samples_at_least_1[,c(1:4,9)]
names(C19_qval_heatmap.avg)[5] <- "C19_avg_enrichment"

D19_qval_samples_at_least_1$avg_enrichment <- rowSums(D19_qval_samples_at_least_1[5:7])/3

D19_qval_heatmap.avg <- D19_qval_samples_at_least_1[,c(1:4,9)]
names(D19_qval_heatmap.avg)[5] <- "D19_avg_enrichment"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

saveRDS(A10.5_qval_heatmap.avg, "A10.5_qval_heatmap.avg.RDS")
saveRDS(C10.5_qval_heatmap.avg, "C10.5_qval_heatmap.avg.RDS")
saveRDS(D10.5_qval_heatmap.avg, "D10.5_qval_heatmap.avg.RDS")
saveRDS(A12_qval_heatmap.avg, "A12_qval_heatmap.avg.RDS")
saveRDS(C12_qval_heatmap.avg, "C12_qval_heatmap.avg.RDS")
saveRDS(D12_qval_heatmap.avg, "D12_qval_heatmap.avg.RDS")
saveRDS(A19_qval_heatmap.avg, "A19_qval_heatmap.avg.RDS")
saveRDS(C19_qval_heatmap.avg, "C19_qval_heatmap.avg.RDS")
saveRDS(D19_qval_heatmap.avg, "D19_qval_heatmap.avg.RDS")

###combining the data###

PCAdf <- merge(A10.5_qval_heatmap.avg, C10.5_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, D10.5_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, A12_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, C12_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, D12_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, A19_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, C19_qval_heatmap.avg, by="PK", all = T)

PCAdf <- merge(PCAdf, D19_qval_heatmap.avg, by="PK", all = T)

PCAdf2 <- PCAdf$PK
PCAdf2 <- as.data.frame(PCAdf2)
names(PCAdf2)[1] <- "PK"

#getting the bucket_start value
bucketstart <- PCAdf[,grep("bucket_start", colnames(PCAdf))]

bucketstart[is.na(bucketstart)] <-0

bucketstart$count <- rowSums(bucketstart > 0)
bucketstart$sum <- rowSums(bucketstart[1:9])
bucketstart$start <- bucketstart$sum/bucketstart$count

#getting the bucket_end value
bucketend <- PCAdf[,grep("bucket_end", colnames(PCAdf))]

bucketend[is.na(bucketend)] <-0

bucketend$count <- rowSums(bucketend > 0)
bucketend$sum <- rowSums(bucketend[1:9])
bucketend$end <- bucketend$sum/bucketend$count

PCAdf2$bucket_end <- bucketend$end

#getting chromosome
library(dplyr)

chr <- str_split_fixed(PCAdf2$PCAdf2, "_", 2)
chr <- as.data.frame(chr)

PCAdf2$chr <- chr$V1

#adding in avg enrichment reads

PCAdf2$A10.5_avg_enrichment <- PCAdf$A10.5_avg_enrichment
PCAdf2$C10.5_avg_enrichment <- PCAdf$C10.5_avg_enrichment
PCAdf2$D10.5_avg_enrichment <- PCAdf$D10.5_avg_enrichment

PCAdf2$A12_avg_enrichment <- PCAdf$A12_avg_enrichment
PCAdf2$C12_avg_enrichment <- PCAdf$C12_avg_enrichment
PCAdf2$D12_avg_enrichment <- PCAdf$D12_avg_enrichment

PCAdf2$A19_avg_enrichment <- PCAdf$A19_avg_enrichment
PCAdf2$C19_avg_enrichment <- PCAdf$C19_avg_enrichment
PCAdf2$D19_avg_enrichment <- PCAdf$D19_avg_enrichment

PCAdf2[is.na(PCAdf2)] <- 0

PCAdf2 <- PCAdf2[with(PCAdf2, order(chr, bucket_start)),]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

saveRDS(PCAdf2, "PCA_data.avg.RDS") 

#########
###PCA###
#########

#loading and reformatting the data
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data <- readRDS("PCA_data.avg.RDS") 

PCA <- PCA_data[,c(1,5:13)]

tPCA <- t(PCA)
tPCA <- data.frame(tPCA)
colnames(tPCA) <- tPCA[1,]

tPCA <- tPCA[2:10,]

tPCA <- mutate_all(tPCA, function(x) as.numeric(as.character(x)))

tPCA <- na.omit(tPCA)

#changing the rownames to just the samples
rowz <- rownames(tPCA)

rowz <- gsub("_avg_enrichment", "", rowz)

rownames(tPCA) <- rowz

tPCA.pca <- prcomp(tPCA, center = TRUE, scale. = TRUE)

infosamples <- c("A10.5", "C10.5", "D10.5", "A12", "C12", "D12", "A19", "C19", "D19")
infosamples <- as.factor(infosamples)

treatments <- c("Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB")
treatments <- as.factor(treatments)

library(devtools)
library(plyr)
library(dplyr)
library(ggbiplot)

PCA <- ggbiplot(tPCA.pca, ellipse=FALSE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                     groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 3)

PCA.all.no.labels <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                              groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups, shape=Treatment), size = 3)
#yay grouping, sorta

#here to get the final image with the proper labels

#########
###PCA###
#########

#loading and reformatting the data
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data <- readRDS("PCA_data.avg.RDS") 

PCA <- PCA_data[,c(1,5:13)]

tPCA <- t(PCA)
tPCA <- data.frame(tPCA)
colnames(tPCA) <- tPCA[1,]

tPCA <- tPCA[2:10,]

tPCA <- mutate_all(tPCA, function(x) as.numeric(as.character(x)))

tPCA <- na.omit(tPCA)

#changing the rownames to just the samples
rowz <- rownames(tPCA)

rowz <- gsub("_avg_enrichment", "", rowz)

rownames(tPCA) <- rowz

tPCA.pca <- prcomp(tPCA, center = TRUE, scale. = TRUE)

#redoing PCA, developmental stages are colour, treatment is shape
infosamples <- c("10.5", "10.5", "10.5", "12", "12", "12", "19", "19", "19")
infosamples <- as.factor(infosamples)

treatments <- c("Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB")
treatments <- as.factor(treatments)


PCA <- ggbiplot(tPCA.pca, ellipse=F, ellipse.fill = F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 6) +  
  scale_color_manual(name="Developmental Stage", values=c("darkorange1", "darkviolet", "blue")) +
  scale_shape_manual(name="Treatment", values=c(15,16,17))+
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))
PCA


#calculate total variance explained by each principal component
var_explained = tPCA.pca$sdev^2 / sum(tPCA.pca$sdev^2)

#create scree plot
library(ggplot2)

qplot(c(1:41), var_explained) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Variance Explained") +
  ggtitle("Scree Plot") +
  ylim(0, 1)

#############
###Heatmap###
#############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data <- readRDS("PCA_data.RDS")

#changing the rownames to just the samples
colunmnnames <- colnames(PCA_data[,5:13])

colunmnnames <- gsub("_avg_enrichment", "", colunmnnames)

heatmapdata <- PCA_data[,5:13]
PK <- PCA_data[,1]

colnames(heatmapdata) <- colunmnnames

rownames(heatmapdata) <- PK

heatmapdata <- as.matrix(heatmapdata)

library("gplots")

heatmapimage <- heatmap.2(heatmapdata)

jpeg(file="heatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <- heatmap.2(heatmapdata, col =grDevices::heat.colors(25), Rowv = TRUE, Colv = TRUE, margins=c(9,9), 
                          dendrogram = "both", scale = "row", symkey=FALSE, ylab = "PK", xlab = "Sample")
#plot(heatmapimage)
dev.off()

library("pheatmap")

heatmapimage <-pheatmap(heatmapdata)

jpeg(file="heatmap_pheatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <-pheatmap(heatmapdata)

#plot(heatmapimage)
dev.off()

#yay grouping, mostly

###########################################
###PCA with all the samples individually###
###########################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

A10.5_qval_samples_at_least_1 <- readRDS("A10.5_qval_samples_at_least_1.RDS")
A12_qval_samples_at_least_1 <- readRDS("A12_qval_samples_at_least_1.RDS")
A19_qval_samples_at_least_1 <- readRDS("A19_qval_samples_at_least_1.RDS")

C10.5_qval_samples_at_least_1 <- readRDS("C10.5_qval_samples_at_least_1.RDS")
C12_qval_samples_at_least_1 <- readRDS("C12_qval_samples_at_least_1.RDS")
C19_qval_samples_at_least_1 <- readRDS("C19_qval_samples_at_least_1.RDS")

D10.5_qval_samples_at_least_1 <- readRDS("D10.5_qval_samples_at_least_1.RDS")
D12_qval_samples_at_least_1 <- readRDS("D12_qval_samples_at_least_1.RDS")
D19_qval_samples_at_least_1 <- readRDS("D19_qval_samples_at_least_1.RDS")

#merge all these samples

PCAdf <- merge(A10.5_qval_samples_at_least_1, C10.5_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, D10.5_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, A12_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, C12_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, D12_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, A19_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, C19_qval_samples_at_least_1, by="PK", all = T)

PCAdf <- merge(PCAdf, D19_qval_samples_at_least_1, by="PK", all = T)

#creating dataframe with all the values
PCAdf2 <- PCAdf$PK

PCAdf2 <- as.data.frame(PCAdf2)
names(PCAdf2)[1] <- "PK"

#getting the bucket_start value
bucketstart <- PCAdf[,grep("bucket_start", colnames(PCAdf))]

bucketstart[is.na(bucketstart)] <-0

bucketstart$count <- rowSums(bucketstart > 0)
bucketstart$sum <- rowSums(bucketstart[1:9])
bucketstart$start <- bucketstart$sum/bucketstart$count

PCAdf2$bucket_start <- bucketstart$start

#getting the bucket_end value
bucketend <- PCAdf[,grep("bucket_end", colnames(PCAdf))]

bucketend[is.na(bucketend)] <-0

bucketend$count <- rowSums(bucketend > 0)
bucketend$sum <- rowSums(bucketend[1:9])
bucketend$end <- bucketend$sum/bucketend$count

PCAdf2$bucket_end <- bucketend$end

#getting chromosome
library(dplyr)

chr <- str_split_fixed(PCAdf2$PK, "_", 2)
chr <- as.data.frame(chr)

PCAdf2$chr <- chr$V1

#adding in enrichment reads

A10.5_enrichment <- PCAdf[,grep("A10.5", colnames(PCAdf))]
C10.5_enrichment <- PCAdf[,grep("C10.5", colnames(PCAdf))]
D10.5_enrichment <- PCAdf[,grep("D10.5", colnames(PCAdf))]

A12_enrichment <- PCAdf[,grep("A12", colnames(PCAdf))]
C12_enrichment <- PCAdf[,grep("C12", colnames(PCAdf))]
D12_enrichment <- PCAdf[,grep("D12", colnames(PCAdf))]

A19_enrichment <- PCAdf[,grep("A19", colnames(PCAdf))]
C19_enrichment <- PCAdf[,grep("C19", colnames(PCAdf))]
D19_enrichment <- PCAdf[,grep("D19", colnames(PCAdf))]

PCAdf2 <- cbind(PCAdf2, A10.5_enrichment, C10.5_enrichment, D10.5_enrichment, A12_enrichment, C12_enrichment, D12_enrichment, A19_enrichment, C19_enrichment,
                D19_enrichment)

PCAdf2[is.na(PCAdf2)] <- 0

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

saveRDS(PCAdf2, "PCA_data_not_average.RDS")

###############################
###PCA on individual samples###
###############################

library(devtools)
library(plyr)
library(dplyr)
library(ggbiplot)

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data_not_average <- readRDS("PCA_data_not_average.RDS")

PCA <- PCA_data_not_average[,c(1,5:45)]

tPCA <- t(PCA)
tPCA <- data.frame(tPCA)
colnames(tPCA) <- tPCA[1,]

tPCA <- tPCA[2:45,]

tPCA <- mutate_all(tPCA, function(x) as.numeric(as.character(x)))

tPCA <- na.omit(tPCA)

#changing the rownames to just the samples
rowz <- rownames(tPCA)

rowz <- gsub(".fold_enrichment", "", rowz)

rownames(tPCA) <- rowz

tPCA.pca <- prcomp(tPCA, center = TRUE, scale. = TRUE)

infosamples <- c(rep("A10.5", 6), rep("C10.5", 7), rep("D10.5", 5), rep("A12", 3), rep("C12", 4), rep("D12", 4), rep("A19", 6), rep("C19", 3), rep("D19", 3))
infosamples <- as.factor(infosamples)

treatments <- c(rep("Alcohol", 15), rep("Control", 14), rep("DEAB", 12))
treatments <- as.factor(treatments)

PCA <- ggbiplot(tPCA.pca, ellipse=F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 3)

PCA <- ggbiplot(tPCA.pca, ellipse=F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA), groups = infosamples)

PCA.all.no.labels <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                              groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups, shape=Treatment), size = 3)

#PCA with the proper labelling

treatments <- c(rep("Alcohol", 6), rep("Control", 7), rep("DEAB", 5),rep("Alcohol", 3), rep("Control", 4), rep("DEAB", 4),rep("Alcohol", 6), 
                rep("Control", 3), rep("DEAB", 3))
treatments <- as.factor(treatments)

infosamples <- c(rep("10.5", 18), rep("12", 11), rep("19", 12))
infosamples <- as.factor(infosamples)

PCA <- ggbiplot(tPCA.pca, ellipse=F, ellipse.fill = F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 6) +  
  scale_color_manual(name="Developmental Stage", values=c("darkorange1", "darkviolet", "blue")) +
  scale_shape_manual(name="Treatment", values=c(15,16,17))+
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))
PCA

#calculate total variance explained by each principal component
var_explained = tPCA.pca$sdev^2 / sum(tPCA.pca$sdev^2)

#create scree plot
library(ggplot2)

qplot(c(1:41), var_explained) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Variance Explained") +
  ggtitle("Scree Plot") +
  ylim(0, 1)

#didn't group together, probably going to have to take the average, same as before

#############
###Heatmap###
#############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data_not_average <- readRDS("PCA_data_not_average.RDS")

#changing the rownames to just the samples
colunmnnames <- colnames(PCA_data_not_average[,c(5:45)])

colunmnnames <- gsub(".fold_enrichment", "", colunmnnames)

heatmapdata <- PCA_data_not_average[,5:45]
PK <- PCA_data_not_average[,1]

colnames(heatmapdata) <- colunmnnames

rownames(heatmapdata) <- PK

heatmapdata <- as.matrix(heatmapdata)

library("gplots")

heatmapimage <- heatmap.2(heatmapdata)

jpeg(file="heatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <- heatmap.2(heatmapdata, col =grDevices::heat.colors(25), Rowv = TRUE, Colv = TRUE, margins=c(9,9), 
                          dendrogram = "both", scale = "row", symkey=FALSE, ylab = "PK", xlab = "Sample")
#plot(heatmapimage)
dev.off()

library("pheatmap")

heatmapimage <-pheatmap(heatmapdata)

jpeg(file="heatmap_pheatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <-pheatmap(heatmapdata)

#plot(heatmapimage)
dev.off()

#############################################################################
###Using maximum enrichment value of the qval data with at least one read ###
#############################################################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

A10.5_qval_samples_at_least_1 <- readRDS("A10.5_qval_samples_at_least_1.RDS")
A12_qval_samples_at_least_1 <- readRDS("A12_qval_samples_at_least_1.RDS")
A19_qval_samples_at_least_1 <- readRDS("A19_qval_samples_at_least_1.RDS")

C10.5_qval_samples_at_least_1 <- readRDS("C10.5_qval_samples_at_least_1.RDS")
C12_qval_samples_at_least_1 <- readRDS("C12_qval_samples_at_least_1.RDS")
C19_qval_samples_at_least_1 <- readRDS("C19_qval_samples_at_least_1.RDS")

D10.5_qval_samples_at_least_1 <- readRDS("D10.5_qval_samples_at_least_1.RDS")
D12_qval_samples_at_least_1 <- readRDS("D12_qval_samples_at_least_1.RDS")
D19_qval_samples_at_least_1 <- readRDS("D19_qval_samples_at_least_1.RDS")

#ok so we need to make a dataset where the samples are binned into one because otherwise I don't think we'll see anything yet again, so let's try to give that a whirl
#so the average worked well, let's just try out the maximum value of the enrichment values for the replicates and see if that works better

A10.5_qval_samples_at_least_1$max_enrichment <- apply(A10.5_qval_samples_at_least_1[5:10], 1, max, na.rm=TRUE)

A10.5_qval_heatmap.max <- A10.5_qval_samples_at_least_1[,c(1:4,12)]
names(A10.5_qval_heatmap.max)[5] <- "A10.5_max_enrichment"

C10.5_qval_samples_at_least_1$max_enrichment <- apply(C10.5_qval_samples_at_least_1[5:11], 1, max, na.rm=TRUE)

C10.5_qval_heatmap.max <- C10.5_qval_samples_at_least_1[,c(1:4,13)]
names(C10.5_qval_heatmap.max)[5] <- "C10.5_max_enrichment"

D10.5_qval_samples_at_least_1$max_enrichment <- apply(D10.5_qval_samples_at_least_1[5:9], 1, max, na.rm=TRUE)

D10.5_qval_heatmap.max <- D10.5_qval_samples_at_least_1[,c(1:4,11)]
names(D10.5_qval_heatmap.max)[5] <- "D10.5_max_enrichment"

A12_qval_samples_at_least_1$max_enrichment <- apply(A12_qval_samples_at_least_1[5:7], 1, max, na.rm=TRUE)

A12_qval_heatmap.max <- A12_qval_samples_at_least_1[,c(1:4,9)]
names(A12_qval_heatmap.max)[5] <- "A12_max_enrichment"

C12_qval_samples_at_least_1$max_enrichment <- apply(C12_qval_samples_at_least_1[5:8], 1, max, na.rm=TRUE)

C12_qval_heatmap.max <- C12_qval_samples_at_least_1[,c(1:4,10)]
names(C12_qval_heatmap.max)[5] <- "C12_max_enrichment"

D12_qval_samples_at_least_1$max_enrichment <- apply(D12_qval_samples_at_least_1[5:8], 1, max, na.rm=TRUE)

D12_qval_heatmap.max <- D12_qval_samples_at_least_1[,c(1:4,10)]
names(D12_qval_heatmap.max)[5] <- "D12_max_enrichment"

A19_qval_samples_at_least_1$max_enrichment <- apply(A19_qval_samples_at_least_1[5:10], 1, max, na.rm=TRUE)

A19_qval_heatmap.max <- A19_qval_samples_at_least_1[,c(1:4,12)]
names(A19_qval_heatmap.max)[5] <- "A19_max_enrichment"

C19_qval_samples_at_least_1$max_enrichment <- apply(C19_qval_samples_at_least_1[5:7], 1, max, na.rm=TRUE)

C19_qval_heatmap.max <- C19_qval_samples_at_least_1[,c(1:4,9)]
names(C19_qval_heatmap.max)[5] <- "C19_max_enrichment"

D19_qval_samples_at_least_1$max_enrichment <- apply(D19_qval_samples_at_least_1[5:7], 1, max, na.rm=TRUE)

D19_qval_heatmap.max <- D19_qval_samples_at_least_1[,c(1:4,9)]
names(D19_qval_heatmap.max)[5] <- "D19_max_enrichment"

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

saveRDS(A10.5_qval_heatmap.max, "A10.5_qval_heatmap.max.RDS")
saveRDS(C10.5_qval_heatmap.max, "C10.5_qval_heatmap.max.RDS")
saveRDS(D10.5_qval_heatmap.max, "D10.5_qval_heatmap.max.RDS")
saveRDS(A12_qval_heatmap.max, "A12_qval_heatmap.max.RDS")
saveRDS(C12_qval_heatmap.max, "C12_qval_heatmap.max.RDS")
saveRDS(D12_qval_heatmap.max, "D12_qval_heatmap.max.RDS")
saveRDS(A19_qval_heatmap.max, "A19_qval_heatmap.max.RDS")
saveRDS(C19_qval_heatmap.max, "C19_qval_heatmap.max.RDS")
saveRDS(D19_qval_heatmap.max, "D19_qval_heatmap.max.RDS")

###combining the data###

PCAdf <- merge(A10.5_qval_heatmap.max, C10.5_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, D10.5_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, A12_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, C12_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, D12_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, A19_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, C19_qval_heatmap.max, by="PK", all = T)

PCAdf <- merge(PCAdf, D19_qval_heatmap.max, by="PK", all = T)

PCAdf2 <- PCAdf$PK
PCAdf2 <- as.data.frame(PCAdf2)
names(PCAdf2)[1] <- "PK"

#getting the bucket_start value
bucketstart <- PCAdf[,grep("bucket_start", colnames(PCAdf))]

bucketstart[is.na(bucketstart)] <-0

bucketstart$count <- rowSums(bucketstart > 0)
bucketstart$sum <- rowSums(bucketstart[1:9])
bucketstart$start <- bucketstart$sum/bucketstart$count

PCAdf2$bucket_start <- bucketstart$start

#getting the bucket_end value
bucketend <- PCAdf[,grep("bucket_end", colnames(PCAdf))]

bucketend[is.na(bucketend)] <-0

bucketend$count <- rowSums(bucketend > 0)
bucketend$sum <- rowSums(bucketend[1:9])
bucketend$end <- bucketend$sum/bucketend$count

PCAdf2$bucket_end <- bucketend$end

#getting chromosome
library(dplyr)

chr <- str_split_fixed(PCAdf2$PK, "_", 2)
chr <- as.data.frame(chr)

PCAdf2$chr <- chr$V1

#adding in avg enrichment reads

PCAdf2$A10.5_max_enrichment <- PCAdf$A10.5_max_enrichment
PCAdf2$C10.5_max_enrichment <- PCAdf$C10.5_max_enrichment
PCAdf2$D10.5_max_enrichment <- PCAdf$D10.5_max_enrichment

PCAdf2$A12_max_enrichment <- PCAdf$A12_max_enrichment
PCAdf2$C12_max_enrichment <- PCAdf$C12_max_enrichment
PCAdf2$D12_max_enrichment <- PCAdf$D12_max_enrichment

PCAdf2$A19_max_enrichment <- PCAdf$A19_max_enrichment
PCAdf2$C19_max_enrichment <- PCAdf$C19_max_enrichment
PCAdf2$D19_max_enrichment <- PCAdf$D19_max_enrichment

PCAdf2[is.na(PCAdf2)] <- 0

PCAdf2 <- PCAdf2[with(PCAdf2, order(chr, bucket_start)),]

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

saveRDS(PCAdf2, "PCA_data.max.RDS") 

#########
###PCA###
#########

library(dplyr)
library(ggbiplot)

#loading and reformatting the data
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data <- readRDS("PCA_data.max.RDS") 

PCA <- PCA_data[,c(1,5:13)]

tPCA <- t(PCA)
tPCA <- data.frame(tPCA)
colnames(tPCA) <- tPCA[1,]

tPCA <- tPCA[2:10,]

tPCA <- mutate_all(tPCA, function(x) as.numeric(as.character(x)))

tPCA <- na.omit(tPCA)

#changing the rownames to just the samples
rowz <- rownames(tPCA)

rowz <- gsub("_max_enrichment", "", rowz)

rownames(tPCA) <- rowz

tPCA.pca <- prcomp(tPCA, center = TRUE, scale. = TRUE)

infosamples <- c("A10.5", "C10.5", "D10.5", "A12", "C12", "D12", "A19", "C19", "D19")
infosamples <- as.factor(infosamples)

treatments <- c("Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB")
treatments <- as.factor(treatments)

library(devtools)
library(plyr)
library(dplyr)
library(ggbiplot)

PCA <- ggbiplot(tPCA.pca, ellipse=FALSE, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 6) +  
  scale_color_manual(name="Developmental Stage", values=c("red2", "darkorange1", "coral4", "springgreen1", "green1", "darkgreen", "pink2", "deeppink1", "darkviolet")) +
  scale_shape_manual(name="Treatment", values=c(15,16,17))+
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))

PCA.all.no.labels <- ggbiplot(PCA.all.groups.comp, obs.scale = 1, var.scale = 1, var.axes = FALSE,
                              groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups, shape=Treatment), size = 3)

#redoing PCA, developmental stages are colour, treatment is shape
infosamples <- c("10.5", "10.5", "10.5", "12", "12", "12", "19", "19", "19")
infosamples <- as.factor(infosamples)

treatments <- c("Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB", "Alcohol", "Control", "DEAB")
treatments <- as.factor(treatments)


PCA <- ggbiplot(tPCA.pca, ellipse=F, ellipse.fill = F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(tPCA.pca),  
                groups = infosamples) + geom_point(aes(colour=infosamples, shape=treatments), size = 6) +  
  scale_color_manual(name="Developmental Stage", values=c("darkorange1", "darkviolet", "blue")) +
  scale_shape_manual(name="Treatment", values=c(15,16,17))+
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))
PCA


#calculate total variance explained by each principal component
var_explained = tPCA.pca$sdev^2 / sum(tPCA.pca$sdev^2)

#create scree plot
library(ggplot2)

qplot(c(1:41), var_explained) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Variance Explained") +
  ggtitle("Scree Plot") +
  ylim(0, 1)

#yay grouping, sorta

#############
###Heatmap###
#############

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/PCA_heatmap")

PCA_data <- readRDS("PCA_data.max.RDS")

#changing the rownames to just the samples
colunmnnames <- colnames(PCA_data[,5:13])

colunmnnames <- gsub("_max_enrichment", "", colunmnnames)

heatmapdata <- PCA_data[,5:13]
PK <- PCA_data[,1]

colnames(heatmapdata) <- colunmnnames

rownames(heatmapdata) <- PK

heatmapdata <- as.matrix(heatmapdata)

library("gplots")

heatmapimage <- heatmap.2(heatmapdata)

jpeg(file="heatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

colours <- c("blue", "orange", "yellow")

heatmapimage <- heatmap.2(heatmapdata, col =grDevices::heat.colors(25), Rowv = TRUE, Colv = TRUE, margins=c(9,9), 
                          dendrogram = "both", scale = "row", symkey=FALSE, ylab = "PK", xlab = "Sample", col = colours)
#plot(heatmapimage)

library("pheatmap")

heatmapimage <-pheatmap(heatmapdata)

jpeg(file="heatmap_pheatmap.jpg",
     bg="transparent",
     width = 2000,         # old: 2600
     height = 24000,         # old: 900
     pointsize = 12)

heatmapimage <-pheatmap(heatmapdata)

#plot(heatmapimage)

#yay grouping, mostly

#####################################
###Code to Map ATAC Reads to Genes###
#####################################

#here we are going to map the reads to genes that passed the qval filtering and that have at least one read in a given lumped bin (ie for the chr flag image we made)

#loading in the reference file (start, end and chr of xenopus genes)
setwd("~/data/xenopus_RNA")

refy_genes <- readRDS("refy_genes.RDS")

#so the problem with this reference file is that there are a lot of different starts and ends for each gene_ID, which will create a lot of problems when trying to map the ATAC reads to the gene's
#location, so what we have to do is take the smallest start and largest end for each gene_ID so we have one start and one end for each gene_ID

#grab the smallest start, the largest end, then bind them together to make a new reference dataframe
library(tidyverse)
refy_genes_min_start <- refy_genes %>%
  group_by(gene_id) %>%
  summarise(Start = min(Start))

refy_genes_max_end <- refy_genes %>%
  group_by(gene_id) %>%
  summarise(End = max(End))

#grabbing other features we need and may need

refy_genes_chx <- refy_genes %>%
  group_by(gene_id) %>%
  summarise(Chx = unique(Chx))

refy_genes_gene <- refy_genes %>%
  group_by(gene_id) %>%
  summarise(gene_name = unique(gene_name))

refy_genes_strand <- refy_genes %>%
  group_by(gene_id) %>%
  summarise(Strand = unique(Strand))

#recreate the dataframe
refy_genes_unique <- merge(refy_genes_min_start, refy_genes_max_end, by = "gene_id")

refy_genes_unique <- merge(refy_genes_unique, refy_genes_chx, by = "gene_id")

refy_genes_unique <- merge(refy_genes_unique, refy_genes_gene, by = "gene_id")

refy_genes_unique <- merge(refy_genes_unique, refy_genes_strand, by = "gene_id")

refy_genes_unique$Feature <- rep("exon")

library(dplyr)

#changing the order of the dataframe

refy_genes_unique <- refy_genes_unique[order(refy_genes_unique$Chx, refy_genes_unique$Start),]

saveRDS(refy_genes_unique, "refy_genes_unique.RDS")

##################################################################
###Using modified reference file to map the ATAC reads to genes###
##################################################################

setwd("~/data/xenopus_RNA")

refy_genes_unique <- readRDS("refy_genes_unique.RDS")

#so all of our sample group files that we are using the chromosome flag image are derived from the good.samples.RDS found at this wd:
#~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered -> good.samples.RDS
#so what we are going to do is add the gene_ids to that file, then we can simply match those ids to get the rest of the information much more simply

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")

good.samples <- readRDS("good.samples.RDS")

chm_names = unique(good.samples$Chr)

good.samples.mapped <- good.samples

good.samples.mapped$gene_id <- rep(NA)
good.samples.mapped$gene_name <- rep(NA)
good.samples.mapped$Feature <- rep(NA)
good.samples.mapped$Strand <- rep(NA)

good.samples.mapped$closest_gene_forward <- rep(NA)
good.samples.mapped$forward_gene_id <- rep(NA)
good.samples.mapped$distance_to_closest_forward_gene <- rep(NA)
good.samples.mapped$forward_gene_strand <- rep(NA)

good.samples.mapped$closest_gene_backward <- rep(NA)
good.samples.mapped$backward_gene_id <- rep(NA)
good.samples.mapped$distance_to_closest_backward_gene <- rep(NA)
good.samples.mapped$backward_gene_strand <- rep(NA)

#our reference file doesn't have any genes on Sca8, so we're just going to remove that from our good.samples file just before we begin the loop, then add it back after

Sca8 <- good.samples.mapped[good.samples.mapped$Chr == "Sca8",]

good.samples.mapped <- good.samples.mapped[!good.samples.mapped$Chr == "Sca8",]

###########################################
###Code to map ATAC reads to genes below###
###########################################

for(chm_name in chm_names){
  good.samples.mapped.chr <- good.samples.mapped[good.samples.mapped$Chr == chm_name,] 
  refy_genes_unique_chx <- refy_genes_unique[refy_genes_unique$Chx == chm_name,]
  
  if(nrow(good.samples.mapped.chr) > 0) {
    for(index1 in 1:nrow(good.samples.mapped.chr)) { #for each row of the sample
      
      overlap <- FALSE
      
      atac_dist_forward <- matrix(NA, nrow = nrow(refy_genes_unique_chx), 4)
      atac_dist_forward <- as.data.frame(atac_dist_forward)
      atac_dist_names_forward <- c("dist_forwards", "gene_id", "gene_name", "strand")
      colnames(atac_dist_forward) <- atac_dist_names_forward
      
      atac_dist_backward <- matrix(NA, nrow = nrow(refy_genes_unique_chx), 4)
      atac_dist_backward <- as.data.frame(atac_dist_backward)
      atac_dist_names_backward <- c("dist_backwards", "gene_id", "gene_name", "strand")
      colnames(atac_dist_backward) <- atac_dist_names_backward
      
      line1 <- good.samples.mapped.chr[index1,] #grabbing each row individually to compare to the reference dataframe row by row
      
      #using principal key to grab the insertion row
      PKref <- line1$PK
      insert_row <- which(good.samples.mapped$PK == PKref)
      
      for(index2 in 1:nrow(refy_genes_unique_chx)){ #each row in the reference dataframe
        line2 <- refy_genes_unique_chx[index2,]
        
        if((line1$bucket_start <= line2$End && line1$bucket_end >= line2$Start) || (line2$Start <= line1$bucket_end && line2$End >= line1$bucket_start)){
          overlap <- TRUE
          print(paste("overlap detected at index",insert_row))
          #inserting all the values based on the principal key's rownumber in the ATAC-seq read dataset
          good.samples.mapped[insert_row, "gene_id"] <- line2$gene_id
          good.samples.mapped[insert_row, "gene_name"] <- line2$gene_name
          good.samples.mapped[insert_row, "Feature"] <- line2$Feature
          good.samples.mapped[insert_row, "Strand"] <- line2$Strand
          good.samples.mapped[insert_row, "closest_gene_forward"] <- paste("in_gene")
          good.samples.mapped[insert_row, "closest_gene_backward"] <- paste("in_gene")
          good.samples.mapped[insert_row, "distance_to_closest_forward_gene"] <- NA
          good.samples.mapped[insert_row, "distance_to_closest_backward_gene"] <- NA
        }
        
        if(overlap == FALSE){ 
          
          #forward distance
          forwards <- line2$Start- line1$bucket_end
          if(forwards >0){ 
            atac_dist_forward[index2, "dist_forwards"] <- forwards
            atac_dist_forward[index2, "gene_id"] <- line2$gene_id
            atac_dist_forward[index2, "gene_name"] <- line2$gene_name
            atac_dist_forward[index2, "strand"] <- line2$Strand
          }
          
          #backward distance
          backwards <- line1$bucket_start - line2$End
          if(backwards >0){
            atac_dist_backward[index2, "dist_backwards"] <- backwards
            atac_dist_backward[index2, "gene_id"] <- line2$gene_id
            atac_dist_backward[index2, "gene_name"] <- line2$gene_name
            atac_dist_backward[index2, "strand"] <- line2$Strand
          }
          
          
        }
      }
      #check closest genes
      if(overlap == FALSE) {
        closest_backwards_gene <- atac_dist_backward[which.min(abs(atac_dist_backward$dist_backwards)),]
        closest_backwards_gene <- as.data.frame(closest_backwards_gene)
        
        if(nrow(closest_backwards_gene) == 0) {
          closest_backwards_gene[1,] <- NA
        }
        
        closest_forwards_gene <- atac_dist_forward[which.min(abs(atac_dist_forward$dist_forwards)),]
        closest_forwards_gene <- as.data.frame(closest_forwards_gene)
        
        if(nrow(closest_forwards_gene) == 0) {
          closest_forwards_gene[1,] <- NA
        }
        print(paste("inserting a closest gene info at",insert_row))
        good.samples.mapped[insert_row, "closest_gene_backward"] <- closest_backwards_gene$gene_name
        good.samples.mapped[insert_row, "backward_gene_id"] <- closest_backwards_gene$gene_id
        good.samples.mapped[insert_row, "distance_to_closest_backward_gene"] <- closest_backwards_gene$dist_backwards
        good.samples.mapped[insert_row, "backward_gene_strand"] <- closest_backwards_gene$strand
        
        
        good.samples.mapped[insert_row, "closest_gene_forward"] <- closest_forwards_gene$gene_name
        good.samples.mapped[insert_row, "forward_gene_id"] <- closest_forwards_gene$gene_id
        good.samples.mapped[insert_row, "distance_to_closest_forward_gene"] <- closest_forwards_gene$dist_forwards
        good.samples.mapped[insert_row, "forward_gene_strand"] <- closest_forwards_gene$strand
        
        if(!is.na(closest_forwards_gene$dist_forwards)){
          if(closest_forwards_gene$dist_forwards <= 1000){ #within 1000 bp of the gene start is considered the promoter
            good.samples.mapped[insert_row, "Feature"] <- paste("Promoter")
          }
          if(closest_forwards_gene$dist_forwards > 1000){ #over 1000 bp of the gene start is considered intergenic
            good.samples.mapped[insert_row, "Feature"] <- paste("Intergenic")
          }
        } else {
          good.samples.mapped[insert_row, "Feature"] <- paste("Intergenic")
        }
      }
    }
  }
}


setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

#adding Sca8 back in to the dataframe

good.samples.mapped <- rbind(good.samples.mapped, Sca8)

saveRDS(good.samples.mapped, "good.samples.mapped.RDS")

write.csv(good.samples.mapped, "good.samples.mapped.csv")

#here took the data into excel to sort through the data and annotate which peaks are unique to what treatment, which are delayed, early or the same to other treatments

###sorting through the data###

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

good.samples.mapped.2 <- read.csv("good.samples.mapped.2.csv")

#peaks shared in all samples
shared.alcohol.deab.control <- good.samples.mapped.2[good.samples.mapped.2$paired.alcohol.deab.control == "yes",]

#peaks shared in alcohol and deab, not in control
shared.alcohol.deab <- good.samples.mapped.2[good.samples.mapped.2$paired.alcohol.deab == "yes",]
shared.alcohol.deab <- shared.alcohol.deab[shared.alcohol.deab$paired.alcohol.deab.control == "no",]

#peaks unique in alcohol
alcohol.peaks <- good.samples.mapped.2[good.samples.mapped.2$unique.read.alcohol == "yes",]
alcohol.peaks <- alcohol.peaks[alcohol.peaks$unique.read.deab == "no",]

#unique peaks in deab
deab.peaks <- good.samples.mapped.2[good.samples.mapped.2$unique.read.deab == "yes",]
deab.peaks <- deab.peaks[deab.peaks$unique.read.alcohol == "no",]

#unique peaks in control
control.peaks <- good.samples.mapped.2[good.samples.mapped.2$unique.read.control == "yes",]

#delayed peaks in alcohol vs control

delayed.alcohol.vs.control <- good.samples.mapped.2[good.samples.mapped.2$alcohol.vs.control.ahead.delayed == "delayed",]
early.alcohol.vs.control <- good.samples.mapped.2[good.samples.mapped.2$alcohol.vs.control.ahead.delayed == "early",]

######################################
###Searching Gene Lists of Interest###
######################################

setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered/Data_for_Figure")

ATAC_reads <- read.csv("good.samples.mapped.2.csv")
ATAC_reads <- ATAC_reads[,c(1:4,65:97)]

###############################
###Retinoic Acid and Ethanol###
###############################

RAAM_genes <- c("ADH1B", "ADH1C", "ADH4", "ADHFE1", "ALDH1A1", "ALDH1", "ALDH2A1", "ALDH2A1", "ALDH2A1", "ALDH2A2", "BCO1", "BCO2", "BCO2L", "CES3", "CRAB1", "CRAB2", "CRBP", "CYP26A1", "CYP261", "CYP26C1",
                "DGAT1", "DHRS3", "DHRS9", "FABP3", "FABP4", "LIPC", "LRAT", "NCOR1", "NCOR2", "PNLIP", "PNPLA4", "RARA", "RARAB", "RARG", "RBP4", "RDH11", "RDH13", "RDH14", "RDH16", "RDH5", "RXRA", "RXRB",
                "RXRG", "SCRAB1", "SDR16C5", "STRA6")

ATAC_RAAM_in_gene <- ATAC_reads[grep(paste(RAAM_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_RAAM_forward <- ATAC_reads[grep(paste(RAAM_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

##################################
###Retinoic Acid Mediated Genes###
##################################


RA_mediated_genes <- c("ABCA1", "ADAMTSL2", "ADDUCIN", "APOE", "AXIN1", "AXIN2", "BMP", "CAMK", "CAV", "CELSR", "CTNNB1", "CYP51", "DAAM", "DVL", "EGF", "EGFR", "ENOS", "EPAC", "FDFT1", "FDPS", "FGF", "FGFR", "GLI", 
                       "GSK3B","HOX", "IDI", "IHH", "INSIG1", "INSIG2", "L1CAM", "LSS", "MAPK", "MAP2K1", "MAP2K2", "MVD", "MVK", "NODAL", "NOTCH", "NSDHL", "PKC", "PMVK", "PRICKLE", "PTCH", "RAC", "RAP1", "RHO", "ROCK",
                       "ROR", "RYR", "SFRP", "SHH", "SMO", "SOX10", "SQLE", "SUFU", "TAU", "TGF", "VANGL", "WNT")

ATAC_RA_mediated_genes_in_gene <- ATAC_reads[grep(paste(RA_mediated_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_RA_mediated_genes_forward <- ATAC_reads[grep(paste(RA_mediated_genes, collapse="|"), ATAC_reads$gene_name_human.1),]


##################################
###NDD / Neurotube Defect Genes###
##################################

NDD_genes <- c("A2ML1", "AIFM3", "ANRKD11", "ARVCF", "B3GLCT", "BMI-1", "BRAF", "BRD4", "BRG1", "CBL", "CCDC8", "CDC42", "CDC45", "CDK8", "CHD7", "CCDC8", "CLDN5",  "CLTCL1", "COMT", "CRKL", "CRMP2", "CUL7",
               "DGCR14", "DGCR2", "DGCR6", "DGCR6L", "DGCR8", "DHCR7", "DUSP4", "FGD1", "FGFR2", "GNBIL", "GP1BB", "GSC2", "HDAC8", "HIRA", "KLHL22", "KMT2D", "KRAS", "LINC00896", "LOC101927859", "LRRC748",
               "LZTR1", "MAU2", "MED12", "MED13", "MED15", "MID1", "mir1286", "mir185", "mir3618", "mir4761", "mir649", "mir6816", "MRPL40", "NIPBL", "NRAS", "OBSL1", "P2RX6", "PARQ3B", "PRODH", "PTPN11",
               "RAD21", "RANBP1", "RECQL3", "REST", "RIT1", "RT4R", "SCARF2", "SCRAP", "SEPT5", "SERPIND1", "SHOC2", "SLC25A1", "SLC7A4", "SMC1A", "SMC3", "SNAP29", "SOS1", "SOS2", "SOX9", "SPECC1L", "TANGO2",
               "TBX1", "THAP7", "TRMT2A", "TSSK2", "TXNRD1", "UFD1L", "USP41", "ZDHHC8", "ZNF74")

ATAC_NDD_genes_in_gene <- ATAC_reads[grep(paste(NDD_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_NDD_genes_forward <- ATAC_reads[grep(paste(NDD_genes, collapse="|"), ATAC_reads$gene_name_human.1),]


NDD_genes2 <- c("ARID1A", "ARID1B", "ARID2", "ASXL1", "ASXL2", "ASXL3ATRX", "BAF155", "BAF170", "BAZ1A", "BAZ1B", "BRD2", "BRD7", "CBP", "CHD1", "CHD2", "CTCF", "DNMT3A", "DNMT3B", "DPF2", "EHMT1", "EHMT2", "EP300", 
                "EZH2", "GCN5", "GLP", "G9A", "HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC8", "KAT2", "KAT2A", "KAT6A", "KAT6B", "KDM1A", "KMT1C", "KMT1D", "KDM2A", "KDM2B", "KDM4A", "KDM5B", "KDM5C", "KDM6A", "KDM6B", 
                "KMT2A", "KMT2D", "KMT3A", "KMT3B", "KMT3G", "KMT5B", "MBD5", "MECOM", "MLL2", "NSD1", "NSD2", "NSD3", "PCAF", "PHC1", "PHC2", "PHF6", "PHF8", "PHF12", "POGZ", "PRDM3", "PRDM16", "RAE28", "RING1B", 
                "RNF2", "SATB2", "SETBP1", "SETD1B", "SETD2", "SETD5", "SIN3A", "SMARCA2", "SMARCB1", "SMARCE1", "UTX", "WHSC1", "WSTF")

ATAC_NDD_genes2_in_gene <- ATAC_reads[grep(paste(NDD_genes2, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_NDD_genes2_forward <- ATAC_reads[grep(paste(NDD_genes2, collapse="|"), ATAC_reads$gene_name_human.1),]

NDD_genes3 <-c("ROR2", "VAX1", "NOG", "IRF6", "MAFB", "ABCA4", "MSX1", "FOXE1", "TFAP2A", "SPRY1", "SPRY2", "ARHGAP29", "TP63", "PBX1", "PBX2", "GRHL3", "NME1", "NME2", "COL2A1", "COL11A1", "COL11A2", "COL9A1", 
               "COL9A2", "LOXL3", "GAD1", "PVRL1", "KCNJ2", "EVC", "EVC2", "OFD1", "TCTN3", "DDX59", "CPLANE1", "TMEM216", "TBC1D32", "SCLT1", "C2CD3", "RPGRIP1L", "TCTN2", "TMEM67", "IFT88", "KIF3A", "TTC21B", 
               "KMT2D", "PHF8", "TWIST1", "EFNB1", "TCF12", "ERF", "TCOF1", "POLR1C", "POLR1D", "POLR1A", "SF3B4", "GNAI3", "PLCB4")

ATAC_NDD_genes3_in_gene <- ATAC_reads[grep(paste(NDD_genes3, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_NDD_genes3_forward <- ATAC_reads[grep(paste(NDD_genes3, collapse="|"), ATAC_reads$gene_name_human.1),]

######################
###Imprinting Genes###
######################

Imprinting_genes <- c("MRKN3", "MAGEL2", "NDN", "NIPAP1", "SNURF-SNRPN", "SNORD107", "SNORD64", "SNORD109A", "SNORD116", "IPW", "SNORD115", "SNORD109B", "UBE3A", "ATP10A", "TUBGCP5", "CYFIP1", "NIPA1", "NIPA2", 
                      "MEST", "PEG1", "CPA4", "COPG2", "MESTIT", "C1T2", "COPG2IT1", "GRB10", "IGF2", "CDKN1C", "PLAG1", "HMGA2", "H19", "KVLQT1", "KCNQ10T1", "LIT1", "DLK1", "MEG3")

ATAC_Imprinting_genes_in_gene <- ATAC_reads[grep(paste(Imprinting_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Imprinting_genes_forward <- ATAC_reads[grep(paste(Imprinting_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

#########################
###Glycosylation Genes###
#########################

N_glycosylation_genes <- c("DHDDS",	"NUS1",	"SRD5A3",	"DOLK",	"DPAGT1",	"ALG13",	"ALG14",	"ALG1",	"ALG2",	"ALG11",	"RFT1",	"MPI",	"PMM2",	"GMPPA",	"GMPPB",	"DPM1",	"DPM2",	"DPM3",	"MPDU1",	"ALG9",	"ALG12",	
                           "ALG6",	"ALG8",	"ALG10",	"STT3A",	"STT3B",	"DDOST",	"TUSC3",	"MAGT1",	"OSTC",	"SSR3",	"SSR4",	"MOGS",	"PRKCSH",	"GANAB",	"MAN1B1",	"MGAT2",	"FUT8",	"B4GALT1",	"COG1",	"COG2",
                           "COG4",  "COG5",	"COG6",	"COG7",	"COG8",	"TMEM165",	"TMEM199",	"CCDC115",	"ATP6A2",	"ATP6A1",	"VMA21",	"SLC35A1",	"SLC35A2",	"SLC25C1",	"SLC39A8",	"SLC35A3",	"NGLY1")

O_glycosylation_genes <- c("DOLK",	"DPM1-3",	"GMPPB",	"PMM2",	"POMT1",	"POMT2",	"POMGNT1",	"POMGNT2",	"β3GALNT2",	"GALNT2",	"POMK",	"FKTN",	"FKRP",	"β4GAT1",	"GAT1",	"LARGE1",	"CRPPA")


O_GalNAc_genes <- c("GALNT3",	"GALNT2",	"C1GALT1C1",	"POFUT1", "POGLUT1")

GAG_genes <- c("XYLT1",	"XYLT2",	"B4GALT7",	"B3GALT6",	"B3GAT3",	"FAM20B",	"EXT1",	"EXT2",	"SLC35D1",	"SLC26A2")

GPI_anchor_genes <- c("PIGA",	"PIGH",	"PIGQ",	"PIGY",	"PIGC",	"PIGP",	"PIGL",	"PIGW",	"PIGM",	"PIGV",	"PIGB",	"PIGF",	"PIG",	"PIGK",	"GPAA1",	"PIGS",	"PIGT",	"PIGU",	"PIGN",	"PIGG",	"PGAP1",	"PGAP2",	"PGAP3")

Glycosphingolipid_genes <- c("ST3GAL5", "B4GALNT1", "SPG26",	"ST3GAL3")

Galactose_genes <- c("GALT")

Sialic_acid_genes <- c("GNE",	"NANS",	"CMAS",	"SLC35A1")

Fucose_pathway_genes <- c("FCSK", "SLC35C1")
  
Dolichol_Monosaccharides_genes <-c("DHDDS", "NUS1", "SRD5A3")

Golgi_Homeostasis_Genes <-c("TMEM165", "ZIP8", "SLC39A8")

FASD_paper_glycosylation_genes <-c("PGM1", "MVD", "GPI", "HK3", "NUS1", "RPN2", "GFPT1", "PMM1", "GALE", "SACM1L", "FDPS")

ATAC_N_glycosylation_genes_in_gene <- ATAC_reads[grep(paste(N_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_N_glycosylation_genes_forward <- ATAC_reads[grep(paste(N_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_O_glycosylation_genes_in_gene <- ATAC_reads[grep(paste(O_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_O_glycosylation_genes_forward <- ATAC_reads[grep(paste(O_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_O_GalNAc_genes_in_gene <- ATAC_reads[grep(paste(O_GalNAc_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_O_GalNAc_genes_forward <- ATAC_reads[grep(paste(O_GalNAc_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_GPI_anchor_genes_in_gene <- ATAC_reads[grep(paste(GPI_anchor_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_GPI_anchor_genes_forward <- ATAC_reads[grep(paste(GPI_anchor_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Glycosphingolipid_genes_in_gene <- ATAC_reads[grep(paste(Glycosphingolipid_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Glycosphingolipid_genes_forward <- ATAC_reads[grep(paste(Glycosphingolipid_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Galactose_genes_in_gene <- ATAC_reads[grep(paste(Galactose_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Galactose_genes_forward <- ATAC_reads[grep(paste(Galactose_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Glycosphingolipid_genes_in_gene <- ATAC_reads[grep(paste(Glycosphingolipid_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Glycosphingolipid_genes_forward <- ATAC_reads[grep(paste(Glycosphingolipid_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Sialic_acid_genes_in_gene <- ATAC_reads[grep(paste(Sialic_acid_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Sialic_acid_genes_forward <- ATAC_reads[grep(paste(Sialic_acid_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Fucose_pathway_genes_in_gene <- ATAC_reads[grep(paste(Fucose_pathway_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Fucose_pathway_genes_forward <- ATAC_reads[grep(paste(Fucose_pathway_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_Dolichol_Monosaccharides_genes_in_gene <- ATAC_reads[grep(paste(Dolichol_Monosaccharides_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_Dolichol_Monosaccharides_genes_forward <- ATAC_reads[grep(paste(Dolichol_Monosaccharides_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_golgi_homeostasis_genes_in_gene <- ATAC_reads[grep(paste(Golgi_Homeostasis_Genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_golgi_homeostasis_genes_forward <- ATAC_reads[grep(paste(Golgi_Homeostasis_Genes, collapse="|"), ATAC_reads$gene_name_human.1),]

ATAC_FASD_paper_glycosylation_genes_in_gene <- ATAC_reads[grep(paste(FASD_paper_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_FASD_paper_glycosylation_genes_forward <- ATAC_reads[grep(paste(FASD_paper_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

#more glycosylation genes

more_glycosylation_genes <- c("ALG3", "MAN2C1", "GNPTAB", "MAN2A2", "EDEM3", "GFUS", "COG3", "ATPV0A2", "ATP6AP1", "ATP6AP2", "ATP6V1A", "ATP6V1E1", "SLC9A7", "TRIP11", "PGM3", "G6PC3", "SLC37AA", "STX5", "CAMLG", 
                              "GET3", "GET4", "TGDS", "TRAPPC12", "TRAPPC9", "UGP2", "UGDH", "CAD", "VPS13B", "PIGO", "ARV1", "G3GALNT2", "B3GAT1", "GMPPB", "PAPSS2", "CHST3", "CHST6", "CHST11", "CHST14", "CANT1",
                              "DSE", "CSGALNACT1", "EXTL3", "SLC10A7", "NDST1", "HGST2", "HGST1", "CHSY1", "EOGT", "OGT", "NPL", "COLGALT1", "GOSR2", "GNPNAT1", "ALDOB")

ATAC_more_glycosylation_genes_in_gene <- ATAC_reads[grep(paste(more_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human),]
ATAC_more_glycosylation_genes_forward <- ATAC_reads[grep(paste(more_glycosylation_genes, collapse="|"), ATAC_reads$gene_name_human.1),]

#################################################
###Heatmap & PCA Code with Compact Matrix Data###
#################################################
setwd("~/data/xenopus_ATAC_New/V10.1/Q30/files from R/samples together/for anova/qval filtered")

ATAC_data <- read.csv("ATAC_reads_edited_2.csv")

#heatmap
library(pheatmap)
library(gplots)

ATAC_data_heatmap <- ATAC_data[,c(1,14:19)]

ATAC_data_heatmap_rownames <- ATAC_data_heatmap$PK

rownames(ATAC_data_heatmap) <- ATAC_data_heatmap_rownames

ATAC_data_heatmap <- ATAC_data_heatmap[,c(2:7)]

colnames(ATAC_data_heatmap) <- c("A10.5", "A12", "A19", "D10.5", "D12", "D19")

ATAC_data_heatmap1 <- as.matrix(ATAC_data_heatmap)

ATAC_data_heatmap1 <- pheatmap(ATAC_data_heatmap1, cluster_rows = T, cluster_cols = T, color = colorRampPalette(c("blue", "white", "yellow2"))(100))

#no zeros
ATAC_data_heatmap$sum <- rowSums(ATAC_data_heatmap)

ATAC_data_heatmap_no_0 <- ATAC_data_heatmap[!ATAC_data_heatmap$sum == 0,]

ATAC_data_heatmap_no_0 <- ATAC_data_heatmap_no_0[,c(1:6)]

colnames(ATAC_data_heatmap_no_0) <- c("A10.5", "A12", "A19", "D10.5", "D12", "D19")

ATAC_data_heatmap_no_0 <- as.matrix(ATAC_data_heatmap_no_0)

ATAC_data_heatmap_no_0 <- pheatmap(ATAC_data_heatmap_no_0, cluster_rows = T, cluster_cols = T, color = colorRampPalette(c("blue", "white", "yellow2"))(100))

#PCA
library(ggbiplot)

PCA.groups.all <-c("10.5", "12", "19", "10.5", "12", "19")
PCA.groups.all <- as.factor(PCA.groups.all)

ATAC_data_PCA <- ATAC_data[,c(1,14:19)]

ATAC_data_PCA_rownames <- ATAC_data_PCA$PK

rownames(ATAC_data_PCA) <- ATAC_data_PCA_rownames

ATAC_data_PCA <- ATAC_data_PCA[,c(2:7)]

ATAC_data_PCA$sum <- rowSums(ATAC_data_PCA)

ATAC_data_PCA <- ATAC_data_PCA[!ATAC_data_PCA$sum == 0,]

ATAC_data_PCA <- ATAC_data_PCA[,c(1:6)]

t_ATAC_data_PCA <- t(ATAC_data_PCA)

PCA.t_ATAC_data_PCA.comp <- prcomp(t_ATAC_data_PCA, center = TRUE, scale. = TRUE)

Treatment <- c(rep("Alcohol", 3), rep("DEAB", 3))
Treatment <- as.factor(Treatment)

PCA <- ggbiplot(PCA.t_ATAC_data_PCA.comp, ellipse=F, ellipse.fill = F, obs.scale = 1, var.scale = 1, var.axes=FALSE, labels=rownames(PCA.t_ATAC_data_PCA.comp),  
                groups = PCA.groups.all) + geom_point(aes(colour=PCA.groups.all, shape = Treatment), size = 6) +  
  scale_color_manual(name="Developmental Stage", values=c("darkorange1", "darkviolet", "blue")) +
  scale_shape_manual(name="Treatment", values=c(15,17)) +
  
  theme(axis.title=element_text(size=10), axis.text=element_text(size=10), legend.text=element_text(size=10), legend.title=element_text(size=10))
PCA



