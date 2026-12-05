#去批次效应
library(MMUPHin)
library(magrittr)
library(dplyr)
library(ggplot2)
CRC_meta <- read.table("all.去批次.metadata.delete.txt",header=T,sep="\t",row.names=1)
CRC_abd <- read.csv("fun.species.relative.abundance.delete.txt",header=T,sep="\t",row.names=1)
fit_adjust_batch <- adjust_batch(feature_abd = CRC_abd,
                                 batch = "AccessionID",
                                 covariates = "Group",
                                 data = CRC_meta,
                                 control = list(verbose = FALSE))
CRC_abd_adj <- fit_adjust_batch$feature_abd_adj
write.table(CRC_abd_adj,"去批次fun.species.relative.abundance.txt",quote=FALSE,sep="\t")

CRC_bac<- read.csv("bac.species.relative.abundance.delete.txt",header=T,sep="\t",row.names=1)
fit_adjust_batch_bac <- adjust_batch(feature_abd = CRC_bac,
                                 batch = "AccessionID",
                                 covariates = "Group",
                                 data = CRC_meta,
                                 control = list(verbose = FALSE))
CRC_bac_adj <- fit_adjust_batch_bac$feature_abd_adj
write.table(CRC_bac_adj,"去批次bac.species.relative.abundance.txt",quote=FALSE,sep="\t")