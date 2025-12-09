library(tidyverse)
library(openxlsx)
library(scMINER)
library(anndata)
library(icesTAF)
library(Seurat)
library(SingleCellExperiment)

rm(list = ls())
gc()

## Define Directory

setwd("..")

## Load Seurat Object

SeuratObject <- readRDS("data/GSE186780_AST23and2KO_MBO.rds")

scminer_dir <- createProjectSpace(project_dir = "Run", project_name = "CALM")

## Convert Seurat Object into SparseEset

meta.data<-SeuratObject@meta.data

feature.data<-data.frame(rownames(SeuratObject@assays$integrated$data))
colnames(feature.data)<-"geneSymbol"
rownames(feature.data)<-feature.data$geneSymbol

expression <- SeuratObject@assays$integrated@data

eset <- createSparseEset(input_matrix =expression,
                         cellData = meta.data,
                         featureData =  feature.data,
                         projectID = "CALM",
                         addMetaData = TRUE)

keep_samples <- pData(eset)$cluster_labels == "Neurons-DA"

eset_filtered <- eset[, keep_samples]

saveRDS(eset_filtered, file = "data/CALM_eset_Neurons.rds")

eset <- readRDS("data/CALM_eset_Neurons.rds")

## Create SJARACNe input Objects by taking into consideration:
##    a) transcription factors (TFs) as gene hubs
##    b) Signalling genes (SIGs) as gene hubs

## Columns with any illegal characters can not be used for groupping
generateSJARACNeInput(input_eset = eset, 
                      group_name = "orig.ident", 
                      sjaracne_dir = "./Run/CALM/SJARACNe", 
                      species_type = "hg", 
                      driver_type = "TF_SIG", 
                      downSample_N = NULL)

## RUN SJARACNe


## Calculate Activity

eset <- readRDS("data/CALM_eset_Neurons.rds")

activity.eset <- getActivity_inBatch(input_eset = eset,
                                     sjaracne_dir = "./Run/CALM/SJARACNe",
                                     group_name = "orig.ident", 
                                     driver_type = "TF_SIG", 
                                     activity_method = "mean", 
                                     do.z_normalization = F)

saveRDS(activity.eset, file = "data/CALM_eset_Neurons_activity.rds")

## Differential Activity Analyses

results <- getDA(input_eset = activity.eset, 
                 group_by = "orig.ident", 
                 g1 = "AST23", 
                 use_method = "t.test")


write.csv(results, file = "data/DA_results_AST23vsIsogenic.csv", row.names = F, quote = F)

