# Install packages
if (!requireNamespace("BiocManager", quietly = TRUE)){
  install.packages("BiocManager")
  BiocManager::install()
}
BiocManager::install("IsoformSwitchAnalyzeR")
install.packages("dplyr")
BiocManager::install("edgeR")


#Saves

dir.create("results_Setd1a", showWarnings = FALSE)

saveRDS(salmonQuant2,          "results_Setd1a/salmonQuant2.rds")

saveRDS(aSwitchList_Setd1a,          "results_Setd1a/aSwitchList_Setd1a.rds")
saveRDS(aSwitchListFiltered_Setd1a,  "results_Setd1a/aSwitchListFiltered_Setd1a.rds")
saveRDS(aSwitchListAnalyzed_Setd1a,  "results_Setd1a/aSwitchListAnalyzed_Setd1a.rds")
saveRDS(aSwitchListAnalyzed2_Setd1a,  "results_Setd1a/aSwitchListAnalyzed2_Setd1a.rds")
saveRDS(aSwitchListAnalyzed_0.025_Setd1a,  "results_Setd1a/aSwitchListAnalyzed_0.025_Setd1a.rds")

salmonQuant2 <- readRDS("results_Setd1a/salmonQuant2.rds")
aSwitchLost_Setd1a <- readRDS("results_Setd1a/aSwitchList_Setd1a.rds")
aSwitchListFiltered_Setd1a <- readRDS("results_Setd1a/aSwitchListFiltered_Setd1a.rds")

dir.create("My_design_folder", showWarnings = FALSE, recursive = TRUE)
write.csv(myDesign_Setd1a, "My_design_folder/myDesign_Setd1a", row.names = FALSE)

#Load
library(IsoformSwitchAnalyzeR)
library(dplyr)
library(edgeR)


#Importing into R
salmonQuant2 <- importIsoformExpression(
  parentDir = "Setd1a_salmon"
)

metaData_Setd1a <- read.csv("Setd1a_salmon/sample_meta 1.csv", stringsAsFactors = FALSE)

myDesign_Setd1a <- data.frame(
  sampleID = metaData_Setd1a$sampleID,
  condition = metaData_Setd1a$genotype,
  age = metaData_Setd1a$age
)

colnames(salmonQuant2$counts)
myDesign_Setd1a$sampleID
setdiff(myDesign_Setd1a$sampleID, colnames(salmonQuant2$counts))

myDesign_Setd1a$sampleID <- paste0(myDesign_Setd1a$sampleID, "_salmon_transcripts")

aSwitchList_Setd1a <- importRdata(
  isoformCountMatrix = salmonQuant2$counts,
  isoformRepExpression = salmonQuant2$abundance,
  designMatrix = myDesign_Setd1a,
  isoformExonAnnoation = "/Users/rayyanahamad/Dissertation try 2/gencode.vM37.primary_assembly.annotation.gtf",
  isoformNtFasta = "/Users/rayyanahamad/Dissertation try 2/gencode.vM37.transcripts.fa",
  estimateDifferentialGeneRange = FALSE,
  showProgress = FALSE
)

#Filtering

aSwitchListFiltered_Setd1a <- preFilter(
  switchAnalyzeRlist = aSwitchList_Setd1a,
  isoCount = 10,
  min.Count.prop = 0.7,
  IFcutoff = 0.1,
  min.IF.prop = 0.5,
  removeSingleIsoformGenes = TRUE
)

#SatuRn

aSwitchListAnalyzed_Setd1a <- isoformSwitchTestSatuRn(
  switchAnalyzeRlist = aSwitchListFiltered_Setd1a,
  reduceToSwitchingGenes = TRUE
)

#Try again with reduce to switching genes = FALSE

aSwitchListAnalyzed2_Setd1a <- isoformSwitchTestSatuRn(
  switchAnalyzeRlist = aSwitchListFiltered_Setd1a,
  reduceToSwitchingGenes = FALSE
)

extractSwitchSummary(aSwitchListAnalyzed2_Setd1a)

#Try again with dIF = 0.025

aSwitchListAnalyzed_0.025_Setd1a <- isoformSwitchTestSatuRn(
  switchAnalyzeRlist = aSwitchListFiltered_Setd1a,
  dIFcutoff = 0.025,
  reduceToSwitchingGenes = FALSE
)

extractSwitchSummary(aSwitchListAnalyzed_0.025_Setd1a)

#Results = NULL, move onto age specific analysis