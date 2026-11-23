#Saves

dir.create("results_Setd1a", showWarnings = FALSE)

saveRDS(salmonQuant2,          "results_Setd1a/salmonQuant2.rds")

saveRDS(aSwitchList_Setd1a,          "results/aSwitchList_Setd1a.rds")
saveRDS(aSwitchListFiltered_Setd1a,  "results/aSwitchListFiltered_Setd1a.rds")
saveRDS(aSwitchListAnalyzed_Setd1a,  "results/aSwitchListAnalyzed_Setd1a.rds")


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

