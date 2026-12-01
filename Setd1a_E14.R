#Saves

dir.create("results_Setd1a", showWarnings = FALSE)

saveRDS(salmonQuant2,          "results_Setd1a/salmonQuant2.rds")

saveRDS(aSwitchList_Setd1a_E14,          "results_Setd1a/aSwitchList_Setd1a_E14.rds")
saveRDS(aSwitchListFiltered_Setd1a_E14,  "results_Setd1a/aSwitchListFiltered_Setd1a_E14.rds")
saveRDS(aSwitchListAnalyzed_Setd1a_E14,  "results_Setd1a/aSwitchListAnalyzed_Setd1a_E14.rds")
saveRDS(aSwitchListAnalyzed_Setd1a_E14_D, "results_Setd1a/aSwitchListAnalyzed_Setd1a_E14_D.rds")
saveRDS(aSwitchListExtracted_Setd1a_E14_D, "results_Setd1a/aSwitchListExtracted_Setd1a_E14_D.rds")

salmonQuant2 <- readRDS("results_Setd1a/salmonQuant2.rds")
aSwitchList_Setd1a_E14 <- readRDS("results_Setd1a/aSwitchList_Setd1a_E14.rds")
aSwitchListFiltered_Setd1a_E14 <- readRDS("results_Setd1a/aSwitchListFiltered_Setd1a_E14.rds")
aSwitchListAnalyzed_Setd1a_E14_D <- readRDS("results_Setd1a/aSwitchListAnalyzed_Setd1a_E14_D.rds")

dir.create("My_design_folder", showWarnings = FALSE, recursive = TRUE)
write.csv(myDesign_Setd1a, "My_design_folder/myDesign_Setd1a", row.names = FALSE)

#Load
library(IsoformSwitchAnalyzeR)
library(dplyr)
library(edgeR)

#Importing into R

metaData_Setd1a <- read.csv("Setd1a_salmon/sample_meta 1.csv", stringsAsFactors = FALSE)
metaE14 <- metaData_Setd1a[metaData_Setd1a$age == "E14",]

myDesign_Setd1a_E14 <- data.frame(
  sampleID = metaE14$sampleID,
  condition = metaE14$genotype
)

colnames(salmonQuant2$counts)
myDesign_Setd1a_E14$sampleID
setdiff(myDesign_Setd1a_E14$sampleID, colnames(salmonQuant2$counts))

myDesign_Setd1a_E14$sampleID <- paste0(myDesign_Setd1a_E14$sampleID, "_salmon_transcripts")

aSwitchList_Setd1a_E14 <- importRdata(
  isoformCountMatrix = salmonQuant2$counts,
  isoformRepExpression = salmonQuant2$abundance,
  designMatrix = myDesign_Setd1a_E14,
  isoformExonAnnoation = "/Users/rayyanahamad/Dissertation try 2/gencode.vM37.primary_assembly.annotation.gtf",
  isoformNtFasta = "/Users/rayyanahamad/Dissertation try 2/gencode.vM37.transcripts.fa",
  estimateDifferentialGeneRange = FALSE,
  showProgress = FALSE
)

#Filtering

aSwitchListFiltered_Setd1a_E14 <- preFilter(
  switchAnalyzeRlist = aSwitchList_Setd1a_E14,
  isoCount = 10,
  min.Count.prop = 0.7,
  IFcutoff = 0.1,
  min.IF.prop = 0.5,
  removeSingleIsoformGenes = TRUE
)

#SatuRn

aSwitchListAnalyzed_Setd1a_E14 <- isoformSwitchTestSatuRn(
  switchAnalyzeRlist = aSwitchListFiltered_Setd1a_E14,
  reduceToSwitchingGenes = TRUE
)

#Warning message recommended to use DEXSeq

aSwitchListAnalyzed_Setd1a_E14_D <- isoformSwitchTestDEXSeq(
  switchAnalyzeRlist = aSwitchListFiltered_Setd1a_E14,
  reduceToSwitchingGenes = TRUE
)

extractSwitchSummary(aSwitchListAnalyzed_Setd1a_E14_D)

#Analyzing known isoforms

"orfAnalysis" %in% names( aSwitchList_Setd1a_E14 )

#Extracting Nucleotide and AA sequences

aSwitchListExtracted_Setd1a_E14_D <- extractSequence(
  aSwitchListAnalyzed_Setd1a_E14_D,
  pathToOutput = "results_Setd1a/E14_sequences",
  writeToFile = TRUE
)

extractSwitchSummary(aSwitchListExtracted_Setd1a_E14_D)

#External Sequence Analysis
#PFAM

aSwitchListPFAM_Setd1a_E14 <- analyzePFAM(
  switchAnalyzeRlist = aSwitchListExtracted_Setd1a_E14_D,
  pathToPFAMresultFile = "~/Dissertation try 2/results_Setd1a/E14_sequences/pfam_results.txt",
  showProgress = FALSE
)

analyze

#DeepLoc2

aSwitchListDeepLoc2_Setd1a_E14 <- analyzeDeepLoc2(
  switchAnalyzeRlist = aSwitchListExtracted_Setd1a_E14_D,
  pathToDeepTMHMMresultFile = 
)

