#!/usr/bin/env Rscript
# CytoCommunity Step3 (authors' Tutorial/Unsupervised/Step3_TCNEnsemble.R) with the folder passed as an argument.
#   Rscript cytocommunity/tcn_ensemble.R <native_results dir containing Run1..RunN>
library(diceR)
args <- commandArgs(trailingOnly = TRUE)
LastStep_OutputFolderName <- paste0(args[1], "/")
NodeMask <- read.csv(paste0(LastStep_OutputFolderName, "Run1/NodeMask.csv"), header = FALSE)
nonzero_ind <- which(NodeMask$V1 == 1)
allSoftClustFile <- list.files(path = LastStep_OutputFolderName, pattern = "TCN_AssignMatrix1.csv", recursive = TRUE)
allHardClustLabel <- vector()
for (i in 1:length(allSoftClustFile)) {
  ClustMatrix <- read.csv(paste0(LastStep_OutputFolderName, allSoftClustFile[i]), header = FALSE, sep = ",")
  ClustMatrix <- ClustMatrix[nonzero_ind, ]
  HardClustLabel <- apply(as.matrix(ClustMatrix), 1, which.max)
  rm(ClustMatrix)
  allHardClustLabel <- cbind(allHardClustLabel, as.vector(HardClustLabel))
}
finalClass <- diceR::majority_voting(allHardClustLabel, is.relabelled = FALSE)
write.table(finalClass, file = paste0(LastStep_OutputFolderName, "TCNLabel_MajorityVoting.csv"),
            append = FALSE, quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("majority voting over", length(allSoftClustFile), "runs ->", length(unique(finalClass)), "TCNs\n")
