args <- commandArgs(TRUE)
if (!length(args)) stop("usage: Rscript run_sdm.R config.yaml")
suppressMessages(library(sigaltSDM))
run_sdm(args[1])
