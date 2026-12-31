# parallelize installation using all available cores
options(Ncpus = parallel::detectCores())
Sys.setenv(MAKEFLAGS = paste0("-j", parallel::detectCores()))

install.packages("remotes")
remotes::install_version("tidyverse", version = "2.0.0")
remotes::install_version("jsonlite", version = "2.0.0")
remotes::install_version("BiocManager", version = "1.30.26")
BiocManager::install(c("BSgenome.Hsapiens.UCSC.hg38", "BSgenome.Hsapiens.UCSC.hg19"))
remotes::install_version("SATS", version = "1.0.11", repos = BiocManager::repositories())
