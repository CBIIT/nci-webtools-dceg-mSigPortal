library(tidyverse)
library(cowplot)
library(ggsci)
library(ggrepel)
library(factoextra)
library(scales)
library(ggpubr)
library(jsonlite)
library(aws.s3)
source("services/R/utils.R")

# capture console output for all functions called in wrapper
wrapper <- function(fn, args, config = list()) {
  stdout <- vector("character")
  con <- textConnection("stdout", "wr", local = TRUE)
  sink(con, type = "message")
  sink(con, type = "output")

  output <- list()

  tryCatch(
    {
      output <- get(paste0("msigportal.", fn))(args, config)
    },
    known_error = function(e) {
      print(e)
      output <<- append(output, list(error = e$message))
    },
    error = function(e) {
      print(e)
      output <<- append(output, list(uncaughtError = e$message))
    },
    finally = {
      sink(con)
      sink(con)
      return(toJSON(list(stdout = stdout, output = output), pretty = TRUE, auto_unbox = TRUE))
    }
  )
}

# Whole-study files repeat samples under an aggregate "ALL" cancer in some studies; see database/README.md
drop_aggregate_cancer_rows <- function(data) {
  specific <- unique(data$Sample[data$Cancer_Type != "ALL"])
  data[!(data$Cancer_Type == "ALL" & data$Sample %in% specific), ]
}

# load public seqmatrix data from S3
# Returns list with either 'data' on success or 'error' on failure
# PanCancer ("*ALL") loads the full study file across all cancer types; requires experimentalStrategy
load_public_seqmatrix_data <- function(study, cancerType, experimentalStrategy = NULL, config, subset_files) {
  if (cancerType %in% c("*ALL", "PanCancer")) {
    if (is.null(experimentalStrategy)) {
      return(list(error = paste0("Experimental strategy required for PanCancer data. Study: ", study)))
    }
    data <- s3load_as(paste0(config$prefix, "Seqmatrix/", study, "_", experimentalStrategy, "_seqmatrix_refdata.RData"), config$bucket)
    return(list(data = drop_aggregate_cancer_rows(data)))
  }

  # Build filter based on whether Dataset is provided
  if (is.null(experimentalStrategy)) {
    publicDataFile <- subset_files %>%
      filter(Study == study, Cancer_Type == cancerType) %>%
      pull(file)
  } else {
    publicDataFile <- subset_files %>%
      filter(Study == study, Cancer_Type == cancerType, Dataset == experimentalStrategy) %>%
      pull(file)
  }

  if (length(publicDataFile) == 0) {
    error_msg <- if (is.null(experimentalStrategy)) {
      paste0("Seqmatrix data not found for Study: ", study, " Cancer Type: ", cancerType)
    } else {
      paste0("Seqmatrix data not found for Study: ", study, " Cancer Type: ", cancerType, " Dataset: ", experimentalStrategy)
    }
    return(list(error = error_msg))
  }

  data <- s3load_as(paste0(config$prefix, "Seqmatrix/", publicDataFile), config$bucket)
  return(list(data = data))
}

# get all Reference Signature Set options using profile_name (profile type and matrix size)
msigportal.getReferenceSignatureSets <- function(args, config) {
  library(stringr)
  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))
  signatureSets <- str_sort(signature_refsets %>% filter(Profile == profile_name) %>% pull(Signature_set_name) %>% unique(), numeric = TRUE)

  return(signatureSets)
}

# get list of signatures in the selected signature set
msigportal.getSignaturesR <- function(args, config) {
  library(stringr)
  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))
  signature_refsets_input <- signature_refsets %>% filter(Profile == profile_name, Signature_set_name == args$signatureSetName)
  refsig <- signature_refsets_input %>%
    select(Signature_name, MutationType, Contribution) %>%
    distinct() %>%
    pivot_wider(names_from = Signature_name, values_from = Contribution)
  signatures <- str_sort(colnames(refsig[1, -1]), numeric = TRUE)

  return(signatures)
}

# get public svgFiles and load into session
msigportal.getPublicData <- function(args, config) {
  infoFile <- ""
  if (args$study == "PCAWG") {
    infoFile <- "PCAWG_WGS_seqmatrix_refdata_info.RData"
  } else if (args$study == "TCGA") {
    infoFile <- "TCGA_WES_seqmatrix_refdata_info.RData"
  } else if (args$study == "Breast560") {
    infoFile <- "Breast560_WGS_seqmatrix_refdata_info.RData"
  } else if (args$study == "Sherlock-Lung-232") {
    infoFile <- "Sherlock-Lung-232_WGS_seqmatrix_refdata_info.RData"
  } else if (args$study == "ChernobylThyroid") {
    infoFile <- "ChernobylThyroid_WGS_seqmatrix_refdata_info.RData"
  } else if (args$study == "Mutographs-ESCC") {
    infoFile <- "Mutographs-ESCC_WGS_seqmatrix_refdata_info.RData"
  } else if (args$study == "LCM-Normal-Tissues") {
    infoFile <- "LCM-Normal-Tissues_WGS_seqmatrix_refdata_info.RData"
  } else {
    stop("Cannot find public data file")
  }

  s3load(paste0(config$prefix, "Seqmatrix/", infoFile), config$bucket)

  svgfiles <- seqmatrix_refdata_info %>% mutate(Path = paste0(config$prefix, "Seqmatrix/", Path))
  if (args$cancerType == "PanCancer") {
    svgfiles_public <- svgfiles %>%
      filter(Study == args$study, Dataset == args$experimentalStrategy) %>%
      drop_aggregate_cancer_rows() %>%
      select(-Study) %>%
      arrange(Sample)
  } else {
    svgfiles_public <- svgfiles %>%
      filter(Study == args$study, Cancer_Type == args$cancerType, Dataset == args$experimentalStrategy) %>%
      select(-Study) %>%
      arrange(Sample)
  }

  return(list(svgList = svgfiles_public))
}

# Tumor Mutation Burden ---------------------------------------------------
msigportal.profilerSummary <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  plotPath <- paste0(config$savePath, "profilerSummary.svg")

  matrixList <- fromJSON(args$matrixList)

  data_input <- tibble()

  for (i in 1:dim(matrixList)[1]) {
    matrixfile_selected <- matrixList$Path[i]
    data_input_tmp <- read_delim(paste0(config$savePath, "../../", matrixfile_selected), delim = "\t")
    if (dim(data_input_tmp)[1] > 0) {
      data_input_tmp <- data_input_tmp %>%
        pivot_longer(cols = -MutationType) %>%
        group_by(name) %>%
        summarise(Mutations = sum(value, na.rm = TRUE)) %>%
        mutate(Profile = paste0(matrixList$Profile_Type[i], matrixList$Matrix_Size[i])) %>%
        select(Sample = name, Profile, Mutations)
      data_input <- bind_rows(data_input, data_input_tmp)
    }
  }
  profile_heatmap_plot(data = data_input, output_plot = plotPath)

  return(list(plotPath = plotPath))
}

msigportal.profilerSummaryPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "profilerSummary.svg")

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data

  data_input <- seqmatrix_refdata_public %>%
    group_by(Sample, Profile) %>%
    summarise(Mutations = sum(Mutations, na.rm = TRUE)) %>%
    ungroup()

  profile_heatmap_plot(data = data_input, output_plot = plotPath)

  return(list(plotPath = plotPath))
}

### Cosine Similarity tab ###
# section 1: Cosine similarity within samples #
msigportal.cosineSimilarityWithin <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  plotPath <- paste0(config$savePath, "cos_sim_within.svg")
  txtPath <- paste0(config$savePath, "cos_sim_within.txt")

  data_input <- read_delim(args$matrixFile, delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)
  # Heatmap of cosine similarity within samples  and put on the web---------------------------
  tryCatch(
    {
      cos_sim_res1 <- cos_sim_df(data_input, data_input)
      plot_cosine_heatmap_df(cos_sim_res1, cluster_rows = TRUE, plot_values = FALSE, output_plot = plotPath)
      cos_sim_res1 %>% write_delim(txtPath, delim = "\t", col_names = T)
      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.cosineSimilarityWithinPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "cos_sim_within.svg")
  txtPath <- paste0(config$savePath, "cos_sim_within.txt")

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data

  data_input <- seqmatrix_refdata_public %>%
    filter(Profile == paste0(args$profileType, args$matrixSize)) %>%
    select(MutationType, Sample, Mutations) %>%
    pivot_wider(id_cols = MutationType, names_from = Sample, values_from = Mutations)

  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)
  # Heatmap of cosine similarity within samples  and put on the web---------------------------
  tryCatch(
    {
      cos_sim_res1 <- cos_sim_df(data_input, data_input)
      plot_cosine_heatmap_df(cos_sim_res1, cluster_rows = TRUE, plot_values = FALSE, output_plot = plotPath)
      cos_sim_res1 %>% write_delim(txtPath, delim = "\t", col_names = T)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# section 2: Cosine similarity  to reference signatures
# Two parameters need: Profile Type, Reference Signature Set
# Profile Type only support SBS, DBS, ID
msigportal.cosineSimilarityRefSig <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "cos_sim_refsig.svg")
  txtPath <- paste0(config$savePath, "cos_sim_refsig.txt")

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))
  signature_refsets_data <- signature_refsets %>% filter(Profile == profile_name, Signature_set_name == args$signatureSet)
  refsig <- signature_refsets_data %>%
    select(Signature_name, MutationType, Contribution) %>%
    distinct() %>%
    pivot_wider(names_from = Signature_name, values_from = Contribution)

  data_input <- read_delim(args$matrixFile, delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  # Heatmap of cosine similarity to reference set signature and put on the web---------------------------
  tryCatch(
    {
      cos_sim_res2 <- cos_sim_df(data_input, refsig)
      plot_cosine_heatmap_df(cos_sim_res2, cluster_rows = TRUE, plot_values = FALSE, output_plot = plotPath)
      cos_sim_res2 %>% write_delim(txtPath, delim = "\t", col_names = T)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.cosineSimilarityRefSigPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)
  signature_refsets <- load_signature_refsets(config, args$study, args$experimentalStrategy)

  plotPath <- paste0(config$savePath, "cos_sim_refsig.svg")
  txtPath <- paste0(config$savePath, "cos_sim_refsig.txt")

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))
  signature_refsets_data <- signature_refsets %>% filter(Profile == profile_name, Signature_set_name == args$signatureSet)
  assert_signature_set(signature_refsets_data, args$signatureSet, profile_name, args$study)
  refsig <- signature_refsets_data %>%
    select(Signature_name, MutationType, Contribution) %>%
    distinct() %>%
    pivot_wider(names_from = Signature_name, values_from = Contribution)

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data

  data_input <- seqmatrix_refdata_public %>%
    filter(Profile == profile_name) %>%
    select(MutationType, Sample, Mutations) %>%
    pivot_wider(id_cols = MutationType, names_from = Sample, values_from = Mutations)
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  # Heatmap of cosine similarity to reference set signature and put on the web---------------------------
  tryCatch(
    {
      cos_sim_res2 <- cos_sim_df(data_input, refsig)
      plot_cosine_heatmap_df(cos_sim_res2, cluster_rows = TRUE, plot_values = FALSE, output_plot = plotPath)
      cos_sim_res2 %>% write_delim(txtPath, delim = "\t", col_names = T)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# section 3: Cosine similarity to Public data -----------------------------
# find the common profile between data and seqmatrix
msigportal.cosineSimilarityPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "cos_sim_public.svg")
  txtPath <- paste0(config$savePath, "cos_sim_public.txt")

  ## input data
  data_input <- read_delim(args$matrixFile, delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  ## seqmatrix data from public data
  result <- load_public_seqmatrix_data(args$study, args$cancerType, NULL, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  publicData <- result$data


  sigmatrix_data <- publicData %>%
    filter(Profile == args$profileName) %>%
    select(Sample, MutationType, Mutations) %>%
    pivot_wider(names_from = Sample, values_from = Mutations)

  # Heatmap of cosine similarity to public seqmatrix data and put on the web---------------------------
  tryCatch(
    {
      cos_sim_res3 <- cos_sim_df(data_input, sigmatrix_data)
      plot_cosine_heatmap_df(cos_sim_res3, cluster_rows = TRUE, plot_values = FALSE, output_plot = plotPath)
      cos_sim_res3 %>% write_delim(txtPath, delim = "\t", col_names = T)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}


### Profile Comparison tab ###
# section 1: Cosine similarity within samples
# three parameters need: Profile Type, Sample Name1 and Sample Name2
msigportal.profileComparisonWithin <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  plotPath <- paste0(config$savePath, "pro_com_within.svg")
  txtPath <- paste0(config$savePath, "pro_com_within.txt")

  data_input <- read_delim(paste0(config$savePath, "../../", args$matrixFile), delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  profile1 <- data_input %>% select(MutationType, one_of(args$sampleName1))
  profile2 <- data_input %>% select(MutationType, one_of(args$sampleName2))

  tryCatch(
    {
      if (dim(profile1)[2] != 2) {
        stop(paste0("Sample: ", args$sampleName1, " has no Data. Try a different sample."))
      }
      if (dim(profile2)[2] != 2) {
        stop(paste0("Sample: ", args$sampleName2, " has no Data. Try a different sample."))
      }

      plot_compare_profiles_diff(profile1, profile2, condensed = FALSE, output_plot = plotPath, output_data = txtPath)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.profileComparisonWithinPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "pro_com_within.svg")
  txtPath <- paste0(config$savePath, "pro_com_within.txt")

  matrix_size <- if_else(args$profileType == "SBS", "96", if_else(args$profileType == "DBS", "78", if_else(args$profileType == "ID", "83", NA_character_)))
  profile_name <- paste0(args$profileType, matrix_size)

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data


  data_input <- seqmatrix_refdata_public %>%
    filter(Profile == profile_name) %>%
    select(MutationType, Sample, Mutations) %>%
    filter(Sample %in% c(args$sampleName1, args$sampleName2)) %>%
    pivot_wider(id_cols = MutationType, names_from = Sample, values_from = Mutations)

  profile1 <- data_input %>% select(MutationType, one_of(args$sampleName1))
  profile2 <- data_input %>% select(MutationType, one_of(args$sampleName2))
  tryCatch(
    {
      plot_compare_profiles_diff(profile1, profile2, condensed = FALSE, output_plot = plotPath, output_data = txtPath)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# section 2: Comparison to reference signatures #
# four parameters need: “Profile Type”, “Sample Name”, “Reference Signature Set” and “Compare Single Signature or Combined Signatures” #
msigportal.profileComparisonRefSig <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "pro_com_refsig.svg")
  txtPath <- paste0(config$savePath, "pro_com_refsig.txt")

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))

  signature_refsets_input <- signature_refsets %>%
    filter(Profile == profile_name, Signature_set_name == args$signatureSet) %>%
    distinct(Signature_set_name, Signature_name, MutationType, Contribution)
  refsig <- signature_refsets_input %>%
    select(Signature_name, MutationType, Contribution) %>%
    pivot_wider(names_from = Signature_name, values_from = Contribution)

  if (str_detect(args$compare, ";")) {
    profile2 <- signature_sum_operation(sigdatabase = signature_refsets_input, sigsetname = args$signatureSet, formulax = args$compare, outsigname = "Reconstructed")
    profile_names <- c("Original", "Reconstructed")
  } else {
    profile2 <- refsig %>% select(MutationType, one_of(args$compare))
  }

  data_input <- read_delim(paste0(config$savePath, "../../", args$matrixFile), delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  profile1 <- data_input %>% select(MutationType, one_of(args$sampleName))
  tryCatch(
    {
      if (dim(profile1)[2] != 2) {
        stop(paste0("Sample: ", args$sampleName, " has no Data. Try a different sample."))
      }

      profile_names <- c(colnames(profile1)[2], colnames(profile2)[2])
      plot_compare_profiles_diff(profile1, profile2, condensed = FALSE, profile_names = profile_names, output_plot = plotPath, output_data = txtPath)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.profileComparisonRefSigPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  signature_refsets <- load_signature_refsets(config, args$study, args$experimentalStrategy)
  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "pro_com_refsig.svg")
  txtPath <- paste0(config$savePath, "pro_com_refsig.txt")

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))

  signature_refsets_input <- signature_refsets %>%
    filter(Profile == profile_name, Signature_set_name == args$signatureSet) %>%
    distinct(Signature_set_name, Signature_name, MutationType, Contribution)
  assert_signature_set(signature_refsets_input, args$signatureSet, profile_name, args$study)
  refsig <- signature_refsets_input %>%
    select(Signature_name, MutationType, Contribution) %>%
    pivot_wider(names_from = Signature_name, values_from = Contribution)

  tryCatch(
    {
      if (str_detect(args$compare, ";")) {
        profile2 <- signature_sum_operation(sigdatabase = signature_refsets_input, sigsetname = args$signatureSet, formulax = args$compare, outsigname = "Reconstructed")
        profile_names <- c("Original", "Reconstructed")
      } else {
        profile2 <- refsig %>% select(MutationType, one_of(args$compare))
      }
      result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
      if (!is.null(result$error)) {
        return(result)
      }
      seqmatrix_refdata_public <- result$data

      profile1 <- seqmatrix_refdata_public %>%
        filter(Profile == profile_name) %>%
        select(MutationType, Sample, Mutations) %>%
        filter(Sample %in% c(args$sampleName)) %>%
        pivot_wider(id_cols = MutationType, names_from = Sample, values_from = Mutations)
      profile_names <- c(colnames(profile1)[2], colnames(profile2)[2])
      plot_compare_profiles_diff(profile1, profile2, condensed = FALSE, profile_names = profile_names, output_plot = plotPath, output_data = txtPath)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# section 3: Profile Comparison to Public data ----------------------------
msigportal.profileComparisonPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  plotPath <- paste0(config$savePath, "pro_com_public.svg")
  txtPath <- paste0(config$savePath, "pro_com_public.txt")

  ## input data
  data_input <- read_delim(paste0(config$savePath, "../../", args$matrixFile), delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)
  profile1 <- data_input %>% select(MutationType, one_of(args$userSample))

  ## seqmatrix data from public data
  result <- load_public_seqmatrix_data(args$study, args$cancerType, NULL, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  publicData <- result$data


  profile2 <- publicData %>%
    filter(Profile == args$profileName) %>%
    select(Sample, MutationType, Mutations) %>%
    filter(Sample == args$publicSample) %>%
    pivot_wider(names_from = Sample, values_from = Mutations)
  tryCatch(
    {
      plot_compare_profiles_diff(profile1, profile2, condensed = FALSE, output_plot = plotPath, output_data = txtPath)

      return(list(plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.mpeaUser <- function(args, ...) {
  source("services/R/Sigvisualfunc.R")
  data_input <- read_delim(args$matrixFile, delim = "\t")
  data_input <- data_input %>%
    select_if(~ !is.numeric(.) || sum(.) > 0) %>%
    pivot_longer(cols = -MutationType) %>%
    mutate(Study = "Input") %>%
    select(Study, Sample = name, MutationType, Mutations = value) %>%
    mutate(Type = str_sub(MutationType, 3, 5), SubType1 = str_sub(MutationType, 1, 1), SubType2 = str_sub(str_sub(MutationType, 7, 7))) %>%
    select(Study, Sample, MutationType, Type, SubType1, SubType2, Mutations)

  content_all_tmp <- content_extraction(data_input)
  data <- content_all_tmp %>%
    filter(N1 > args$proportion) %>%
    # add_count(Pattern, sort = T) %>%
    # select(pattern = Pattern, n)
    select(pattern = Pattern, n1 = N1)
  return(data)
}

# Motif analysis ----------------------------------------------------------
### parameters:
msigportal.mutationalPattern <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  plotPath <- paste0(config$savePath, "mpea.svg")
  txtPath <- paste0(config$savePath, "mpea.txt")

  data_input <- read_delim(paste0(config$savePath, "../../", args$matrixFile), delim = "\t")
  data_input <- data_input %>%
    select_if(~ !is.numeric(.) || sum(.) > 0) %>%
    pivot_longer(cols = -MutationType) %>%
    mutate(Study = "Input") %>%
    select(Study, Sample = name, MutationType, Mutations = value) %>%
    mutate(Type = str_sub(MutationType, 3, 5), SubType1 = str_sub(MutationType, 1, 1), SubType2 = str_sub(str_sub(MutationType, 7, 7))) %>%
    select(Study, Sample, MutationType, Type, SubType1, SubType2, Mutations)

  content_all_tmp <- content_extraction(data_input)
  data_tmp <- content_all_tmp %>%
    filter(N1 > args$proportion) %>%
    count(Pattern, sort = T) %>%
    mutate(Type = "Frequency of Mutational Pattern") %>%
    select(Type, Pattern, n)

  tryCatch(
    {
      context_plot(data = data_input, pattern = args$pattern, output_plot = plotPath)
      context_plot(data = data_input, pattern = args$pattern, data_return = TRUE) %>%
        arrange(desc(N1)) %>%
        write_delim(txtPath, delim = "\t", col_names = T)
      if (nrow(data_tmp) > 0L) {
        barPath <- paste0(config$savePath, "barchart.svg")
        barchart_plot2(data = data_tmp, plot_width = 16, plot_height = 5, output_plot = barPath)
        return(list(barPath = barPath, plotPath = plotPath, txtPath = txtPath))
      } else {
        print(paste0("No mutational pattern with proportion of mutations large than", args$proportion))
        return(list(plotPath = plotPath, txtPath = txtPath))
      }
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# Motif analysis ----------------------------------------------------------
### parameters:
msigportal.mutationalPatternPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Others/content_data_all.RData"), config$bucket)
  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  barPath <- paste0(config$savePath, "barchart.svg")
  plotPath <- paste0(config$savePath, "mpea.svg")
  txtPath <- paste0(config$savePath, "mpea.txt")

  data_tmp <- content_data_all %>%
    filter(N1 > args$proportion, str_detect(Study, paste0("^", args$study, "@"))) %>%
    count(Pattern, sort = T) %>%
    mutate(Type = "Frequency of Mutational Pattern") %>%
    select(Type, Pattern, n)

  tryCatch(
    {
      barchart_plot2(data = data_tmp, plot_width = 16, plot_height = 5, output_plot = barPath)

      result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
      if (!is.null(result$error)) {
        return(result)
      }
      seqmatrix_refdata <- result$data %>% filter(Study == args$study)

      data_input <- seqmatrix_refdata %>%
        filter(Profile == "SBS96") %>%
        mutate(Study = paste0(Study, "@", Cancer_Type)) %>%
        select(Study, Sample, MutationType, Mutations) %>%
        mutate(Type = str_sub(MutationType, 3, 5), SubType1 = str_sub(MutationType, 1, 1), SubType2 = str_sub(str_sub(MutationType, 7, 7))) %>%
        select(Study, Sample, MutationType, Type, SubType1, SubType2, Mutations)

      context_plot(data = data_input, pattern = args$pattern, output_plot = plotPath)
      context_plot(data = data_input, pattern = args$pattern, data_return = TRUE) %>%
        arrange(desc(N1)) %>%
        write_delim(txtPath, delim = "\t", col_names = T)

      return(list(barPath = barPath, plotPath = plotPath, txtPath = txtPath))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

### “Principal Component Analysis” ###
# Two parameters need: Profile Type, Reference Signature Set
# Profile Type only support SBS, DBS, ID
msigportal.pca <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)

  pca1 <- paste0(config$savePath, "pca1.svg")
  pca2 <- paste0(config$savePath, "pca2.svg")
  pca3 <- paste0(config$savePath, "pca3.svg")
  heatmap <- paste0(config$savePath, "heatmap.svg")
  pca2Data <- paste0(config$savePath, "pca2_data.txt")
  pca3Data <- paste0(config$savePath, "pca3_data.txt")
  heatmapData <- paste0(config$savePath, "heatmap_data.txt")

  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))

  data_input <- read_delim(args$matrixFile, delim = "\t")
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  # PCA plot ----------------------------------------------------------------
  mdata_input <- as.matrix(data_input[, -1])
  rownames(mdata_input) <- data_input$MutationType

  tryCatch(
    {
      res.pca <- prcomp(t(mdata_input), scale = FALSE, center = FALSE)

      # xleng <- dim(res.pca$x)[2] * 0.25 + 1
      # xleng <- if_else(xleng > 4, 4, xleng)
      # yleng <- 4
      pcap1 <- fviz_eig(res.pca, ncp = 10, main = "", addlabels = T) +
        theme(text = element_text(size = 15))
      # ggsave(filename = pca1, plot = pcap1, width = xleng, height = yleng)
      ggsave(filename = pca1, plot = pcap1)

      if ((dim(data_input)[2] - 1) > 35) {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), geom = "point", col.ind = "contrib", gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"), repel = TRUE)
      } else {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), col.ind = "contrib", gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"), repel = TRUE)
      }
      ggsave(filename = pca2, plot = pcap2, width = 10, height = 7)

      ## a link to download pca data1
      res.pca$x %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca2Data, delim = "\t", col_names = T)

      pcap3 <- fviz_pca_var(res.pca,
        axes = c(1, 2),
        col.var = "contrib", # Color by contributions to the PC
        gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
        repel = FALSE # Avoid text overlapping
      )
      ggsave(filename = pca3, plot = pcap3, width = 10, height = 7)


      # a link to download pca data2
      res.pca$rotation %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca3Data, delim = "\t", col_names = T)

      # parameters:  Reference Signature Set
      # all the option of Reference Signature Set
      ## only work if the profile included in singatures dataset
      if (profile_name %in% unique(signature_refsets$Profile)) {
        signature_refsets_input <- signature_refsets %>% filter(Profile == profile_name, Signature_set_name == args$signatureSet)
        sigref_data <- signature_refsets_input %>%
          select(Signature_name, MutationType, Contribution) %>%
          distinct() %>%
          pivot_wider(names_from = Signature_name, values_from = Contribution)

        ## heatmap between PCs and signatures
        sigpca_data <- res.pca$rotation %>%
          as.data.frame() %>%
          rownames_to_column(var = "MutationType")
        cos_sim_res4 <- cos_sim_df(sigpca_data, sigref_data)
        # put this heatmap on the web
        plot_cosine_heatmap_df(cos_sim_res4, cluster_rows = TRUE, plot_values = FALSE, output_plot = heatmap)
        # a link to download the cosine similarity bellow the plot
        # you could rename the file name if you need
        cos_sim_res4 %>% write_delim(heatmapData, delim = "\t", col_names = T)
      }

      return(
        list(
          pca1 = pca1,
          pca2 = pca2,
          pca3 = pca3,
          heatmap = heatmap,
          pca2Data = pca2Data,
          pca3Data = pca3Data,
          heatmapData = heatmapData
        )
      )
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

msigportal.pcaPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)
  print(config)
  signature_refsets <- load_signature_refsets(config, args$study, args$experimentalStrategy)
  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  pca1 <- paste0(config$savePath, "pca1.svg")
  pca2 <- paste0(config$savePath, "pca2.svg")
  pca3 <- paste0(config$savePath, "pca3.svg")
  heatmap <- paste0(config$savePath, "heatmap.svg")
  pca2Data <- paste0(config$savePath, "pca2_data.txt")
  pca3Data <- paste0(config$savePath, "pca3_data.txt")
  heatmapData <- paste0(config$savePath, "heatmap_data.txt")


  profile_name <- if_else(args$profileType == "SBS", "SBS96", if_else(args$profileType == "DBS", "DBS78", if_else(args$profileType == "ID", "ID83", NA_character_)))
  matrix_size <- if_else(args$profileType == "SBS", "96", if_else(args$profileType == "DBS", "78", if_else(args$profileType == "ID", "83", NA_character_)))

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data

  data_input <- seqmatrix_refdata_public %>%
    filter(Profile == profile_name) %>%
    select(MutationType, Sample, Mutations) %>%
    pivot_wider(id_cols = MutationType, names_from = Sample, values_from = Mutations)
  data_input <- data_input %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  # PCA plot ----------------------------------------------------------------
  mdata_input <- as.matrix(data_input[, -1])
  rownames(mdata_input) <- data_input$MutationType

  tryCatch(
    {
      res.pca <- prcomp(t(mdata_input), scale = FALSE, center = FALSE)

      # xleng <- dim(res.pca$x)[2] * 0.25 + 1
      # xleng <- if_else(xleng > 4, 4, xleng)
      # yleng <- 4
      pcap1 <- fviz_eig(res.pca, ncp = 10, main = "", addlabels = T, ylab = "Percentage of variation explained") + theme(text = element_text(size = 15))

      # ggsave(filename = pca1, plot = pcap1, width = xleng, height = yleng)
      ggsave(filename = pca1, plot = pcap1)

      if ((dim(data_input)[2] - 1) > 35) {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), geom = "point", col.ind = "contrib", gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"), repel = TRUE)
      } else {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), col.ind = "contrib", gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"), repel = TRUE)
      }
      ggsave(filename = pca2, plot = pcap2, width = 10, height = 7)

      ## a link to download pca data1
      res.pca$x %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca2Data, delim = "\t", col_names = T)

      pcap3 <- fviz_pca_var(res.pca,
        axes = c(1, 2),
        col.var = "contrib", # Color by contributions to the PC
        gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
        repel = FALSE # Avoid text overlapping
      )
      ggsave(filename = pca3, plot = pcap3, width = 10, height = 7)


      # a link to download pca data2
      res.pca$rotation %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca3Data, delim = "\t", col_names = T)

      # parameters:  Reference Signature Set
      # all the option of Reference Signature Set
      ## only work if the profile included in singatures dataset
      if (profile_name %in% unique(signature_refsets$Profile)) {
        signature_refsets_input <- signature_refsets %>% filter(Profile == profile_name, Signature_set_name == args$signatureSet)
        assert_signature_set(signature_refsets_input, args$signatureSet, profile_name, args$study)
        sigref_data <- signature_refsets_input %>%
          select(Signature_name, MutationType, Contribution) %>%
          distinct() %>%
          pivot_wider(names_from = Signature_name, values_from = Contribution)

        ## heatmap between PCs and signatures
        sigpca_data <- res.pca$rotation %>%
          as.data.frame() %>%
          rownames_to_column(var = "MutationType")

        cos_sim_res4 <- cos_sim_df(sigpca_data, sigref_data)
        # put this heatmap on the web
        plot_cosine_heatmap_df(cos_sim_res4, cluster_rows = TRUE, plot_values = FALSE, output_plot = heatmap)
        # a link to download the cosine similarity bellow the plot
        # you could rename the file name if you need
        cos_sim_res4 %>% write_delim(heatmapData, delim = "\t", col_names = T)
      }

      return(list(
        pca1 = pca1,
        pca2 = pca2,
        pca3 = pca3,
        heatmap = heatmap,
        pca2Data = pca2Data,
        pca3Data = pca3Data,
        heatmapData = heatmapData
      ))
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

#  section 2 PCA together with public data --------------------------------
msigportal.pcaWithPublic <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  setwd(config$wd)

  s3load(paste0(config$prefix, "Signature/signature_refsets.RData"), config$bucket)
  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  pca1 <- paste0(config$savePath, "pca1_with_public.svg")
  pca2 <- paste0(config$savePath, "pca2_with_public.svg")
  pca3 <- paste0(config$savePath, "pca3_with_public.svg")
  pca2Data <- paste0(config$savePath, "pca2_data_with_public.txt")
  pca3Data <- paste0(config$savePath, "pca3_data_with_public.txt")


  data_input1 <- read_delim(args$matrixFile, delim = "\t")
  data_input1 <- data_input1 %>% select_if(~ !is.numeric(.) || sum(.) > 0)

  ## seqmatrix data from public data
  result <- load_public_seqmatrix_data(args$study, args$cancerType, NULL, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  publicData <- result$data

  data_input2 <- publicData %>%
    filter(Profile == args$profileName) %>%
    select(Sample, MutationType, Mutations) %>%
    pivot_wider(names_from = Sample, values_from = Mutations)

  data_input <- data_input1 %>% left_join(data_input2)

  indcolors <- c(rep("Input", length(colnames(data_input1)[-1])), rep(args$cancerType, length(colnames(data_input2)[-1])))
  names(indcolors) <- c(colnames(data_input1)[-1], colnames(data_input2)[-1])

  # PCA plot ----------------------------------------------------------------
  mdata_input <- as.matrix(data_input[, -1])
  rownames(mdata_input) <- data_input$MutationType

  tryCatch(
    {
      res.pca <- prcomp(t(mdata_input), scale = FALSE, center = FALSE)
      xleng <- dim(res.pca$x)[2] * 0.25 + 1
      xleng <- if_else(xleng > 4, 4, xleng)
      yleng <- 4
      pcap1 <- fviz_eig(res.pca, ncp = 10, main = "", addlabels = T)
      ggsave(filename = pca1, plot = pcap1, width = xleng, height = yleng)


      if ((dim(data_input)[2] - 1) > 35) {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), geom = "point", col.ind = indcolors, repel = TRUE) + scale_color_brewer(palette = "Set1")
      } else {
        pcap2 <- fviz_pca_ind(res.pca, axes = c(1, 2), col.ind = indcolors, repel = TRUE) + scale_color_brewer(palette = "Set1")
      }
      ggsave(filename = pca2, plot = pcap2, width = 10, height = 7)

      ## a link to download pca data1
      res.pca$x %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca2Data, delim = "\t", col_names = T)

      pcap3 <- fviz_pca_var(res.pca,
        axes = c(1, 2),
        col.var = "contrib", # Color by contributions to the PC
        gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
        repel = FALSE # Avoid text overlapping
      )
      ggsave(filename = pca3, plot = pcap3, width = 10, height = 7)

      # a link to download pca data2
      res.pca$rotation %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        write_delim(pca3Data, delim = "\t", col_names = T)


      return(
        output = list(
          pca1 = pca1,
          pca2 = pca2,
          pca3 = pca3,
          pca2Data = pca2Data,
          pca3Data = pca3Data
        )
      )
    },
    error = function(e) {
      return(list(error = e$message))
    }
  )
}

# Kataegis Identificaiton -----------------------------------------------------------
# parameters for this function: Sample Name, Highlight Kataegis Mutations, Minimum Number of Mutations, Maximum Distance, Chromosome
# Sample Name: same as other module
# Highlight Kataegis Mutations: logical, default FALSE
# Minimum Number of Mutations: default 5
# Maximum Distance: 1000
# Chromosome: default null; can choose from chr1:chr22, chrX and chrY
# kataegis <- function(args, config) {
#   source("services/R/Sigvisualfunc.R")
#   setwd(config$wd)

#   kataegis <- paste0(config$savePath, "kataegis.svg")
#   kataegisData <- ""
#   kataegisJSON <- ""

#   mutationPath <- paste0(config$savePath, "../")
#   mutationFile <- list.files(mutationPath, pattern = "_mSigPortal_SNV")
#   mutation_file <- paste0(mutationPath, mutationFile)

#   chromosome <- args$chromosome
#   if (chromosome == "None") chromosome <- NULL
#   tryCatch(
#     {
#       if (file.exists(mutation_file)) {
#         mutation_data <- read_delim(file = mutation_file, delim = "\t", col_names = FALSE)
#         colnames(mutation_data) <- c("project", "sample", "type", "genome_build", "mutation_type", "chr", "pos", "end", "ref", "alt", "source")

#         genome_build <- mutation_data$genome_build[1]
#         mutdata <- mutation_data %>%
#           filter(sample == args$sample) %>%
#           dplyr::select(chr, pos, ref, alt)
#         kataegis_result <- kataegis_rainfall_plot(mutdata,
#           sample_name = args$sample, genome_build = genome_build,
#           reference_data_folder = paste0(config$localData, "/Others"), chromsome = chromosome, kataegis_highligh = args$highlight,
#           min.mut = args$min, max.dis = args$max, filename = kataegis
#         )

#         if (is.data.frame(kataegis_result)) {
#           kataegisData <- paste0(config$savePath, "kataegisData.txt")
#           kataegisJSON <- toJSON(kataegis_result, auto_unbox = TRUE)
#           kataegis_result %>% write_delim(kataegisData, delim = "\t", col_names = T)
#         }
#       } else {
#         stop("Mutation File Unavailable")
#       }

#       return(list(plotPath = kataegis, txtPath = kataegisData, data = kataegisJSON))
#     },
#     error = function(e) {
#       return(list(error = e$message))
#     }
#   )
# }

msigportal.downloadPublicData <- function(args, config) {
  source("services/R/Sigvisualfunc.R")
  s3load(paste0(config$prefix, "Seqmatrix/seqmatrix_refdata_subset_files.RData"), config$bucket)

  result <- load_public_seqmatrix_data(args$study, args$cancerType, args$experimentalStrategy, config, seqmatrix_refdata_subset_files)
  if (!is.null(result$error)) {
    return(result)
  }
  seqmatrix_refdata_public <- result$data

  # delcare variables for download fn
  study <<- args$study
  cancer_type <<- args$cancerType

  seqmatrix_public_download(seqmatrix_refdata_public, config$savePath)
}

msigportal.getHierarchy <- function(args, config) {
  library(TreeAndLeaf)
  library(igraph)
  library(networkD3)

  data(USArrests)
  hc <- hclust(dist(USArrests), "ave")

  return(list(data = as.radialNetwork(hc, "root")))
}

msigportal.getTL <- function(args, config) {
  library(TreeAndLeaf)
  library(igraph)
  library(networkD3)

  data(USArrests)

  hc <- hclust(dist(USArrests), "ave")

  tal <- treeAndLeaf(hc)


  # convert to d3
  wc <- cluster_walktrap(tal)
  members <- membership(wc)
  # Convert to object suitable for networkD3
  d3 <- igraph_to_networkD3(tal, group = members)

  return(list(data = d3))
}

# Given seqmatrix and exposure data for a study, returns a hierarchical graph of nodes
# clustered by similarity, with leaf nodes representing samples.
# Additional properties for each leaf node include:
# - sample name
# - cosine similarity
# - dominant mutation
# - dominant signature
# - cancer type
msigportal.getTreeLeaf <- function(args, config) {
  library(TreeAndLeaf)
  library(igraph)
  library(networkD3)

  source("services/R/Sigvisualfunc.R")

  data <- tree_leaf_public_data(args$seqmatrixData, args$exposureData)
  hc <- hclust(dist(na.omit(unlist(data$matrix))), "ward.D")

  return(list(hierarchy = as.radialNetwork(hc), attributes = data$attributes))
}

# Returns the per-sample SBS96 ratio matrix and leaf attributes for public data
tree_leaf_public_data <- function(seqmatrix_refdata, exposure_refdata) {
  seqmatrix_refdata_ratio <- seqmatrix_refdata %>%
    group_by(sample, profileMatrix) %>%
    mutate(mutations = mutations / sum(mutations)) %>%
    ungroup()

  exposure_refdata_ratio <- exposure_refdata %>%
    filter(exposure > 0) %>%
    select(sample, cancer, signatureName, exposure) %>%
    group_by(sample) %>%
    mutate(exposure = exposure / sum(exposure)) %>%
    pivot_wider(names_from = signatureName, values_from = exposure) %>%
    ungroup()

  # determine dominant signature
  dsigdata <- exposure_refdata_ratio %>%
    select(-cancer) %>%
    pivot_longer(cols = -sample) %>%
    group_by(sample) %>%
    arrange(desc(value)) %>%
    slice(1) %>%
    ungroup() %>%
    rename(Dsig = name, Dvalue = value)

  # determine dominant mutation
  dmdata <- seqmatrix_refdata %>%
    # filter(Profile == "SBS96") %>%
    mutate(type = str_sub(mutationType, 3, 5)) %>%
    group_by(sample, type) %>%
    summarise(value = sum(mutations)) %>%
    mutate(value = value / (sum(value))) %>%
    arrange(desc(value)) %>%
    slice(1) %>%
    ungroup() %>%
    rename(Dmut = type, Dmvalue = value)

  # select mutation data
  mdata <- seqmatrix_refdata_ratio %>%
    select(mutationType, mutations, sample) %>%
    pivot_wider(names_from = mutationType, values_from = mutations)

  mdata0 <- as.matrix(mdata[, -1])
  rownames(mdata0) <- mdata$sample

  mdatax <- mdata %>%
    select(sample) %>%
    left_join(exposure_refdata_ratio) %>%
    left_join(dsigdata) %>%
    left_join(dmdata) %>%
    left_join(
      seqmatrix_refdata %>%
        group_by(sample) %>%
        summarise(mutations = sum(mutations)) %>%
        ungroup()
    ) %>%
    rename(Cancer_Type = cancer, Sample = sample, Mutations = mutations) %>%
    select(Sample, Cancer_Type, Dsig, Dmut, Mutations)

  list(matrix = mdata0, attributes = mdatax)
}

# Seqmatrix-only tree/leaf for user-uploaded data (no exposure/signature activities).
# Leaf attributes: Sample (leaf key), SampleName, Filter, Dmut (dominant mutation), Mutations.
msigportal.getTreeLeafUser <- function(args, config) {
  library(TreeAndLeaf)
  library(igraph)
  library(networkD3)

  source("services/R/Sigvisualfunc.R")

  data <- tree_leaf_user_data(args$seqmatrixData)
  hc <- hclust(dist(data$matrix), "ward.D")

  return(list(hierarchy = as.radialNetwork(hc), attributes = data$attributes))
}

# Clusters user leaves together with public samples; user leaf keys are prefixed with "User@"
msigportal.getTreeLeafCombined <- function(args, config) {
  library(TreeAndLeaf)
  library(igraph)
  library(networkD3)

  source("services/R/Sigvisualfunc.R")

  public <- tree_leaf_public_data(args$seqmatrixData, args$exposureData)
  user <- tree_leaf_user_data(args$userSeqmatrixData)

  user$attributes$Sample <- paste0("User@", user$attributes$Sample)
  rownames(user$matrix) <- paste0("User@", rownames(user$matrix))

  mutationTypes <- intersect(colnames(public$matrix), colnames(user$matrix))
  combined <- rbind(
    na.omit(public$matrix[, mutationTypes, drop = FALSE]),
    user$matrix[, mutationTypes, drop = FALSE]
  )
  attributes <- bind_rows(
    public$attributes %>% mutate(Source = "Public"),
    user$attributes %>% mutate(Source = "User")
  )

  hc <- hclust(dist(combined), "ward.D")

  return(list(hierarchy = as.radialNetwork(hc), attributes = attributes))
}

# Returns the per-leaf SBS96 ratio matrix and leaf attributes for user data
tree_leaf_user_data <- function(seqmatrix_refdata) {
  if (is.null(seqmatrix_refdata) || nrow(seqmatrix_refdata) == 0) {
    stop("No seqmatrix data provided")
  }

  if (!"filter" %in% names(seqmatrix_refdata)) {
    seqmatrix_refdata$filter <- ""
  }
  seqmatrix_refdata <- seqmatrix_refdata %>%
    mutate(
      filter = ifelse(is.na(filter), "", filter),
      leafKey = ifelse(filter == "", sample, paste(sample, filter, sep = "@"))
    )

  # drop leaves with no mutations to avoid divide-by-zero (NaN) when computing ratios
  nonzero_leaves <- seqmatrix_refdata %>%
    group_by(leafKey) %>%
    summarise(total = sum(mutations), .groups = "drop") %>%
    filter(total > 0)
  seqmatrix_refdata <- semi_join(seqmatrix_refdata, nonzero_leaves, by = "leafKey")

  if (nrow(nonzero_leaves) < 2) {
    stop("Too few samples with mutations for the Tree and Leaf plot")
  }

  seqmatrix_refdata_ratio <- seqmatrix_refdata %>%
    group_by(leafKey, profileMatrix) %>%
    mutate(mutations = mutations / sum(mutations)) %>%
    ungroup()

  # determine dominant mutation per leaf (SBS96: A[C>A]A -> C>A)
  dmdata <- seqmatrix_refdata %>%
    mutate(type = str_sub(mutationType, 3, 5)) %>%
    group_by(leafKey, type) %>%
    summarise(value = sum(mutations), .groups = "drop_last") %>%
    mutate(value = value / (sum(value))) %>%
    arrange(desc(value)) %>%
    slice(1) %>%
    ungroup() %>%
    rename(Dmut = type, Dmvalue = value)

  mdata <- seqmatrix_refdata_ratio %>%
    select(mutationType, mutations, leafKey) %>%
    pivot_wider(names_from = mutationType, values_from = mutations, values_fn = sum, values_fill = 0)

  mdata0 <- as.matrix(mdata[, -1])
  rownames(mdata0) <- mdata$leafKey
  mdata0[!is.finite(mdata0)] <- 0

  mdatax <- mdata %>%
    select(leafKey) %>%
    left_join(distinct(seqmatrix_refdata, leafKey, sample, filter), by = "leafKey") %>%
    left_join(dmdata, by = "leafKey") %>%
    left_join(
      seqmatrix_refdata %>%
        group_by(leafKey) %>%
        summarise(mutations = sum(mutations), .groups = "drop") %>%
        ungroup(),
      by <- "leafKey"
    ) %>%
    mutate(Cancer_Type = "Input") %>%
    rename(Sample = leafKey, SampleName = sample, Filter = filter, Mutations = mutations) %>%
    select(Sample, SampleName, Filter, Cancer_Type, Dmut, Mutations)

  list(matrix = mdata0, attributes = mdatax)
}
