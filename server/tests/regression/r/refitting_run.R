#!/usr/bin/env Rscript
# Separate service preflight: real SATS/source loading, input validation, and
# small end-to-end fits on public GENIE example fixtures (fixtures/refitting).
argv <- commandArgs(TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
fixtures <- normalizePath(file.path(dirname(script_file), "fixtures", "refitting"), mustWork = TRUE)
option <- function(key, default = NULL) {
  i <- match(key, argv)
  if (is.na(i)) return(default)
  if (i == length(argv)) stop("Missing value for ", key)
  argv[[i + 1L]]
}
root <- normalizePath(option("--server", "/refitting-service"), mustWork = TRUE)
output <- normalizePath(option("--output", "/tmp/msigportal-refitting-regression"), mustWork = FALSE)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
setwd(root)
if (!is.null(option("--baseline"))) stop("Refitting preflight has no numerical baseline; SATS activity estimates use random starts")
cases <- list(source = list(target = "refitting.R", scope = "deployment-load"))
for (fn in c("run_sbs_refitting", "run_dbs_refitting")) {
  cases[[paste0(fn, ".missing-files")]] <- list(target = fn, scope = "validation", pattern = "Missing user files", genome = "hg19")
  cases[[paste0(fn, ".invalid-genome")]] <- list(target = fn, scope = "validation", pattern = "arg.*should be one of", genome = "invalid")
}
# A single MAF sample makes SATS::GenerateLMatrix build L from one panel column (crashed in SATS < 1.0.10).
cases[["run_sbs_refitting.single-sample"]] <- list(target = "run_sbs_refitting", scope = "fitting",
  maf = "sbs_maf_one_sample.txt", clinical = "sbs_clinical.txt", samples = "GENIE-DFCI-109295-436549")
cases[["run_dbs_refitting.single-sample"]] <- list(target = "run_dbs_refitting", scope = "fitting",
  maf = "dbs_maf_one_sample.txt", clinical = "dbs_clinical.txt", samples = "GENIE-DFCI-000735-437254")
cases[["run_sbs_refitting.unmapped-cancer-type-skipped"]] <- list(target = "run_sbs_refitting", scope = "fitting",
  maf = "sbs_maf_two_samples.txt", clinical = "sbs_clinical_partial_unmapped.txt", samples = "GENIE-DFCI-109295-436549")
cases[["run_sbs_refitting.all-unmapped-cancer-types"]] <- list(target = "run_sbs_refitting", scope = "fitting",
  maf = "sbs_maf_one_sample.txt", clinical = "sbs_clinical_all_unmapped.txt", pattern = "No samples could be refitted")
cases[["run_dbs_refitting.all-unmapped-cancer-types"]] <- list(target = "run_dbs_refitting", scope = "fitting",
  maf = "dbs_maf_one_sample.txt", clinical = "dbs_clinical_all_unmapped.txt", pattern = "No samples could be refitted")
selected <- names(cases)
if (!is.null(option("--case"))) selected <- selected[grepl(option("--case"), selected)]
if (!length(selected)) stop("No refitting cases selected")
if ("--list" %in% argv) { writeLines(selected); quit(status = 0L) }
writeLines(capture.output(sessionInfo()), file.path(output, "session-info.txt"))
write.csv(as.data.frame(installed.packages()[, c("Package", "Version", "Built")]), file.path(output, "packages.csv"), row.names = FALSE)
write.csv(data.frame(file = "refitting.R", md5 = unname(tools::md5sum("refitting.R"))), file.path(output, "sources.csv"), row.names = FALSE)
app <- new.env(parent = globalenv())
load_error <- NULL
tryCatch(source("refitting.R", local = app), error = function(e) load_error <<- conditionMessage(e))
results <- lapply(selected, function(name) {
  spec <- cases[[name]]
  log <- file.path(output, paste0(name, ".log"))
  message <- ""
  status <- "PASS"
  tryCatch({
    if (!is.null(load_error)) stop(load_error)
    if (name == "source") {
      stopifnot(is.function(app$run_sbs_refitting), is.function(app$run_dbs_refitting))
    } else if (spec$scope == "fitting") {
      case_output <- file.path(output, name)
      dir.create(case_output, showWarnings = FALSE)
      caught <- NULL
      result <- NULL
      text <- capture.output(result <- withCallingHandlers(
        tryCatch(do.call(get(spec$target, app), list(maf_file = file.path(fixtures, spec$maf),
          genomic_file = file.path(fixtures, "genomic_dfci_oncopanel3.txt"),
          clinical_file = file.path(fixtures, spec$clinical), output_dir = case_output,
          common_files_dir = file.path(fixtures, "reference"), genome = "hg19")),
          error = function(e) { caught <<- e; NULL }),
        warning = function(w) { cat("WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }))
      writeLines(text, log)
      if (!is.null(spec$pattern)) {
        if (!inherits(caught, "error") || !grepl(spec$pattern, conditionMessage(caught))) stop("Expected error was not raised")
      } else {
        if (!is.null(caught)) stop(conditionMessage(caught))
        fitted <- sort(unique(result$H_Burden$SAMPLE_ID))
        if (!identical(fitted, sort(spec$samples))) stop("Fitted samples ", paste(fitted, collapse = ","), " != expected ", paste(spec$samples, collapse = ","))
        if (!file.exists(file.path(case_output, "H_Burden_est.csv"))) stop("H_Burden_est.csv was not written")
      }
    } else {
      missing <- file.path(output, "intentionally-missing-input")
      caught <- NULL
      text <- capture.output(tryCatch(do.call(get(spec$target, app), list(maf_file = missing,
        genomic_file = missing, clinical_file = missing, output_dir = output,
        common_files_dir = output, genome = spec$genome)), error = function(e) caught <<- e))
      writeLines(text, log)
      if (!inherits(caught, "error") || !grepl(spec$pattern, conditionMessage(caught))) stop("Expected validation error was not raised")
    }
  }, error = function(e) { status <<- "FAIL"; message <<- conditionMessage(e) })
  cat(name, status, message, "\n")
  data.frame(case = name, target = spec$target, scope = spec$scope, status = status, message = message)
})
summary <- do.call(rbind, results)
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
cat(sum(summary$status == "PASS"), "passed,", sum(summary$status == "FAIL"), "failed\n")
quit(status = as.integer(any(summary$status == "FAIL")))
