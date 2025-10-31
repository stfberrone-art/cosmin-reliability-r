# reliability_meta_analysis.R
# COSMIN-style meta-analysis for RELIABILITY (ICC, Pearson, Spearman, Kappa)
# - Reads the "Reliability" sheet from the Excel template
# - Runs separate random-effects meta-analyses by coefficient type
# - Uses Fisher's z for correlations and back-transforms pooled estimates to r
# - Produces labeled forest plots with study slab = author_year
#
# Usage:
# 1) Copy this code into a new R script in RStudio (e.g., reliability_meta_analysis.R)
# 2) Run the script. It will load your Excel automatically.

ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

ensure_pkg("readxl")
ensure_pkg("metafor")

library(readxl)
library(metafor)

# --- Load your Excel file ---------------------------------------------------
xlsx_path <- "C:/Users/39349/Downloads/reliability_template_v2.xlsx"
message("Reading Excel file: ", xlsx_path)

dat <- readxl::read_xlsx(xlsx_path, sheet = "Reliability", skip = 1)

# --- Normalize column names --------------------------------------------------
# Expected headers (case-insensitive):
#   author_year | type (ICC, Pearson, Spearman, Kappa) | value | variance | n
cn <- tolower(names(dat))
cn <- gsub("\\s*\\(.*\\)", "", cn)  # remove text in parentheses from headers
cn <- gsub("[^a-z0-9]+", "_", cn)   # non-alphanum -> underscore
names(dat) <- cn

required <- c("author_year","type","value","variance","n")
missing <- setdiff(c("author_year","type","value"), names(dat))
if (length(missing) > 0) {
  stop("Missing required columns: ", paste(missing, collapse = ", "),
       "\nThe template expects at least: author_year, type, value; plus variance and n.")
}

# --- Coercions & basic cleaning ---------------------------------------------
# Drop fully empty rows across the key columns
key_cols <- intersect(required, names(dat))
dat <- dat[apply(dat[, key_cols, drop=FALSE], 1, function(r) !all(is.na(r))), , drop=FALSE]

dat$author_year <- as.character(dat$author_year)
dat$type        <- tolower(trimws(as.character(dat$type)))
dat$value       <- suppressWarnings(as.numeric(dat$value))
# 'variance' and 'n' may be NA depending on type
if ("variance" %in% names(dat)) dat$variance <- suppressWarnings(as.numeric(dat$variance)) else dat$variance <- NA_real_
if ("n" %in% names(dat)) dat$n <- suppressWarnings(as.numeric(dat$n)) else dat$n <- NA_real_

# Validate 'type' values
allowed_types <- c("icc","pearson","spearman","kappa")
bad_types <- unique(dat$type[!is.na(dat$type) & !(dat$type %in% allowed_types)])
if (length(bad_types) > 0) {
  stop("Invalid 'type' values found: ", paste(bad_types, collapse = ", "),
       "\nAllowed values are: ICC, Pearson, Spearman, Kappa (not case-sensitive).")
}

# --- Helper: build yi/vi for metafor by type --------------------------------
build_effects <- function(d, type) {
  d <- d[d$type == type, , drop=FALSE]
  if (nrow(d) == 0) return(NULL)
  
  if (type %in% c("pearson","spearman")) {
    # Fisher's z transform; variance = 1/(n-3)
    if (any(is.na(d$n) | d$n < 4)) {
      stop("For Pearson/Spearman, 'n' must be provided and >= 4 for all included studies.")
    }
    yi <- atanh(d$value)
    vi <- 1/(d$n - 3)
    list(df = d, yi = yi, vi = vi, is_cor = TRUE)
  } else if (type %in% c("icc","kappa")) {
    # Meta-analyze the coefficient directly using reported variance
    if (any(is.na(d$variance))) {
      stop("For ICC/Kappa, 'variance' is required for all included studies.\n",
           "If the variance is not reported by the study, please compute it or exclude that study.")
    }
    yi <- d$value
    vi <- d$variance
    list(df = d, yi = yi, vi = vi, is_cor = FALSE)
  } else {
    stop("Unsupported type: ", type)
  }
}

# --- Runner: meta-analysis per type -----------------------------------------
run_meta_for_type <- function(d, type) {
  eff <- build_effects(d, type)
  if (is.null(eff)) return(invisible(NULL))
  
  df  <- eff$df
  yi  <- eff$yi
  vi  <- eff$vi
  is_cor <- eff$is_cor
  
  if (nrow(df) < 2) {
    message("\n[", toupper(type), "] Only one study available. A pooled random-effects model cannot be fitted.")
    est <- yi[1]
    se  <- sqrt(vi[1])
    if (is_cor) {
      est_r <- tanh(est)
      cat(" Single-study estimate (r) =", round(est_r, 3),
          " 95% CI:", paste0("[" ,
                             round(tanh(est - 1.96*se), 3), ", ",
                             round(tanh(est + 1.96*se), 3), "]"), "\n")
    } else {
      cat(" Single-study estimate =", round(est, 3),
          " 95% CI:", paste0("[" ,
                             round(est - 1.96*se, 3), ", ",
                             round(est + 1.96*se, 3), "]"), "\n")
    }
    return(invisible(NULL))
  }
  
  # Random-effects model (REML)
  res <- metafor::rma(yi = yi, vi = vi, method = "REML")
  
  cat("\n============================\n")
  cat(" Meta-analysis results for", toupper(type), "\n")
  cat("============================\n")
  print(summary(res))
  
  # Back-transform pooled estimate for correlations
  if (is_cor) {
    pooled_r <- tanh(res$b[1,1])
    cat("\nPooled correlation (r) =", round(pooled_r, 3), "\n")
  }
  
  # Forest plot
  slab_labels <- if ("author_year" %in% names(df)) df$author_year else NULL
  if (is_cor) {
    metafor::forest(res,
                    slab = slab_labels,
                    transf = tanh,
                    refline = 0,
                    xlab = "Correlation (r)",
                    main = paste("Reliability Meta-analysis -", toupper(type)))
  } else {
    metafor::forest(res,
                    slab = slab_labels,
                    refline = 0,
                    xlab = toupper(type),
                    main = paste("Reliability Meta-analysis -", toupper(type)))
  }
  
  invisible(res)
}

# --- Run the analyses found in the file -------------------------------------
types_present <- intersect(allowed_types, unique(dat$type))
if (length(types_present) == 0) stop("No valid 'type' values found in the 'Reliability' sheet.")

for (tp in types_present) {
  run_meta_for_type(dat, tp)
}

cat("\nDone. Separate analyses (and forest plots) were produced for each coefficient type present.\n")
