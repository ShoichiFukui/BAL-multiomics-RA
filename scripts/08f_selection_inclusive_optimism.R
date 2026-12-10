# 08f_selection_inclusive_optimism.R -- optimism-corrected AUC of the BAL Th17.1 proportion for infection (RA, n = 24) with the
#   selection of the marker repeated within the resampling (Results; methods in the Supplementary Methods). In each of 2,000 bootstrap
#   resamples the marker with the highest AUC among the 114 panel markers (either direction) is selected; the optimism is the AUC of
#   that marker in the resample minus the AUC of the same marker, in the direction chosen in the resample, in the original data
#   (Harrell). Corrected AUC = apparent AUC of the BAL Th17.1 proportion (0.870) - mean optimism.
# Produces (in <ART_TABLES>/n31/sensitivity/): AUC_selection_inclusive_optimism.csv.
# Inputs: results/tables/master_data_with_CT_all.csv, planA_data_RA24.csv, results/RA_ILD_Workspace.RData (microbiome diversity).
#   The 114-marker panel is built as in 06_common_panel_screens.R.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd()); setwd(PROJECT_ROOT)
source("scripts/00_cohort_config.R")
R0 <- file.path(ART_TABLES, "n31"); OD <- file.path(R0, "sensitivity"); dir.create(OD, recursive = TRUE, showWarnings = FALSE)
num <- function(x) suppressWarnings(as.numeric(x))

# ---- 114-marker panel (code of 06_common_panel_screens.R) ----------------------------------------------------------------
ra <- read.csv(file.path(R0, "planA/planA_data_RA24.csv")); ms <- read.csv("results/tables/master_data_with_CT_all.csv", check.names = FALSE); ms <- ms[match(ra$Sample_ID, ms$Sample_ID), ]
ms <- check_english_columns(ms)
DROP <- c("BALF_Neutrophil_CD66bpos_CD16pos", "PB_Neutrophil_CD66bpos_CD16pos")
M <- list(); C <- c(); add <- function(n, v, k) { if (n %in% DROP) return(invisible()); v <- num(v); if (sum(is.finite(v)) >= 12 && length(unique(v[is.finite(v)])) > 1) { M[[n]] <<- v; C[n] <<- k } }
for (c0 in grep("^Serum_", names(ms), value = TRUE)) add(c0, ms[[c0]], "Serum cytokine")
for (c0 in grep("^BALF_(?!.*(Th|Treg|CCR6|CD25|CD86|CD66b|Percent))", names(ms), perl = TRUE, value = TRUE)) add(c0, ms[[c0]], "BAL cytokine")
for (c0 in c("BALF_Macrophage_Percent", "BALF_Lymphocyte_Percent", "BALF_Neutrophil_Percent", "BALF_Eosinophil_Percent")) add(c0, ms[[c0]], "BAL differential count")
for (c0 in grep("^BALF_.*(Th|Treg|CD86|CD66b|CD14)", names(ms), value = TRUE)) add(c0, ms[[c0]], "BAL FCM")
for (c0 in c("CD3", "CD4", "CD8", "CD22", "CD16", "CD56", "CD4_CD8_Ratio")) add(paste0("BAL_", c0), ms[[c0]], "BAL lymphocyte subsets (clinical)")
for (c0 in grep("^PB_", names(ms), value = TRUE)) add(c0, ms[[c0]], "PB FCM")
cd4 <- num(ms[["BAL_lymphocytes_per_mL"]]) * num(ms$CD4) / 100   # BAL CD4+ T cells per mL
for (s in c("Th17.1", "Th17", "Th1", "Th2", "Treg")) add(paste0("BAL_", s, "_count"), cd4 * num(ms[[grep(paste0("^BALF_", gsub(".", "\\.", s, fixed = TRUE), "_"), names(ms), value = TRUE)[1]]]) / 100, "BAL CD4+ subset count")
e <- new.env(); load("results/RA_ILD_Workspace.RData", envir = e); dv <- e$microbiome_results$alpha_diversity
for (x in c("Shannon", "Simpson")) add(paste0("Microbiome_", x), dv[[x]][match(ra$Sample_ID, dv$Sample_ID)], "Microbiome diversity")
stopifnot(length(M) == 114)
X <- do.call(cbind, M); y <- ra$respiratory_infection; stopifnot(sum(y) == 6, length(y) == 24); TH <- "BALF_Th17.1_CCR6pos_CXCR3pos"

# ---- AUC of every marker (probability that a patient with infection has the higher value; ties 0.5; missing values dropped) ----
auc1 <- function(x, y) { ok <- is.finite(x); x <- x[ok]; y <- y[ok]; n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0 || length(unique(x)) < 2) return(NA_real_); (sum(rank(x)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
aucs <- function(X, y) apply(X, 2, auc1, y = y)
a0 <- aucs(X, y); d0 <- pmax(a0, 1 - a0)   # direction-free AUC (>= 0.5), as in Supplementary Data 3
apparent <- d0[[TH]]; stopifnot(names(which.max(d0)) == TH, abs(apparent - 0.870) < 5e-4)   # value of the article

# ---- selection-inclusive optimism correction ------------------------------------------------------------------------------
B <- 2000
set.seed(42)
res <- t(replicate(B, {
  idx <- sample(seq_along(y), replace = TRUE)
  if (length(unique(y[idx])) < 2) return(c(NA, NA))   # resample without a patient with infection: AUC not defined
  ab <- aucs(X[idx, , drop = FALSE], y[idx]); db <- pmax(ab, 1 - ab)
  j <- which(db == max(db, na.rm = TRUE)); if (length(j) > 1) j <- j[sample.int(length(j), 1)]
  ao <- if (ab[j] >= 0.5) a0[j] else 1 - a0[j]                 # same marker, direction chosen in the resample, original data
  c(db[j], ao) }))
res <- res[is.finite(res[, 1]), , drop = FALSE]
optimism <- mean(res[, 1] - res[, 2]); corrected <- apparent - optimism
out <- data.frame(Marker = "BAL Th17.1 proportion -> respiratory infection", Panel_markers = ncol(X), Resamples = B, Resamples_used = nrow(res),
                  AUC_apparent = round(apparent, 3), Optimism_selection_inclusive = round(optimism, 3), AUC_corrected = round(corrected, 3))
print(out, row.names = FALSE)
stopifnot(abs(corrected - 0.70) < 0.005)   # value of the article (0.70)
write.csv(out, file.path(OD, "AUC_selection_inclusive_optimism.csv"), row.names = FALSE)
sessionInfo()
