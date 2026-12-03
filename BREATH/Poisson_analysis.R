
rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(openxlsx)
  library(MASS)
  library(sandwich)
  library(lme4)
  library(tidyr)
})


#----- 0. Paths and constants ------
MASTER <- "../metadata_example/positive_patients.csv"   # analysis master table
WIW    <- "wiw.csv"           # 175 x 175 posterior-probability matrix (rows = infectees, columns = potential sources)
OUTDIR <- file.path("output", "Poisson_out")
STUDY_END <- as.Date("2022-12-31")   # end of follow-up (right truncation)
MIN_OBS   <- 0.05                    # lower bound of observation time (years), avoids log(0)

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(..., "\n", sep = "")

# ----    1. Recompute the single-source (deduplicated) outcome from wiw.csv ----
M <- read.delim(WIW, row.names = 1, check.names = FALSE)
M <- as.matrix(M[, colnames(M) %in% rownames(M), drop = FALSE])   # drop trailing empty columns
ids <- sub(":.*$", "", rownames(M))
rownames(M) <- ids; colnames(M) <- sub(":.*$", "", colnames(M))
say("Posterior-probability matrix: ", nrow(M), " x ", ncol(M), " (expected 175 x 175)")

attribute <- function(M, thr) {
  cnt <- setNames(numeric(nrow(M)), rownames(M))
  for (i in seq_len(nrow(M))) {
    v <- M[i, ]
    keep <- if (thr > 0) v > thr else v > 0
    if (!any(keep)) next
    cnt[colnames(M)[which.max(v)]] <- cnt[colnames(M)[which.max(v)]] + 1
  }
  cnt
}

ATTR <- data.frame(
  ID     = rownames(M),
  SC_pp5 = as.numeric(attribute(M, 0.5)),
  SC_pp3 = as.numeric(attribute(M, 0.3)),
  SC_pp0 = as.numeric(attribute(M, 0.0)),
  PPsum  = as.numeric(colSums(M)),        # expected number of secondary cases (no threshold)
  stringsAsFactors = FALSE
)

say("\n=== Outcome totals (recomputed, cross-checked against the data table) ===")
say(sprintf("  PP>0.5 : %3d secondary cases / %3d infectors", sum(ATTR$SC_pp5), sum(ATTR$SC_pp5 > 0)))
say(sprintf("  PP>0.3 : %3d secondary cases / %3d infectors", sum(ATTR$SC_pp3), sum(ATTR$SC_pp3 > 0)))
say(sprintf("  PP>0   : %3d secondary cases / %3d infectors", sum(ATTR$SC_pp0), sum(ATTR$SC_pp0 > 0)))
say(sprintf("  Sum PP : %.2f (expected secondary cases, no threshold)", sum(ATTR$PPsum)))

# ------------ 2. Read the analysis master table --------------------------------------------
md <- read.csv(MASTER, check.names = FALSE, stringsAsFactors = FALSE,
               colClasses = "character")

df <- data.frame(
  ID         = md[["strain_id"]],
  Date       = as.Date(md[["diagnosis_date"]]),
  types      = as.integer(md[["sym"]]),
  age        = as.numeric(md[["age"]]),
  gender     = as.integer(md[["gender"]]),
  lineage    = md[["lineage"]],
  dr1mdr2    = as.integer(md[["drug_resistance"]]),
  migrant    = as.integer(md[["migrant"]]),
  diabetes   = as.integer(md[["diabetes"]]),
  xpert      = as.integer(md[["xpert_grade"]]),
  size       = as.numeric(md[["cluster_size"]]),
  cluster_no = md[["cluster_id"]],
  stringsAsFactors = FALSE
)

# Clustered isolates only: this is the set for which transmission was inferred (n = 175)
df <- df[md[["sequenced"]] == "1" & !is.na(df$size) & df$size >= 2, ]

if (!"ID" %in% names(df)) names(df)[1] <- "ID"

df <- df %>%
  left_join(ATTR, by = "ID") %>%
  mutate(
    obs_years = pmax(as.numeric(STUDY_END - Date) / 365.25, MIN_OBS),  # observation time (years)
    trials    = size - 1,                                       # ceiling of allocatable links within a cluster, n-1
    types     = factor(types,    levels = c(1, 0), labels = c("sTB", "aTB")),  # reference = sTB
    gender    = factor(gender,   levels = c(0, 1), labels = c("Female", "Male")),
    lineage   = factor(ifelse(lineage == "2", "L2",
                       ifelse(lineage == "4", "L4", NA_character_)),
                       levels = c("L2", "L4")),
    dr        = factor(dr1mdr2,  levels = c(0, 1, 2), labels = c("Sensitive", "DR", "MDR")),
    dr2       = factor(ifelse(dr1mdr2 == 0, "Sensitive", "AnyResistant")),
    migrant   = factor(migrant,  levels = c(0, 1), labels = c("Local", "Migrant")),
    diabetes  = factor(diabetes, levels = c(2, 1, 0), labels = c("No", "Yes", "Unknown")),
    xpert     = factor(xpert,    levels = c(1, 2, 3, 4, 0),
                       labels = c("High", "Medium", "Low", "VeryLow", "Unknown")),
    year      = as.integer(format(Date, "%Y")),
    year_f    = factor(ifelse(year < 2020, 2020L, year), levels = c(2020, 2021, 2022))
  )

say("\nAnalysis set: ", nrow(df), " cases (sTB ", sum(df$types == "sTB"),
    " / aTB ", sum(df$types == "aTB"), ") | missing cluster size: ", sum(is.na(df$size)))

# Check the recomputed outcomes against the counts reported in the manuscript
published <- c(SC_pp5 = 96L, SC_pp3 = 104L, SC_pp0 = 139L)
for (k in names(published)) {
  say(sprintf("  %-8s recomputed %3d vs published %3d -> %s",
              k, sum(df[[k]]), published[[k]],
              if (sum(df[[k]]) == published[[k]]) "identical" else "differs"))
}

# Outcome variable names
OUT_PRIMARY <- "SC_pp5"   # primary analysis
OUT_SENS    <- "SC_pp3"   # sensitivity analysis
OUT_LINK    <- "SC_pp0"   # lower-bound sensitivity analysis
OUT_EXP     <- "PPsum"    # no threshold

# --------------- 3. Diagnostics: mean-variance, dispersion, within-cluster ceiling ------------------------------------
diag_tab <- lapply(c(OUT_PRIMARY, OUT_SENS, OUT_LINK, OUT_EXP), function(v) {
  x <- df[[v]]
  data.frame(
    outcome      = v,
    sum          = round(sum(x), 2),
    mean         = round(mean(x), 3),
    variance     = round(var(x), 3),
    var_over_mean= round(var(x) / mean(x), 3),
    zeros        = sum(x == 0),
    over_ceiling = if (v == OUT_EXP) NA_integer_ else sum(x > df$trials),
    pattern      = ifelse(var(x) / mean(x) > 1, "overdispersed", "underdispersed")
  )
}) %>% bind_rows()

m0   <- glm(as.formula(paste(OUT_PRIMARY, "~ types")), family = poisson, data = df)
disp <- sum(residuals(m0, type = "pearson")^2) / m0$df.residual

say("\n=== Outcome distribution diagnostics ===")
print(diag_tab, row.names = FALSE)
say(sprintf("Pearson dispersion of the simple Poisson model = %.3f (<1 = underdispersion)", disp))

# ---------------------------------- 4. Model grid -----------------------------------
base_cov <- "types + lineage + age + gender + dr"                     # original specification
cov_ext1 <- "types + lineage + age + gender + dr + year_f"            # + year of diagnosis
cov_ext2 <- "types + lineage + age + gender + dr2 + migrant + diabetes + xpert"  # + three confounders
cov_full <- "types + lineage + age + gender + dr2 + year_f + migrant + diabetes + xpert"

# Extract the aTB vs sTB effect uniformly
fit1 <- function(formula, family = poisson, data = df, label,
                 expo = "typesaTB", cluster = NULL) {
  is_nb <- is.character(family) && identical(family, "negbin")
  fit <- tryCatch(
    if (is_nb) suppressWarnings(glm.nb(formula, data = data, control = glm.control(maxit = 200)))
    else glm(formula, family = family, data = data),
    error = function(e) { message("  Model failed [", label, "]: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)

  if (!is.null(cluster)) {
    V <- vcovCL(fit, cluster = cluster, type = "HC0")
    b <- coef(fit); se <- sqrt(diag(V))
  } else {
    b <- coef(fit); se <- sqrt(diag(vcov(fit)))
  }
  if (!expo %in% names(b)) return(NULL)
  est <- b[[expo]]; s <- se[[expo]]
  data.frame(model = label,
             measure = "IRR",
             est = round(exp(est), 3),
             CI_low = round(exp(est - 1.96 * s), 3),
             CI_high = round(exp(est + 1.96 * s), 3),
             p = signif(2 * pnorm(-abs(est / s)), 3),
             n = nrow(fit$model),
             row.names = NULL)
}

res <- list()
add <- function(key, x) if (!is.null(x)) res[[key]] <<- x

# ---- 4.1 Main model family ----
add("M1", fit1(as.formula(paste(OUT_PRIMARY, "~", base_cov)), label = "M1 Poisson (primary)"))

add("M2", fit1(as.formula(paste(OUT_PRIMARY, "~", base_cov, "+ offset(log(obs_years))")),
               label = "M2 Poisson + offset (observation time)"))

add("M3", fit1(as.formula(paste(OUT_PRIMARY, "~", base_cov)), family = "negbin", label = "M3 Negative binomial"))

nb_chk <- suppressWarnings(tryCatch(
  glm.nb(as.formula(paste(OUT_PRIMARY, "~", base_cov)), data = df), error = function(e) NULL))
if (!is.null(nb_chk)) {
  say(sprintf("\nNegative binomial dispersion parameter theta = %.1f (tending to infinity means collapsing back to Poisson, the expected behaviour under underdispersion)",
              nb_chk$theta))
}

# Binomial: denominator = allocatable links within the cluster, n-1
df_bin <- df %>% mutate(fail = pmax(trials - .data[[OUT_PRIMARY]], 0))
add("M4", fit1(as.formula(paste("cbind(", OUT_PRIMARY, ", fail) ~", base_cov)),
               family = binomial(link = "logit"), data = df_bin, label = "M4 Binomial (denominator n-1)"))

add("M5", fit1(as.formula(paste(OUT_PRIMARY, "~", base_cov)),
               label = "M5 Poisson + cluster-robust SE", cluster = df$cluster_no))

# Cluster-level random intercept
m6 <- suppressWarnings(tryCatch(
  glmer(as.formula(paste(OUT_PRIMARY, "~", base_cov, "+ (1 | cluster_no)")),
        family = poisson, data = df),
  error = function(e) { message("  glmer did not converge: ", conditionMessage(e)); NULL }))
if (!is.null(m6)) {
  b <- fixef(m6); se <- sqrt(diag(as.matrix(vcov(m6))))
  add("M6", data.frame(model = "M6 Poisson + cluster random intercept",
                       measure = "IRR",
                       est = round(exp(b[["typesaTB"]]), 3),
                       CI_low = round(exp(b[["typesaTB"]] - 1.96 * se[["typesaTB"]]), 3),
                       CI_high = round(exp(b[["typesaTB"]] + 1.96 * se[["typesaTB"]]), 3),
                       p = signif(2 * pnorm(-abs(b[["typesaTB"]] / se[["typesaTB"]])), 3),
                       n = nrow(df)))
  var_re <- as.numeric(VarCorr(m6)$cluster_no[1])
  say(sprintf("\nM6 cluster-level random-intercept variance = %.3g (close to 0 means within-cluster dependence is negligible for this outcome)", var_re))
}

# ---- 4.2 Extended adjustment ----
add("E2", fit1(as.formula(paste(OUT_PRIMARY, "~", cov_ext1)), label = "E2 + year of diagnosis"))
add("E3", fit1(as.formula(paste(OUT_PRIMARY, "~", cov_ext2)), label = "E3 + migrant status/diabetes/Xpert"))
add("E4", fit1(as.formula(paste(OUT_PRIMARY, "~", cov_full)), label = "E4 All extended covariates"))
add("E5", fit1(as.formula(paste(OUT_PRIMARY, "~", cov_full, "+ offset(log(obs_years))")),
               label = "E5 All extended covariates + offset"))

# ---- 4.3 Sensitivity analyses ----
add("S1", fit1(as.formula(paste(OUT_SENS, "~", base_cov)), label = "S1 Outcome PP>0.3 (104)"))
add("S2", fit1(as.formula(paste(OUT_LINK, "~", base_cov)), label = "S2 Outcome PP>0 (139)"))
# Sum PP is a continuous "expected number of secondary cases"; the Poisson likelihood is only
# a quasi-likelihood approximation here (point estimates and robust SEs are unaffected)
add("S3", suppressWarnings(fit1(as.formula(paste(OUT_EXP, "~", base_cov)),
                                label = "S3 Outcome sum PP (no threshold)")))
add("S4", fit1(as.formula(paste(OUT_PRIMARY, "~", base_cov)), data = filter(df, dr != "MDR"),
               label = "S4 Excluding MDR (n=3)"))
add("S5", fit1(as.formula(paste(OUT_PRIMARY, "~ types + lineage + age + gender + dr2")),
               label = "S5 Drug resistance dichotomised"))
add("S6", fit1(as.formula(paste(OUT_SENS, "~", cov_full)), label = "S6 PP>0.3 + all extended covariates"))
add("S7", fit1(as.formula(paste(OUT_LINK, "~", cov_full)), label = "S7 PP>0 + all extended covariates"))


cov_noburden <- "types + lineage + age + gender + dr2 + year_f + migrant + diabetes"
add("S8", fit1(as.formula(paste(OUT_PRIMARY, "~", cov_noburden)),
               label = "S8 Fully adjusted excluding bacterial burden (treated as mediator)"))

tab <- bind_rows(res)

say("\n=== aTB vs sTB (reference = sTB) ===")
say(sprintf("%-58s %6s %18s %8s", "Model", "Estimate", "95% CI", "P"))
for (i in seq_len(nrow(tab))) {
  say(sprintf("%-58s %6.3f %18s %8.3f", tab$model[i], tab$est[i],
              sprintf("%.3f-%.3f", tab$CI_low[i], tab$CI_high[i]), tab$p[i]))
}
say(sprintf("\nRange of point estimates: %.3f - %.3f; models with P<0.05: %d / %d",
            min(tab$est), max(tab$est), sum(tab$p < 0.05), nrow(tab)))

# Check violation of the within-cluster ceiling (determines which outcomes can be used in a binomial model)
say("\nCases exceeding the within-cluster ceiling n-1 (>0 means the outcome cannot be used in a binomial model):")
print(sapply(c(OUT_PRIMARY, OUT_SENS, OUT_LINK), function(v) sum(df[[v]] > df$trials)))

# -------------------- 5. Table 2: all coefficients of the four models (Poisson x3 + binomial) -----------------------------------
terms <- c(typesaTB = "Symptom status: aTB vs sTB",
           lineageL4 = "Lineage: L4 vs L2",
           age = "Age (per year)",
           genderMale = "Sex: male vs female",
           drDR = "Drug resistance: DR vs pan-susceptible",
           drMDR = "Drug resistance: MDR vs pan-susceptible")

extract_all <- function(fit, label, is_binom = FALSE) {
  b <- coef(fit); se <- sqrt(diag(vcov(fit)))
  data.frame(model = label,
             term = names(b),
             est = exp(b), CI_low = exp(b - 1.96 * se), CI_high = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)),
             measure = if (is_binom) "OR" else "IRR",
             row.names = NULL)
}

t2_long <- bind_rows(
  extract_all(glm(as.formula(paste(OUT_PRIMARY, "~", base_cov)), family = poisson, data = df), "PP>0.5"),
  extract_all(glm(as.formula(paste(OUT_SENS,    "~", base_cov)), family = poisson, data = df), "PP>0.3"),
  extract_all(glm(as.formula(paste(OUT_LINK,    "~", base_cov)), family = poisson, data = df), "PP>0"),
  extract_all(glm(as.formula(paste("cbind(", OUT_PRIMARY, ", fail) ~", base_cov)),
                  family = binomial, data = df_bin), "Binomial (n-1)", TRUE)
) %>% filter(term %in% names(terms)) %>%
  mutate(term_label = terms[term],
         cell = sprintf("%.2f (%.2f-%.2f)", est, CI_low, CI_high),
         p_txt = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

t2_wide <- t2_long %>%
  dplyr::select(term_label, model, cell, p_txt) %>%
  tidyr::pivot_wider(names_from = model, values_from = c(cell, p_txt))

say("\n=== Table 2 ===")
print(as.data.frame(t2_wide), row.names = FALSE)

# ------------------------------- 6. Output -----------------------------------------------------------------
write.csv(tab,      file.path(OUTDIR, "01_IRR_all_models.csv"), row.names = FALSE)
write.csv(diag_tab, file.path(OUTDIR, "02_outcome_diagnostics.csv"), row.names = FALSE)
write.csv(t2_long,  file.path(OUTDIR, "03_Table2_long.csv"), row.names = FALSE)
write.csv(as.data.frame(t2_wide), file.path(OUTDIR, "04_Table2_wide.csv"), row.names = FALSE)
write.csv(ATTR,     file.path(OUTDIR, "05_outcomes_by_case.csv"), row.names = FALSE)

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", halign = "center",
                  valign = "center", wrapText = TRUE, border = "TopBottomLeftRight")
add_sheet <- function(wb, name, d) {
  addWorksheet(wb, name)
  writeData(wb, name, d, headerStyle = hs)
  freezePane(wb, name, firstRow = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(d)), widths = "auto")
}
add_sheet(wb, "IRR_all_models", tab)
add_sheet(wb, "Diagnostics", diag_tab)
add_sheet(wb, "Table2_long", t2_long)
add_sheet(wb, "Outcomes", ATTR)
XLSX_OUT <- file.path(OUTDIR, "Poisson_analysis_results.xlsx")
saveWorkbook(wb, XLSX_OUT, overwrite = TRUE)

say("\nOutput directory: ", OUTDIR)
say("  01_IRR_all_models.csv        aTB vs sTB estimates for all models")
say("  02_outcome_diagnostics.csv   outcome distribution and dispersion diagnostics")
say("  03_Table2_long.csv           Table 2 long format (with P values)")
say("  04_Table2_wide.csv           Table 2 wide format (ready to paste into the manuscript)")
say("  05_outcomes_by_case.csv      per-case deduplicated outcomes (for supplementary material)")
say("  Poisson_analysis_results.xlsx combined workbook of the above")
say("\nDone.")
