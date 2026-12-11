# =============================================================================
# Remnant cholesterol (RC) and heart-failure subtypes: two-sample & multivariable MR
# Version 3 — adds Section 11 (revision analyses requested in peer review).
#
# HOW TO RUN: open in RStudio, put the cursor in Section 0, and run one section at
# a time (select the section, Cmd + Enter). Results are written to ./out/
# The ONLY thing you may need to edit is the file names in SECTION 1.
# =============================================================================


# ---- SECTION 0. Setup & checks ---------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE, timeout = 600)

proj <- "~/Desktop/Remnant_Cholesterol_HF_MR"   # <-- set to your project folder
dir.create(file.path(proj, "02_outcomes"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(proj, "out"),         recursive = TRUE, showWarnings = FALSE)
setwd(proj)

needed <- c("TwoSampleMR", "ieugwasr", "data.table", "dplyr", "MRPRESSO", "MVMR")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs))
  stop("Install these packages first: ", paste(missing_pkgs, collapse = ", "))
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(data.table); library(dplyr); library(MVMR)
})

if (!nzchar(Sys.getenv("OPENGWAS_JWT")))
  stop("No OpenGWAS token found. Add OPENGWAS_JWT=<token> to ~/.Renviron ",
       "(file.edit('~/.Renviron')), save, then Session > Restart R.")
ok <- tryCatch({ ieugwasr::user(); TRUE }, error = function(e) { message(e$message); FALSE })
if (!ok) stop("Token not accepted by OpenGWAS. Generate a new one at https://api.opengwas.io")
cat("Setup OK. Working in:", getwd(), "\n")
set.seed(2026)

# Retry wrapper for OpenGWAS calls (network hiccups / rate limits)
with_retry <- function(expr_fun, tries = 3, wait = 30) {
  for (i in seq_len(tries)) {
    res <- tryCatch(expr_fun(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    message(sprintf("Attempt %d failed: %s", i, conditionMessage(res)))
    if (i < tries) { message("Waiting ", wait, "s then retrying..."); Sys.sleep(wait) }
  }
  stop("OpenGWAS call failed after ", tries, " attempts.")
}


# ---- SECTION 1. Outcome files (EDIT FILE NAMES ONLY) -----------------------
# Put the files in 02_outcomes/. Files that do not exist yet are skipped.
# Column names are detected automatically. ncase/ncontrol are optional
# (only used for the Steiger test).
h <- "02_outcomes/HERMES2_GWAS_HF_EUR/HERMES2_GWAS_HF_EUR/"
# Order confirmed in HERMES README: Pheno1 all HF, Pheno2 ni-HF, Pheno3 ni-HFrEF (LVEF<50%), Pheno4 ni-HFpEF (LVEF>=50%).
outcomes <- list(
  HF_HERMES      = list(file = paste0(h, "FORMAT-METAL_Pheno1_EUR.tsv.gz"), source = "HERMES", ancestry = "EUR"),
  niHF_HERMES    = list(file = paste0(h, "FORMAT-METAL_Pheno2_EUR.tsv.gz"), source = "HERMES", ancestry = "EUR"),
  niHFrEF_HERMES = list(file = paste0(h, "FORMAT-METAL_Pheno3_EUR.tsv.gz"), source = "HERMES", ancestry = "EUR"),
  niHFpEF_HERMES = list(file = paste0(h, "FORMAT-METAL_Pheno4_EUR.tsv.gz"), source = "HERMES", ancestry = "EUR"),
  HFrEF_BBJ      = list(file = "02_outcomes/GCST90668010_HFrEF_BBJ.tsv", source = "BBJ", ancestry = "EAS",
                        ncase = 4254, ncontrol = 197577),
  HFpEF_BBJ      = list(file = "02_outcomes/GCST90668011_HFpEF_BBJ.tsv", source = "BBJ", ancestry = "EAS",
                        ncase = 7154, ncontrol = 197577),
  # Revision: latest FinnGen release (download, see Section 11g). GRCh38; matched by rsID.
  HF_FinnGenR12  = list(file = "02_outcomes/finngen_R12_I9_HEARTFAIL.gz", source = "FinnGen_R12", ancestry = "FIN")
)
# One-time fix: the BBJ downloads lost their extension on your Mac
if (file.exists("02_outcomes/GCST90668010.h")) file.rename("02_outcomes/GCST90668010.h", "02_outcomes/GCST90668010_HFrEF_BBJ.tsv")
if (file.exists("02_outcomes/GCST90668011.h")) file.rename("02_outcomes/GCST90668011.h", "02_outcomes/GCST90668011_HFpEF_BBJ.tsv")
subtype_pairs <- list(HERMES = c(rEF = "niHFrEF_HERMES", pEF = "niHFpEF_HERMES"),
                      BBJ    = c(rEF = "HFrEF_BBJ",      pEF = "HFpEF_BBJ"))

present <- vapply(outcomes, function(o) file.exists(o$file), logical(1))
cat("Outcome files found:\n"); print(present)
cat("\nFiles actually in 02_outcomes/:\n"); print(list.files("02_outcomes", recursive = TRUE))
outcomes <- outcomes[present]
if (!length(outcomes))
  message("No outcome files yet: Sections 2-3 still run. Fix the file names above, then rerun Section 1.")


# ---- SECTION 2. Exposure IDs (one panel: met-d, UKB NMR, Borges 2020) ------
exp_ids <- c(RC = "met-d-Remnant_C", LDL = "met-d-LDL_C", ApoB = "met-d-ApoB",
             TG = "met-d-Total_TG", HDL = "met-d-HDL_C")
info <- as.data.table(with_retry(function() ieugwasr::gwasinfo(unname(exp_ids))))
not_found <- setdiff(exp_ids, info$id)
if (length(not_found)) {
  message("These IDs were not found: ", paste(not_found, collapse = ", "),
          "\nSearching the met-d panel for alternatives...")
  allinfo <- as.data.table(with_retry(function() ieugwasr::gwasinfo()))
  metd <- allinfo[grepl("^met-d-", id)]
  for (pat in c("Remnant", "LDL cholesterol", "Apolipoprotein B", "triglycerides", "HDL cholesterol"))
    print(metd[grepl(pat, trait, ignore.case = TRUE), .(id, trait, sample_size)])
  stop("Edit exp_ids above using the IDs printed, then rerun Section 2.")
}
print(info[, .(id, trait, sample_size, population)])
fwrite(info, "out/exposure_metadata.csv")
N_exp <- setNames(info$sample_size, info$id)


# ---- SECTION 3. RC instruments ---------------------------------------------
rc_iv <- with_retry(function()
  extract_instruments(exp_ids[["RC"]], p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000))
if (is.null(rc_iv) || !nrow(rc_iv)) stop("No instruments returned for RC.")
rc_iv <- rc_iv %>%
  mutate(F_snp = (beta.exposure / se.exposure)^2,
         R2    = 2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2)
k  <- nrow(rc_iv); R2 <- sum(rc_iv$R2, na.rm = TRUE); N <- N_exp[[exp_ids[["RC"]]]]
cat(sprintf("\nRC: %d SNPs | R2 = %.3f | overall F = %.1f | min SNP F = %.1f | missing EAF = %d\n",
            k, R2, (R2 * (N - 1 - k)) / ((1 - R2) * k), min(rc_iv$F_snp), sum(is.na(rc_iv$eaf.exposure))))
rc_iv <- filter(rc_iv, F_snp > 10)
rc_iv$samplesize.exposure <- N          # OpenGWAS leaves this blank; Steiger test needs it
# APOE region (chr19:44.4-46.5 Mb) carries ~37% of the variance explained and is
# highly pleiotropic. Section 5 reruns every outcome without it as a sensitivity check.
apoe_snps <- rc_iv$SNP[rc_iv$chr.exposure == 19 & rc_iv$pos.exposure > 44.4e6 & rc_iv$pos.exposure < 46.5e6]
cat("APOE-region instruments:", paste(apoe_snps, collapse = ", "), "\n")
fwrite(rc_iv, "out/rc_instruments.csv")
print(head(rc_iv[, c("SNP", "chr.exposure", "pos.exposure", "beta.exposure", "se.exposure", "F_snp")], 10))


# ---- SECTION 4. Outcome reader (auto-detects columns) ----------------------
pick <- function(nms, candidates) {
  hit <- nms[match(tolower(candidates), tolower(nms))]
  hit <- hit[!is.na(hit)]
  if (length(hit)) hit[1] else NA_character_
}
detect_cols <- function(file) {
  nms <- names(fread(file, nrows = 0))
  list(
    snp = pick(nms, c("rsid", "rsID", "rsids", "SNP", "snp", "MarkerName", "hm_rsid", "RSID", "ID")),
    chr = pick(nms, c("chromosome", "chr", "CHR", "chrom", "#chrom", "hm_chrom")),
    pos = pick(nms, c("base_pair_location", "pos_b37", "pos", "POS", "bp", "BP", "position", "hm_pos")),
    beta = pick(nms, c("A1_beta", "beta", "b", "BETA", "Effect", "logOR", "log_or", "hm_beta")),
    or  = pick(nms, c("odds_ratio", "OR", "or", "hm_odds_ratio")),
    se  = pick(nms, c("standard_error", "se", "SE", "StdErr", "sebeta")),
    ea  = pick(nms, c("effect_allele", "A1", "Allele1", "ea", "EA", "alt", "hm_effect_allele")),
    oa  = pick(nms, c("other_allele", "A2", "Allele2", "oa", "NEA", "ref", "hm_other_allele")),
    eaf = pick(nms, c("effect_allele_frequency", "eaf", "EAF", "Freq1", "freq", "AF", "A1_freq", "af_alt")),
    p   = pick(nms, c("p_value", "p", "P", "pval", "P-value", "Pvalue", "P.value"))
  )
}
# Returns a TwoSampleMR outcome data frame restricted to `ref` SNPs.
# ref: data frame with SNP and (optionally) chr/pos columns, GRCh37.
read_outcome <- function(name, spec, ref) {
  cc <- detect_cols(spec$file)
  if (is.na(cc$beta) && is.na(cc$or)) stop(name, ": no beta or OR column found")
  for (x in c("se", "ea", "oa", "p"))
    if (is.na(cc[[x]])) stop(name, ": could not find the '", x, "' column. Columns are: ",
                             paste(names(fread(spec$file, nrows = 0)), collapse = ", "))
  keep <- unique(na.omit(unlist(cc)))
  d <- fread(spec$file, select = keep, showProgress = FALSE)
  setnames(d, keep, names(cc)[match(keep, unlist(cc))])
  if (!"beta" %in% names(d)) d[, beta := log(or)]
  if (!"eaf" %in% names(d)) d[, eaf := NA_real_]
  # match to instruments by rsID first; fall back to chr:pos (GRCh37) only if needed
  n_rs <- 0
  if ("snp" %in% names(d)) {
    d[, snp := sub("[,:].*$", "", as.character(snp))]      # "rs123:A:G" or "rs123,rs456" -> "rs123"
    d_rs <- d[snp %in% ref$SNP]
    # LD proxies for instruments missing from this outcome (see `proxies` in Section 4)
    for (tg in intersect(names(proxies), setdiff(ref$SNP, d_rs$snp))) {
      px <- proxies[[tg]]; hit <- d[snp == px$proxy]
      if (nrow(hit) == 1) {
        hit[, `:=`(snp = tg, ea = px$map[toupper(ea)], oa = px$map[toupper(oa)])]
        d_rs <- rbind(d_rs, hit, fill = TRUE)
        message(name, ": ", tg, " missing, using LD proxy ", px$proxy)
      }
    }
    n_rs <- uniqueN(d_rs$snp)
  }
  if (n_rs >= 0.5 * nrow(ref)) {
    d <- d_rs
  } else if (all(c("chr", "pos") %in% names(d)) && all(c("chr", "pos") %in% names(ref)) &&
             !all(is.na(ref$chr))) {
    d[, key := paste0(sub("^chr", "", chr), ":", pos)]
    rk <- data.table(key = paste0(ref$chr, ":", ref$pos), SNPref = ref$SNP)
    d_pos <- merge(d, rk, by = "key")
    if (uniqueN(d_pos$SNPref) > n_rs) { d <- d_pos; d[, snp := SNPref] } else d <- d_rs
  } else d <- if (n_rs > 0) d_rs else d[0]
  if (!nrow(d)) stop(name, ": 0 instruments matched. First rows of the snp column: ",
                     paste(head(fread(spec$file, nrows = 5)[[cc$snp]]), collapse = ", "))
  d <- d[!duplicated(snp)]
  d[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  out <- format_data(as.data.frame(d), type = "outcome", snp_col = "snp", beta_col = "beta",
                     se_col = "se", effect_allele_col = "ea", other_allele_col = "oa",
                     eaf_col = "eaf", pval_col = "p")
  out$outcome <- name; out$id.outcome <- name
  if (!is.null(spec$ncase)) {
    out$ncase.outcome <- spec$ncase; out$ncontrol.outcome <- spec$ncontrol
    out$samplesize.outcome <- spec$ncase + spec$ncontrol
  }
  out
}
# LD proxies: target SNP -> proxy SNP, with proxy-allele -> target-allele mapping.
# rs1065853 (APOE e2 tag, T = e2) is in high LD with rs7412 (T = e2) in Europeans;
# confirm r2 in LDlink (ldlink.nih.gov, LDpair, CEU/EUR) and report it.
proxies <- list(rs1065853 = list(proxy = "rs7412", map = c(T = "T", C = "G")))
iv_ref <- data.frame(SNP = rc_iv$SNP, chr = rc_iv$chr.exposure, pos = rc_iv$pos.exposure)
for (n in names(outcomes)) { cat("\n", n, "\n"); str(detect_cols(outcomes[[n]]$file)) }
# ^ Check the detected columns look right before continuing.


# ---- SECTION 5. Univariable MR: RC -> each outcome -------------------------
run_uvmr <- function(name, spec) {
  out <- read_outcome(name, spec, iv_ref)
  h <- harmonise_data(rc_iv, out, action = 2) %>% filter(mr_keep)
  cat(sprintf("%-16s %d of %d instruments harmonised\n", name, nrow(h), nrow(rc_iv)))
  if (nrow(h) < 3) { message(name, ": fewer than 3 SNPs, skipped"); return(NULL) }
  res <- generate_odds_ratios(mr(h, method_list = c("mr_ivw", "mr_egger_regression",
                                                    "mr_weighted_median", "mr_weighted_mode")))
  res$source <- spec$source; res$ancestry <- spec$ancestry
  presso <- tryCatch({
    pr <- MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
            SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE,
            DISTORTIONtest = TRUE, data = h, NbDistribution = 3000, SignifThreshold = 0.05)
    mm <- pr$`Main MR results`; mm[] <- lapply(mm, as.character)
    data.frame(outcome = name, mm,
               global_p = as.character(pr$`MR-PRESSO results`$`Global Test`$Pvalue))
  }, error = function(e) { message(name, " MR-PRESSO skipped: ", conditionMessage(e)); NULL })
  steiger <- tryCatch(directionality_test(h), error = function(e) NULL)
  tryCatch({
    pdf(sprintf("out/uvmr_plots_%s.pdf", name), 7, 7)
    print(mr_scatter_plot(mr(h, method_list = c("mr_ivw", "mr_egger_regression",
                                                "mr_weighted_median")), h)[[1]])
    print(mr_forest_plot(mr_singlesnp(h))[[1]])
    print(mr_leaveoneout_plot(mr_leaveoneout(h))[[1]])
    print(mr_funnel_plot(mr_singlesnp(h))[[1]])
  }, error = function(e) message(name, " plots: ", conditionMessage(e)),
  finally = if (dev.cur() > 1) dev.off())
  fwrite(h, sprintf("out/harmonised_%s.csv", name))
  noapoe <- tryCatch({
    r2 <- mr(filter(h, !SNP %in% apoe_snps), method_list = c("mr_ivw", "mr_weighted_median"))
    r2$method <- paste(r2$method, "(no APOE)"); generate_odds_ratios(r2)
  }, error = function(e) NULL)
  if (!is.null(noapoe)) { noapoe$source <- spec$source; noapoe$ancestry <- spec$ancestry
                          res <- bind_rows(res, noapoe) }
  list(res = res, het = mr_heterogeneity(h), egger = mr_pleiotropy_test(h),
       presso = presso, steiger = steiger)
}
uv <- list()
for (n in names(outcomes))
  uv[[n]] <- tryCatch(run_uvmr(n, outcomes[[n]]),
                      error = function(e) { message(n, " FAILED: ", conditionMessage(e)); NULL })
uv <- Filter(Negate(is.null), uv)

if (length(uv)) {
  uv_tbl <- bind_rows(lapply(uv, `[[`, "res")) %>%
    select(outcome, source, ancestry, method, nsnp, b, se, pval, or, or_lci95, or_uci95)
  fwrite(uv_tbl, "out/uvmr_results.csv")
  fwrite(bind_rows(lapply(uv, `[[`, "het")),     "out/uvmr_heterogeneity.csv")
  fwrite(bind_rows(lapply(uv, `[[`, "egger")),   "out/uvmr_egger_intercept.csv")
  fwrite(bind_rows(lapply(uv, `[[`, "presso")),  "out/uvmr_mrpresso.csv")
  fwrite(bind_rows(lapply(uv, `[[`, "steiger")), "out/uvmr_steiger.csv")
  print(filter(uv_tbl, method == "Inverse variance weighted"))
}
# NOTE: BBJ = European instruments in East Asian outcomes. Directional sensitivity
# check only; do NOT pool with HERMES.


# ---- SECTION 6. Reduced vs preserved EF difference test (within source) ----
# Shared controls correlate the two estimates. rho is estimated from the
# correlation of z-scores at null SNPs (|z| < 1.96 in both GWAS).
null_corr <- function(f1, f2, nmax = 3e5) {
  rd <- function(f) {
    cc <- detect_cols(f)
    key <- if (!is.na(cc$snp)) cc$snp else NULL
    cols <- unique(na.omit(c(key, cc$chr, cc$pos, cc$beta, cc$or, cc$se, cc$ea)))
    d <- fread(f, select = cols, showProgress = FALSE)
    b <- if (!is.na(cc$beta)) d[[cc$beta]] else log(d[[cc$or]])
    k <- if (!is.null(key)) sub(":.*$", "", as.character(d[[key]])) else
         paste0(sub("^chr", "", d[[cc$chr]]), ":", d[[cc$pos]])
    out <- data.table(k = k, ea = toupper(d[[cc$ea]]), z = b / d[[cc$se]])
    if (!is.null(key)) out <- out[grepl("^rs[0-9]+$", k)]      # drop blank/NA/"." IDs
    out <- out[is.finite(z)]
    out[!duplicated(k) & !duplicated(k, fromLast = TRUE)]       # keep unique IDs only
  }
  m <- merge(rd(f1), rd(f2), by = "k", suffixes = c(".1", ".2"))
  m <- m[ea.1 == ea.2 & abs(z.1) < 1.96 & abs(z.2) < 1.96 & is.finite(z.1) & is.finite(z.2)]
  if (nrow(m) > nmax) m <- m[sample(.N, nmax)]
  cor(m$z.1, m$z.2)
}
diff_rows <- list()
for (src in names(subtype_pairs)) {
  pr <- subtype_pairs[[src]]
  if (!all(pr %in% names(uv))) { message(src, ": both subtypes needed, skipped"); next }
  rho <- null_corr(outcomes[[pr[["rEF"]]]]$file, outcomes[[pr[["pEF"]]]]$file)
  for (meth in c("Inverse variance weighted", "Weighted median")) {
    r <- filter(uv[[pr[["rEF"]]]]$res, method == meth)
    p <- filter(uv[[pr[["pEF"]]]]$res, method == meth)
    for (cv in c(0, rho * r$se * p$se)) {
      z <- (r$b - p$b) / sqrt(r$se^2 + p$se^2 - 2 * cv)
      diff_rows[[length(diff_rows) + 1]] <- data.frame(
        source = src, method = meth, rho = rho, covariance = cv,
        logOR_reducedEF = r$b, logOR_preservedEF = p$b,
        difference = r$b - p$b, z = z, p = 2 * pnorm(-abs(z)))
    }
  }
}
if (length(diff_rows)) {
  diff_tbl <- bind_rows(diff_rows); fwrite(diff_tbl, "out/subtype_difference_tests.csv"); print(diff_tbl)
}


# ---- SECTION 7. Multivariable MR -------------------------------------------
mvmr_models <- list(
  RC_ApoB     = c("RC", "ApoB"),          # co-primary
  RC_LDL      = c("RC", "LDL"),           # co-primary
  RC_LDL_ApoB = c("RC", "LDL", "ApoB"),   # exploratory (collinear)
  RC_TG       = c("RC", "TG")             # exploratory
)
mv_exp_cache <- list()
run_mvmr <- function(model, out_name) {
  ids <- unname(exp_ids[mvmr_models[[model]]])
  if (is.null(mv_exp_cache[[model]]))
    mv_exp_cache[[model]] <<- with_retry(function()
      mv_extract_exposures(ids, pval_threshold = 5e-8, clump_r2 = 0.001, clump_kb = 10000))
  ex  <- mv_exp_cache[[model]]
  ref <- data.frame(SNP = ex$SNP,
                    chr = if ("chr.exposure" %in% names(ex)) ex$chr.exposure else NA,
                    pos = if ("pos.exposure" %in% names(ex)) ex$pos.exposure else NA)
  ref <- ref[!duplicated(ref$SNP), ]
  ot  <- read_outcome(out_name, outcomes[[out_name]], ref)
  h   <- mv_harmonise_data(ex, ot)
  if (nrow(h$exposure_beta) < length(ids) + 2) stop("too few SNPs after harmonising")
  res <- mv_multiple(h, plots = FALSE)$result
  fm  <- format_mvmr(BXGs = h$exposure_beta, BYG = h$outcome_beta,
                     seBXGs = h$exposure_se, seBYG = h$outcome_se,
                     RSID = rownames(h$exposure_beta))
  condF <- as.numeric(strength_mvmr(fm, gencov = 0))
  names(condF) <- colnames(h$exposure_beta)
  Q <- pleiotropy_mvmr(fm, gencov = 0)
  res %>% mutate(model = model, outcome = out_name,
                 or = exp(b), or_lci95 = exp(b - 1.96 * se), or_uci95 = exp(b + 1.96 * se),
                 conditional_F = unname(condF[id.exposure]), Q_pval = Q$Qpval)
}
mv_rows <- list()
for (m in names(mvmr_models)) for (o in names(uv))
  mv_rows[[paste(m, o)]] <- tryCatch(run_mvmr(m, o),
    error = function(e) { message(m, " / ", o, " FAILED: ", conditionMessage(e)); NULL })
if (length(mv_rows)) {
  mv_tbl <- bind_rows(mv_rows) %>%
    select(model, outcome, exposure, nsnp, b, se, pval, or, or_lci95, or_uci95, conditional_F, Q_pval)
  fwrite(mv_tbl, "out/mvmr_results.csv"); print(mv_tbl)
}
# Pre-specified rule: an exposure with conditional F < 10 in a model is weakly
# instrumented there; report its estimate as unreliable, not as "null".
# gencov = 0 makes conditional F optimistic (exposures share UKB participants).


# ---- SECTION 9. Follow-up analyses (run after Section 7) -------------------
# 9a. MVMR with large UK Biobank clinical-assay lipids (Richardson 2020, N~440k)
#     as adjusters. The met-d (NMR) ApoB/LDL models gave conditional F < 10 for RC.
# 9b. CAD mediation: is RC's effect on HF carried by coronary disease?
fu_ids <- c(ApoB_UKB = "ieu-b-108", LDL_UKB = "ieu-b-110", TG_UKB = "ieu-b-111",
            CAD = "ebi-a-GCST005195")   # CAD = van der Harst 2018 CARDIoGRAMplusC4D+UKB
fu_info <- as.data.table(with_retry(function() ieugwasr::gwasinfo(unname(fu_ids))))
print(fu_info[, .(id, trait, author, year, sample_size, ncase, population)])
if (!all(fu_ids %in% fu_info$id)) stop("Fix fu_ids: some IDs were not found (printed above).")

run_mvmr_ids <- function(ids, label, out_name) {
  ex  <- with_retry(function()
    mv_extract_exposures(ids, pval_threshold = 5e-8, clump_r2 = 0.001, clump_kb = 10000))
  ref <- data.frame(SNP = ex$SNP,
                    chr = if ("chr.exposure" %in% names(ex)) ex$chr.exposure else NA,
                    pos = if ("pos.exposure" %in% names(ex)) ex$pos.exposure else NA)
  ref <- ref[!duplicated(ref$SNP), ]
  h   <- mv_harmonise_data(ex, read_outcome(out_name, outcomes[[out_name]], ref))
  res <- mv_multiple(h, plots = FALSE)$result
  fm  <- format_mvmr(BXGs = h$exposure_beta, BYG = h$outcome_beta, seBXGs = h$exposure_se,
                     seBYG = h$outcome_se, RSID = rownames(h$exposure_beta))
  condF <- setNames(as.numeric(strength_mvmr(fm, gencov = 0)), colnames(h$exposure_beta))
  res %>% mutate(model = label, outcome = out_name, or = exp(b),
                 or_lci95 = exp(b - 1.96 * se), or_uci95 = exp(b + 1.96 * se),
                 conditional_F = unname(condF[id.exposure]),
                 Q_pval = pleiotropy_mvmr(fm, gencov = 0)$Qpval)
}
fu_models <- list(
  RC_ApoBukb     = c(exp_ids[["RC"]], fu_ids[["ApoB_UKB"]]),
  RC_LDLukb      = c(exp_ids[["RC"]], fu_ids[["LDL_UKB"]]),
  RC_CAD         = c(exp_ids[["RC"]], fu_ids[["CAD"]]),
  RC_ApoBukb_CAD = c(exp_ids[["RC"]], fu_ids[["ApoB_UKB"]], fu_ids[["CAD"]])
)
fu_rows <- list()
for (m in names(fu_models)) for (o in names(uv))
  fu_rows[[paste(m, o)]] <- tryCatch(run_mvmr_ids(unname(fu_models[[m]]), m, o),
    error = function(e) { message(m, " / ", o, " FAILED: ", conditionMessage(e)); NULL })
fu_tbl <- bind_rows(fu_rows) %>%
  select(model, outcome, exposure, nsnp, b, se, pval, or, or_lci95, or_uci95, conditional_F, Q_pval)
fwrite(fu_tbl, "out/mvmr_followup_results.csv"); print(fu_tbl)

# 9b. Two-step mediation: RC -> CAD (step 1) x CAD -> HF adjusted for RC (step 2)
cad_out <- with_retry(function() extract_outcome_data(rc_iv$SNP, fu_ids[["CAD"]]))
h_rc_cad <- harmonise_data(rc_iv, cad_out, action = 2) %>% filter(mr_keep)
step1 <- mr(h_rc_cad, method_list = c("mr_ivw", "mr_weighted_median"))
print(generate_odds_ratios(step1))
fwrite(generate_odds_ratios(step1), "out/mediation_step1_RC_to_CAD.csv")
a <- filter(step1, method == "Inverse variance weighted")
med <- list()
for (o in names(uv)) {
  st2 <- filter(fu_tbl, model == "RC_CAD", outcome == o, grepl("^ebi-a", exposure) |
                  grepl("coronary|CAD", exposure, ignore.case = TRUE))
  tot <- filter(uv[[o]]$res, method == "Inverse variance weighted")
  if (!nrow(st2) || !nrow(tot)) next
  ind <- a$b * st2$b
  ind_se <- sqrt(a$b^2 * st2$se^2 + st2$b^2 * a$se^2)   # delta method
  med[[o]] <- data.frame(outcome = o, total_b = tot$b, indirect_b = ind, indirect_se = ind_se,
    indirect_p = 2 * pnorm(-abs(ind / ind_se)), proportion_mediated = ind / tot$b)
}
med_tbl <- bind_rows(med); fwrite(med_tbl, "out/mediation_CAD.csv"); print(med_tbl)
# Proportion mediated is only meaningful where the total effect is clearly non-zero
# (all-cause HF). Binary mediator/outcome: interpret as approximate (log-odds scale).


# ---- SECTION 10. FinnGen replication + drug-target MR -----------------------
# Run after Sections 0-5. Section 9 does NOT need to be rerun.
if (!exists("fu_ids"))
  fu_ids <- c(ApoB_UKB = "ieu-b-108", LDL_UKB = "ieu-b-110", TG_UKB = "ieu-b-111",
              CAD = "ebi-a-GCST005195")

# Outcome getter: local file (Section 1) or any OpenGWAS ID
get_outcome <- function(o, ref) {
  if (o %in% names(outcomes)) return(read_outcome(o, outcomes[[o]], ref))
  out <- with_retry(function() extract_outcome_data(unique(ref$SNP), o, proxies = TRUE))
  if (is.null(out) || !nrow(out)) stop(o, ": no SNPs returned from OpenGWAS")
  out$outcome <- o; out$id.outcome <- o
  out
}
# Re-define the MVMR helper so it also accepts OpenGWAS outcome IDs
run_mvmr_ids <- function(ids, label, out_name) {
  ex  <- with_retry(function()
    mv_extract_exposures(ids, pval_threshold = 5e-8, clump_r2 = 0.001, clump_kb = 10000))
  ref <- data.frame(SNP = ex$SNP,
                    chr = if ("chr.exposure" %in% names(ex)) ex$chr.exposure else NA,
                    pos = if ("pos.exposure" %in% names(ex)) ex$pos.exposure else NA)
  ref <- ref[!duplicated(ref$SNP), ]
  h   <- mv_harmonise_data(ex, get_outcome(out_name, ref))
  res <- mv_multiple(h, plots = FALSE)$result
  fm  <- format_mvmr(BXGs = h$exposure_beta, BYG = h$outcome_beta, seBXGs = h$exposure_se,
                     seBYG = h$outcome_se, RSID = rownames(h$exposure_beta))
  condF <- setNames(as.numeric(strength_mvmr(fm, gencov = 0)), colnames(h$exposure_beta))
  res %>% mutate(model = label, outcome = out_name, or = exp(b),
                 or_lci95 = exp(b - 1.96 * se), or_uci95 = exp(b + 1.96 * se),
                 conditional_F = unname(condF[id.exposure]),
                 Q_pval = pleiotropy_mvmr(fm, gencov = 0)$Qpval)
}

# ---- 10a. FinnGen all-cause HF: no UK Biobank participants -----------------
# Removes exposure-outcome sample overlap (met-d exposures are UKB). FinnGen may
# also be one of the HERMES cohorts, so call this an overlap-free replication,
# not a fully independent one.
fg_id <- "finn-b-I9_HEARTFAIL"
fg_info <- tryCatch(as.data.table(ieugwasr::gwasinfo(fg_id)), error = function(e) data.table())
if (!nrow(fg_info)) {
  allinfo <- as.data.table(with_retry(function() ieugwasr::gwasinfo()))
  print(allinfo[grepl("^finn-b", id) & grepl("heart failure", trait, ignore.case = TRUE),
                .(id, trait, ncase, ncontrol)])
  stop("Set fg_id to the FinnGen heart-failure ID printed above, then rerun 10a.")
}
print(fg_info[, .(id, trait, ncase, ncontrol, population)])

h_fg <- harmonise_data(rc_iv, get_outcome(fg_id, iv_ref), action = 2) %>% filter(mr_keep)
cat("FinnGen:", nrow(h_fg), "of", nrow(rc_iv), "instruments harmonised\n")
fg_res <- mr(h_fg, method_list = c("mr_ivw", "mr_egger_regression",
                                   "mr_weighted_median", "mr_weighted_mode"))
fg_noapoe <- mr(filter(h_fg, !SNP %in% apoe_snps), method_list = c("mr_ivw", "mr_weighted_median"))
fg_noapoe$method <- paste(fg_noapoe$method, "(no APOE)")
fg_tbl <- generate_odds_ratios(bind_rows(fg_res, fg_noapoe))
fwrite(fg_tbl, "out/finngen_uvmr.csv")
fwrite(mr_heterogeneity(h_fg), "out/finngen_heterogeneity.csv")
fwrite(mr_pleiotropy_test(h_fg), "out/finngen_egger_intercept.csv")
print(select(fg_tbl, method, nsnp, b, se, pval, or, or_lci95, or_uci95))

fg_med <- tryCatch(run_mvmr_ids(c(exp_ids[["RC"]], fu_ids[["CAD"]]), "RC_CAD", fg_id),
                   error = function(e) { message("FinnGen MVMR: ", conditionMessage(e)); NULL })
if (!is.null(fg_med)) {
  fwrite(fg_med, "out/finngen_mvmr_RC_CAD.csv")
  print(select(fg_med, exposure, nsnp, or, or_lci95, or_uci95, pval, conditional_F))
}

# ---- 10b. Drug-target (cis) MR ---------------------------------------------
# Gene coordinates are GRCh37; check them in Ensembl GRCh37 (grch37.ensembl.org)
# and report the version you used. APOA5 and APOC3 lie 40 kb apart and cannot be
# separated with cis variants, so they are analysed as one cluster.
targets <- data.table(
  gene  = c("LPL", "APOA5_APOC3", "ANGPTL3", "ANGPTL4", "PCSK9", "HMGCR"),
  chr   = c(8, 11, 1, 19, 1, 5),
  start = c(19796764, 116660083, 63063191, 8429011, 55505221, 74632154),
  end   = c(19824770, 116703788, 63071830, 8439257, 55530525, 74657929),
  exposure_id = c(rep(exp_ids[["RC"]], 4), rep(fu_ids[["LDL_UKB"]], 2)),
  role  = c(rep("RC-lowering target", 4), rep("LDL-lowering comparator", 2)))
# The RC GWAS (N=115k) gives only 0-1 cis variant per RC-lowering gene. Re-run
# those genes with the large UKB triglyceride GWAS (N~440k) as the instrument
# source (standard for LPL/APOC3/ANGPTL3/4 drug-target MR). Estimates for these
# rows are per SD LOWER TG via the gene, not per SD RC.
tg_rows <- targets[role == "RC-lowering target"]
tg_rows[, `:=`(gene = paste0(gene, "_TGscaled"), exposure_id = fu_ids[["TG_UKB"]],
               role = "RC-lowering target (TG-scaled)")]
targets <- rbind(targets, tg_rows)
flank   <- 1e5      # +/- 100 kb
cis_p   <- 5e-8     # relaxed to 5e-6 for a gene with no genome-wide hits (flagged)
cis_r2  <- 0.1      # correlated SNPs allowed; IVW below models their LD

get_cis_iv <- function(tg) {
  reg <- sprintf("%d:%d-%d", tg$chr, max(1, tg$start - flank), tg$end + flank)
  a <- as.data.table(with_retry(function() ieugwasr::associations(reg, tg$exposure_id)))
  if (!nrow(a)) stop("no variants returned for region ", reg)
  a <- a[!is.na(rsid) & grepl("^rs", rsid)]
  thr <- cis_p
  if (!any(a$p < thr)) { thr <- 5e-6; message(tg$gene, ": no p<5e-8 variants, using p<5e-6") }
  a <- a[p < thr]
  if (!nrow(a)) stop("no cis variants below p<5e-6")
  cl <- with_retry(function() ieugwasr::ld_clump(
          dplyr::tibble(rsid = a$rsid, pval = a$p), clump_r2 = cis_r2, clump_kb = 10000, pop = "EUR"))
  a <- a[rsid %in% cl$rsid]
  iv <- format_data(as.data.frame(a), type = "exposure", snp_col = "rsid", beta_col = "beta",
                    se_col = "se", effect_allele_col = "ea", other_allele_col = "nea",
                    eaf_col = "eaf", pval_col = "p", chr_col = "chr", pos_col = "position",
                    samplesize_col = "n")
  iv$exposure <- tg$gene; iv$id.exposure <- tg$gene
  iv$F_snp <- (iv$beta.exposure / iv$se.exposure)^2
  attr(iv, "p_threshold") <- thr
  iv
}

dt_outcomes <- c(names(uv), fg_id, fu_ids[["CAD"]])   # CAD = positive control
run_only <- "TGscaled"   # only the new TG-scaled rows; set to NULL to rerun every gene
dt_rows <- list(); dt_iv_log <- list()
for (i in seq_len(nrow(targets))) {
  if (!is.null(run_only) && !grepl(run_only, targets$gene[i])) next
  tg <- targets[i]
  iv <- tryCatch(get_cis_iv(tg), error = function(e) { message(tg$gene, ": ", conditionMessage(e));
                                                        structure(list(), err = conditionMessage(e)) })
  if (!is.data.frame(iv)) {
    dt_iv_log[[tg$gene]] <- data.frame(gene = tg$gene, role = tg$role, exposure_id = tg$exposure_id,
      n_snps = 0, p_threshold = NA, min_F = NA, snps = paste("FAILED:", attr(iv, "err")))
    next
  }
  dt_iv_log[[tg$gene]] <- data.frame(gene = tg$gene, role = tg$role, exposure_id = tg$exposure_id,
    n_snps = nrow(iv), p_threshold = attr(iv, "p_threshold"), min_F = min(iv$F_snp),
    snps = paste(iv$SNP, collapse = ";"))
  ref <- data.frame(SNP = iv$SNP, chr = iv$chr.exposure, pos = iv$pos.exposure)
  for (o in dt_outcomes) {
    r <- tryCatch({
      h <- harmonise_data(iv, get_outcome(o, ref), action = 2) %>% filter(mr_keep)
      if (!nrow(h)) stop("no SNPs after harmonising")
      lead <- h[which.min(h$pval.exposure), ]
      wr <- mr(lead, method_list = "mr_wald_ratio")
      out <- data.frame(gene = tg$gene, role = tg$role, outcome = o, method = "Lead-SNP Wald ratio",
                        nsnp = 1, b = wr$b, se = wr$se, pval = wr$pval)
      if (nrow(h) >= 2) {
        civ <- tryCatch({
          mri <- dat_to_MRInput(h, get_correlations = TRUE)[[1]]
          fit <- MendelianRandomization::mr_ivw(mri, correl = TRUE)
          data.frame(gene = tg$gene, role = tg$role, outcome = o, method = "IVW (LD-correlated)",
                     nsnp = nrow(h), b = fit@Estimate, se = fit@StdError, pval = fit@Pvalue)
        }, error = function(e) { message(tg$gene, "/", o, " correlated IVW: ", conditionMessage(e)); NULL })
        out <- bind_rows(civ, out)
      }
      out
    }, error = function(e) { message(tg$gene, " / ", o, ": ", conditionMessage(e)); NULL })
    dt_rows[[paste(tg$gene, o)]] <- r
  }
}
dt_iv_tbl <- bind_rows(dt_iv_log); fwrite(dt_iv_tbl, sprintf("out/drugtarget_instruments%s.csv", if (is.null(run_only)) "" else paste0("_", run_only))); print(dt_iv_tbl)

# Estimates are per SD HIGHER RC (or LDL) via that gene. Drugs LOWER it, so the
# drug-relevant OR is exp(-b): "per SD lower ... via <gene>".
dt_tbl <- bind_rows(dt_rows) %>%
  mutate(or_per_SD_lower = exp(-b), lci = exp(-b - 1.96 * se), uci = exp(-b + 1.96 * se))
fwrite(dt_tbl, sprintf("out/drugtarget_mr%s.csv", if (is.null(run_only)) "" else paste0("_", run_only)))
print(dt_tbl %>% filter(method != "Lead-SNP Wald ratio" | nsnp == 1) %>%
        select(gene, outcome, method, nsnp, or_per_SD_lower, lci, uci, pval))
# Interpretation:
#  - CAD is the positive control: genuine RC-lowering targets should lower CAD risk.
#  - ~6 targets x 7 outcomes: treat as hypothesis-generating, or apply Bonferroni
#    across targets within each outcome (0.05/6).
#  - A cis signal can still reflect a neighbouring gene; colocalization (coloc) is
#    the next step for any target that looks interesting.


# ---- SECTION 11. Revision analyses (reviewer critique) ----------------------
# Run after Sections 0-5, 9 and 10 in the same R session (needs rc_iv, apoe_snps,
# outcomes, uv, iv_ref, exp_ids, fu_ids, fg_id, targets, get_outcome, run_mvmr_ids).
# Every sub-section writes its own CSV to out/ and can be rerun on its own.
# Install once if needed: install.packages(c("mr.raps", "coloc", "MendelianRandomization"))
need11 <- c("mr.raps", "coloc", "MendelianRandomization")
miss11 <- need11[!vapply(need11, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss11)) stop("Install first: install.packages(c(",
                         paste0('"', miss11, '"', collapse = ", "), "))")
set.seed(2026)
apoe_region <- function(chr, pos) chr == 19 & pos > 44.4e6 & pos < 46.5e6
fmt_or <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))

# ---- 11a. Metadata the reviewers asked for --------------------------------
# FinnGen case/control counts, CAD counts, and units of the RC GWAS -> Table 1.
meta <- as.data.table(with_retry(function()
  ieugwasr::gwasinfo(c(exp_ids[["RC"]], fg_id, fu_ids[["CAD"]], fu_ids[["TG_UKB"]], fu_ids[["LDL_UKB"]]))))
keep_cols <- intersect(c("id", "trait", "author", "year", "unit", "sample_size", "ncase",
                         "ncontrol", "population", "build", "note"), names(meta))
print(meta[, ..keep_cols]); fwrite(meta[, ..keep_cols], "out/rev_metadata.csv")
# LD between the APOE proxy pair (report r2 in Methods)
ld <- tryCatch(ieugwasr::ld_matrix(c("rs7412", "rs1065853"), pop = "EUR"),
               error = function(e) { message("LD lookup: ", conditionMessage(e)); NULL })
if (!is.null(ld)) { cat("r2 rs7412-rs1065853 (EUR):\n"); print(round(ld^2, 3)) }
# HERMES control counts are not in the summary files: take them from the HERMES
# README / Henry et al. 2025 Supplementary Data and add them to Table 1 by hand.

# ---- 11b. Robust univariable MR, MR-PRESSO outliers, leave-one-locus-out ----
loci_of <- function(h) {          # SNPs within 1 Mb = one locus
  o <- order(h$chr.exposure, h$pos.exposure); id <- integer(nrow(h)); k <- 0
  pc <- NA; pp <- NA
  for (i in o) {
    if (is.na(pc) || h$chr.exposure[i] != pc || h$pos.exposure[i] - pp > 1e6) k <- k + 1
    id[i] <- k; pc <- h$chr.exposure[i]; pp <- h$pos.exposure[i]
  }
  id
}
rob_rows <- list(); lolo_rows <- list(); presso_out <- list()
for (o in names(uv)) {
  f <- sprintf("out/harmonised_%s.csv", o); if (!file.exists(f)) next
  h <- as.data.frame(fread(f)); h <- h[h$mr_keep, ]
  # MR-RAPS (robust to weak instruments and idiosyncratic pleiotropy) + IVW for reference
  r1 <- tryCatch(mr(h, method_list = c("mr_ivw", "mr_raps")), error = function(e) {
          message(o, " MR-RAPS: ", conditionMessage(e)); mr(h, method_list = "mr_ivw") })
  r1 <- r1[, c("method", "nsnp", "b", "se", "pval")]
  # Contamination mixture (robust to a proportion of invalid instruments)
  cm <- tryCatch({
    fit <- MendelianRandomization::mr_conmix(MendelianRandomization::mr_input(
      bx = h$beta.exposure, bxse = h$se.exposure, by = h$beta.outcome, byse = h$se.outcome))
    data.frame(method = "Contamination mixture", nsnp = nrow(h), b = fit@Estimate,
               se = NA_real_, pval = fit@Pvalue, lci_b = min(fit@CILower), uci_b = max(fit@CIUpper))
  }, error = function(e) { message(o, " conmix: ", conditionMessage(e)); NULL })
  rr <- bind_rows(r1, cm)
  rr$lci_b <- ifelse(is.na(rr$se), rr$lci_b, rr$b - 1.96 * rr$se)
  rr$uci_b <- ifelse(is.na(rr$se), rr$uci_b, rr$b + 1.96 * rr$se)
  # I2 and I2_GX
  Q <- mr_heterogeneity(h, method_list = "mr_ivw")
  bx <- abs(h$beta.exposure); w <- 1 / h$se.exposure^2; mu <- sum(w * bx) / sum(w)
  Qx <- sum(w * (bx - mu)^2); I2GX <- (Qx - (nrow(h) - 1)) / Qx
  rr <- mutate(rr, outcome = o, or = exp(b), or_lci95 = exp(lci_b), or_uci95 = exp(uci_b),
               I2 = max(0, (Q$Q - Q$Q_df) / Q$Q), I2GX = I2GX)
  rob_rows[[o]] <- rr
  # MR-PRESSO with outlier identities and distortion test
  presso_out[[o]] <- tryCatch({
    pr <- MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
            SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE,
            DISTORTIONtest = TRUE, data = h, NbDistribution = 5000, SignifThreshold = 0.05)
    idx <- pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
    mm <- pr$`Main MR results`
    data.frame(outcome = o,
      global_p = as.character(pr$`MR-PRESSO results`$`Global Test`$Pvalue),
      n_outliers = if (is.numeric(idx)) length(idx) else 0,
      outliers = if (is.numeric(idx)) paste(h$SNP[idx], collapse = ";") else "",
      corrected_or = if (nrow(mm) > 1 && !is.na(mm$`Causal Estimate`[2]))
                       fmt_or(mm$`Causal Estimate`[2], mm$Sd[2]) else NA,
      distortion_p = tryCatch(as.character(pr$`MR-PRESSO results`$`Distortion Test`$Pvalue),
                              error = function(e) NA))
  }, error = function(e) { message(o, " MR-PRESSO: ", conditionMessage(e)); NULL })
  # Leave-one-locus-out IVW
  h$locus <- loci_of(h)
  for (L in unique(h$locus)) {
    r <- mr(h[h$locus != L, ], method_list = "mr_ivw")
    lolo_rows[[paste(o, L)]] <- data.frame(outcome = o, locus = L,
      snps_removed = paste(h$SNP[h$locus == L], collapse = ";"),
      chr = h$chr.exposure[h$locus == L][1], b = r$b, se = r$se,
      or = exp(r$b), or_lci95 = exp(r$b - 1.96 * r$se), or_uci95 = exp(r$b + 1.96 * r$se))
  }
}
rob_tbl <- bind_rows(rob_rows); fwrite(rob_tbl, "out/rev_robust_uvmr.csv")
fwrite(bind_rows(presso_out), "out/rev_mrpresso_outliers.csv")
fwrite(bind_rows(lolo_rows), "out/rev_leave_one_locus_out.csv")
print(select(rob_tbl, outcome, method, nsnp, or, or_lci95, or_uci95, pval, I2, I2GX))
print(bind_rows(presso_out))

# ---- 11c. Mediation: Monte Carlo CIs, product and difference methods -------
# Both methods, with and without APOE variants, for CAD and for myocardial infarction.
med_mc <- function(a, sa, b, sb, tot, stot, dir, sdir, n = 1e6) {
  A <- rnorm(n, a, sa); B <- rnorm(n, b, sb); Tt <- rnorm(n, tot, stot); D <- rnorm(n, dir, sdir)
  q <- function(x) quantile(x, c(.025, .975), na.rm = TRUE)
  ind <- A * B
  data.frame(indirect_or = exp(a * b), indirect_lci = exp(q(ind))[1], indirect_uci = exp(q(ind))[2],
             prop_product = a * b / tot, prop_product_lci = q(ind / Tt)[1], prop_product_uci = q(ind / Tt)[2],
             prop_difference = (tot - dir) / tot, prop_diff_lci = q((Tt - D) / Tt)[1],
             prop_diff_uci = q((Tt - D) / Tt)[2], row.names = NULL)
}
# Find a myocardial infarction GWAS on OpenGWAS. Prefer a large European study;
# avoid FinnGen-only studies (overlap with the FinnGen validation outcome).
allinfo <- as.data.table(with_retry(function() ieugwasr::gwasinfo()))
mi_cand <- allinfo[grepl("myocardial infarction", trait, ignore.case = TRUE) &
                   grepl("European", population) & !grepl("^finn-", id) & !is.na(ncase)][order(-ncase)]
print(head(mi_cand[, .(id, trait, author, year, ncase, ncontrol)], 10))
mi_id <- mi_cand$id[1]      # <-- change to another ID from the list above if preferred
cat("Using MI GWAS:", mi_id, "\n")

mediators <- c(CAD = fu_ids[["CAD"]], MI = mi_id)
# MVMR helper that can drop the APOE region
run_mvmr_drop <- function(ids, label, out_name, drop_apoe = FALSE) {
  ex <- with_retry(function()
    mv_extract_exposures(ids, pval_threshold = 5e-8, clump_r2 = 0.001, clump_kb = 10000))
  if (drop_apoe) {
    pos <- as.data.table(with_retry(function() ieugwasr::variants_rsid(unique(ex$SNP))))
    bad <- pos[apoe_region(as.numeric(chr), as.numeric(pos)), name]
    ex <- ex[!ex$SNP %in% bad, ]
  }
  ref <- data.frame(SNP = unique(ex$SNP), chr = NA, pos = NA)
  h <- mv_harmonise_data(ex, get_outcome(out_name, ref))
  res <- mv_multiple(h, plots = FALSE)$result
  fm <- format_mvmr(BXGs = h$exposure_beta, BYG = h$outcome_beta, seBXGs = h$exposure_se,
                    seBYG = h$outcome_se, RSID = rownames(h$exposure_beta))
  condF <- setNames(as.numeric(strength_mvmr(fm, gencov = 0)), colnames(h$exposure_beta))
  mutate(res, model = label, outcome = out_name, conditional_F = unname(condF[id.exposure]),
         Q_pval = pleiotropy_mvmr(fm, gencov = 0)$Qpval)
}
med_rows <- list(); med_mv <- list()
for (mname in names(mediators)) for (noapoe in c(FALSE, TRUE)) {
  mid <- mediators[[mname]]; tag <- paste0(mname, if (noapoe) "_noAPOE" else "")
  # Step 1: RC -> mediator
  mo <- with_retry(function() extract_outcome_data(rc_iv$SNP, mid))
  h1 <- harmonise_data(rc_iv, mo, action = 2) %>% filter(mr_keep)
  if (noapoe) h1 <- filter(h1, !SNP %in% apoe_snps)
  s1 <- filter(mr(h1, method_list = "mr_ivw"), method == "Inverse variance weighted")
  for (o in intersect(c("HF_HERMES", "niHF_HERMES", fg_id), c(names(uv), fg_id))) {
    r <- tryCatch({
      mv <- run_mvmr_drop(c(exp_ids[["RC"]], mid), paste0("RC_", tag), o, drop_apoe = noapoe)
      med_mv[[paste(tag, o)]] <- mv
      st2 <- mv[mv$id.exposure == mid, ]; dir <- mv[mv$id.exposure == exp_ids[["RC"]], ]
      # total effect from the matching univariable analysis
      ht <- if (o %in% names(uv)) as.data.frame(fread(sprintf("out/harmonised_%s.csv", o))) else
              harmonise_data(rc_iv, get_outcome(o, iv_ref), action = 2)
      ht <- ht[ht$mr_keep, ]; if (noapoe) ht <- ht[!ht$SNP %in% apoe_snps, ]
      tot <- filter(mr(ht, method_list = "mr_ivw"), method == "Inverse variance weighted")
      cbind(data.frame(mediator = mname, apoe_excluded = noapoe, outcome = o,
                       step1_or = fmt_or(s1$b, s1$se), step2_or = fmt_or(st2$b, st2$se),
                       total_or = fmt_or(tot$b, tot$se), direct_or = fmt_or(dir$b, dir$se),
                       condF_RC = dir$conditional_F, condF_mediator = st2$conditional_F),
            med_mc(s1$b, s1$se, st2$b, st2$se, tot$b, tot$se, dir$b, dir$se))
    }, error = function(e) { message(tag, " / ", o, ": ", conditionMessage(e)); NULL })
    med_rows[[paste(tag, o)]] <- r
  }
}
med_rev <- bind_rows(med_rows); fwrite(med_rev, "out/rev_mediation_MC.csv")
fwrite(bind_rows(med_mv), "out/rev_mediation_mvmr.csv"); print(med_rev)
# Note: proportion mediated is only interpretable where the total effect is clearly
# non-zero (all-cause HF). CIs assume independent estimation errors.

# ---- 11d. Covariance-aware MVMR: conditional F, Q and Q-minimization ---------
# The lipid GWAS share participants, so SNP-exposure errors are correlated. We
# estimate the phenotypic correlation from z-scores at null SNPs (|z| < 1.96 in
# both traits) at ~3,000 random common SNPs taken from the HERMES file.
hf_file <- outcomes[["HF_HERMES"]]$file
hf_all <- fread(hf_file, select = detect_cols(hf_file)$snp)
rs_pool <- sample(unique(grep("^rs[0-9]+$", hf_all[[1]], value = TRUE)), 3000); rm(hf_all)
get_z <- function(id) {
  ch <- split(rs_pool, ceiling(seq_along(rs_pool) / 500))
  z <- rbindlist(lapply(ch, function(s) as.data.table(with_retry(function()
         ieugwasr::associations(s, id, proxies = 0)))), fill = TRUE)
  z[, .(rsid, ea, z = beta / se)][!duplicated(rsid)]
}
pcor_of <- function(ids) {
  zs <- lapply(ids, get_z); P <- diag(length(ids)); dimnames(P) <- list(ids, ids)
  for (i in seq_along(ids)) for (j in seq_along(ids)) if (i < j) {
    m <- merge(zs[[i]], zs[[j]], by = "rsid")[ea.x == ea.y & abs(z.x) < 1.96 & abs(z.y) < 1.96]
    P[i, j] <- P[j, i] <- cor(m$z.x, m$z.y)
  }
  P
}
mv_robust <- function(ids, label, out_name) {
  ex <- with_retry(function()
    mv_extract_exposures(ids, pval_threshold = 5e-8, clump_r2 = 0.001, clump_kb = 10000))
  h <- mv_harmonise_data(ex, get_outcome(out_name, data.frame(SNP = unique(ex$SNP), chr = NA, pos = NA)))
  fm <- format_mvmr(BXGs = h$exposure_beta, BYG = h$outcome_beta, seBXGs = h$exposure_se,
                    seBYG = h$outcome_se, RSID = rownames(h$exposure_beta))
  P <- pcor_of(colnames(h$exposure_beta))
  gc <- phenocov_mvmr(P, h$exposure_se)
  F_cov <- as.numeric(strength_mvmr(fm, gencov = gc))
  Q_cov <- pleiotropy_mvmr(fm, gencov = gc)
  qh <- tryCatch(qhet_mvmr(fm, pcor = P, CI = TRUE, iterations = 1000),
                 error = function(e) { message(label, " qhet: ", conditionMessage(e)); NULL })
  out <- data.frame(model = label, outcome = out_name, exposure = colnames(h$exposure_beta),
                    nsnp = nrow(h$exposure_beta), conditional_F_cov = F_cov,
                    Q_cov_pval = Q_cov$Qpval)
  if (!is.null(qh)) {
    qh <- as.data.frame(qh)
    out$qhet_or <- exp(qh[[1]])
    if (ncol(qh) >= 3) { out$qhet_lci <- exp(qh[[2]]); out$qhet_uci <- exp(qh[[3]]) }
  }
  list(tab = out, pcor = P)
}
rob_models <- list(
  RC_ApoB = exp_ids[c("RC", "ApoB")], RC_LDL = exp_ids[c("RC", "LDL")],
  RC_TG = exp_ids[c("RC", "TG")], RC_LDL_ApoB = exp_ids[c("RC", "LDL", "ApoB")])
mvr <- list()
for (m in names(rob_models))
  mvr[[m]] <- tryCatch(mv_robust(unname(rob_models[[m]]), m, "HF_HERMES"),
                       error = function(e) { message(m, ": ", conditionMessage(e)); NULL })
mvr_tbl <- bind_rows(lapply(Filter(Negate(is.null), mvr), `[[`, "tab"))
fwrite(mvr_tbl, "out/rev_mvmr_covariance_qhet.csv"); print(mvr_tbl)
for (m in names(mvr)) if (!is.null(mvr[[m]])) { cat("\n", m, "phenotypic correlation\n"); print(round(mvr[[m]]$pcor, 2)) }

# ---- 11e. Colocalization at drug-target loci (coloc ABF) -------------------
# Exposure: TG (ieu-b-111) for LPL, APOA5-APOC3, ANGPTL3, ANGPTL4; LDL-C (ieu-b-110)
# for PCSK9, HMGCR. Outcomes: CAD (OpenGWAS) and all-cause HF (HERMES local file).
# s = proportion of cases; HERMES controls are not in the file, so s is approximate
# (check it against the HERMES README and edit).
s_cc <- c(CAD = 122733 / (122733 + 424528), HF_HERMES = 0.10)
co_targets <- targets[grepl("_TGscaled$", gene) | gene %in% c("PCSK9", "HMGCR")]
co_window <- 2.5e5    # +/- 250 kb around each gene
hf_cols <- detect_cols(hf_file)
hf_dt <- fread(hf_file, select = unique(na.omit(c(hf_cols$snp, hf_cols$chr, hf_cols$pos, hf_cols$beta,
                                                  hf_cols$se, hf_cols$ea, hf_cols$oa))))
setnames(hf_dt, c(hf_cols$snp, hf_cols$chr, hf_cols$pos, hf_cols$beta, hf_cols$se, hf_cols$ea, hf_cols$oa),
         c("rsid", "chr", "pos", "beta", "se", "ea", "oa"), skip_absent = TRUE)
hf_dt[, chr := as.numeric(sub("^chr", "", chr))]
co_rows <- list()
for (i in seq_len(nrow(co_targets))) {
  tg <- co_targets[i]; lo <- max(1, tg$start - co_window); hi <- tg$end + co_window
  reg <- sprintf("%d:%d-%d", tg$chr, lo, hi)
  ex <- as.data.table(with_retry(function() ieugwasr::associations(reg, tg$exposure_id)))
  ex <- ex[grepl("^rs", rsid) & is.finite(beta) & se > 0][!duplicated(rsid)]
  outs <- list(
    CAD = as.data.table(with_retry(function() ieugwasr::associations(reg, fu_ids[["CAD"]])))[
            , .(rsid, beta, se, ea, oa = nea)],
    HF_HERMES = hf_dt[chr == tg$chr & pos >= lo & pos <= hi, .(rsid, beta, se, ea = toupper(ea), oa = toupper(oa))])
  for (on in names(outs)) {
    od <- outs[[on]][grepl("^rs", rsid) & is.finite(beta) & se > 0][!duplicated(rsid)]
    m <- merge(ex[, .(rsid, bx = beta, sx = se, ea_x = toupper(ea), nea_x = toupper(nea), n)],
               od[, .(rsid, by = beta, sy = se, ea_y = toupper(ea), oa_y = toupper(oa))], by = "rsid")
    m <- m[(ea_x == ea_y & nea_x == oa_y) | (ea_x == oa_y & nea_x == ea_y)]
    m[ea_x != ea_y, by := -by]
    if (nrow(m) < 50) { message(tg$gene, "/", on, ": only ", nrow(m), " shared SNPs, skipped"); next }
    res <- tryCatch(coloc::coloc.abf(
      dataset1 = list(beta = m$bx, varbeta = m$sx^2, snp = m$rsid, type = "quant",
                      N = max(m$n, na.rm = TRUE), sdY = 1),
      dataset2 = list(beta = m$by, varbeta = m$sy^2, snp = m$rsid, type = "cc", s = s_cc[[on]])),
      error = function(e) { message(tg$gene, "/", on, ": ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    pp <- res$summary
    co_rows[[paste(tg$gene, on)]] <- data.frame(gene = tg$gene, exposure = tg$exposure_id, outcome = on,
      nsnps = pp[["nsnps"]], PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]], PP.H2 = pp[["PP.H2.abf"]],
      PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]],
      top_shared_snp = res$results$snp[which.max(res$results$SNP.PP.H4)])
  }
}
co_tbl <- bind_rows(co_rows); fwrite(co_tbl, "out/rev_coloc.csv"); print(co_tbl)
rm(hf_dt); gc()
# Read: PP.H4 > 0.8 = shared causal variant; PP.H3 high = distinct variants.
# Low PP.H4 with high PP.H1 often just means the outcome GWAS lacks power at the locus.
# Multiple signals (e.g. APOA5-APOC3): consider coloc::coloc.susie with an LD matrix.

# ---- 11f. FinnGen latest release (GRCh38, matched by rsID) ------------------
# 1) Download the all-cause HF summary statistics from the FinnGen public release
#    page (https://www.finngen.fi/en/access_results), endpoint I9_HEARTFAIL (or
#    I9_HEARTFAIL_ALLCAUSE), and save as 02_outcomes/finngen_R12_I9_HEARTFAIL.gz
# 2) Rerun Sections 1, 4 and 5: the file is picked up as HF_FinnGenR12.
# 3) Then run the lines below for the APOE comparison the reviewers requested.
if ("HF_FinnGenR12" %in% names(uv)) {
  hr <- as.data.frame(fread("out/harmonised_HF_FinnGenR12.csv")); hr <- hr[hr$mr_keep, ]
  hh <- as.data.frame(fread("out/harmonised_HF_HERMES.csv"));     hh <- hh[hh$mr_keep, ]
  cmp <- merge(hh[, c("SNP", "beta.exposure", "beta.outcome", "se.outcome", "eaf.outcome")],
               hr[, c("SNP", "beta.outcome", "se.outcome", "eaf.outcome")], by = "SNP",
               suffixes = c(".HERMES", ".FinnGen"))
  cmp$apoe <- cmp$SNP %in% apoe_snps
  cmp$wald_HERMES  <- cmp$beta.outcome.HERMES / cmp$beta.exposure
  cmp$wald_FinnGen <- cmp$beta.outcome.FinnGen / cmp$beta.exposure
  fwrite(cmp, "out/rev_finngen_vs_hermes_snp_effects.csv")
  print(cmp[cmp$apoe, ])          # APOE-region effects and allele frequencies side by side
} else message("FinnGen R12 file not loaded yet: see steps 1-2 above.")

cat("\nSection 11 done. Send me the out/rev_*.csv files.\n")


# ---- SECTION 8. Session record ---------------------------------------------
writeLines(capture.output(sessionInfo()), "out/sessionInfo.txt")
cat("\nDone. Results are in", file.path(getwd(), "out"), "\n")
