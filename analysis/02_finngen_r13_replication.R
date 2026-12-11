# ---- SECTION 12. Replication in the latest FinnGen release (run after Sections 1-11) ----
# Why: Zhong et al. (Sci Rep 2024) used the same RC GWAS (met-d-Remnant_C) with FinnGen R10
# I9_HEARTFAIL_EXMORE (29,672 cases) and found OR 1.09 (1.01-1.17). Our FinnGen R5 estimate
# (13,087 cases) was null. FinnGen R10+ is not on OpenGWAS, so read the public file directly.
#
# 1. File: https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_I9_HEARTFAIL.gz
#    Same phenotype (I9_HEARTFAIL) as the R5 analysis, so this is a like-for-like update.
#    The file is GRCh38, so we match on rsID, not position.
# 2. Set the path below and run.

library(data.table); library(dplyr); library(TwoSampleMR)

fg_file  <- "~/Downloads/finngen_R13_I9_HEARTFAIL.gz"   # FinnGen R13, 41,591 cases / 458,595 controls
fg_label <- "FinnGen_R13_HF"

rc_iv <- fread("out/rc_instruments.csv")              # 55 RC instruments from Section 2
apoe_region <- function(chr, pos) chr == 19 & pos >= 44.4e6 & pos <= 46.5e6

fg <- fread(cmd = sprintf("gzip -dc %s", fg_file),
            select = c("rsids", "ref", "alt", "beta", "sebeta", "pval", "af_alt"))
fg <- fg[rsids %in% rc_iv$SNP]
out <- format_data(as.data.frame(fg), type = "outcome", snp_col = "rsids",
                   beta_col = "beta", se_col = "sebeta", pval_col = "pval",
                   eaf_col = "af_alt", effect_allele_col = "alt", other_allele_col = "ref")
out$outcome <- fg_label; out$id.outcome <- fg_label
cat("RC instruments found in FinnGen file:", nrow(out), "of", nrow(rc_iv), "\n")

h  <- harmonise_data(rc_iv, out, action = 2) %>% filter(mr_keep)
h_noapoe <- h[!apoe_region(h$chr.exposure, h$pos.exposure), ]

res <- bind_rows(
  mr(h,        method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")),
  mr(h_noapoe, method_list = c("mr_ivw", "mr_weighted_median")) %>% mutate(method = paste(method, "(no APOE)"))
)
res <- generate_odds_ratios(res)
print(res[, c("method", "nsnp", "or", "or_lci95", "or_uci95", "pval")])
print(mr_heterogeneity(h)); print(mr_pleiotropy_test(h))
fwrite(res, sprintf("out/%s_uvmr.csv", fg_label))

# Difference from HERMES (independent-samples z; conservative if FinnGen contributes to HERMES)
hermes <- fread("out/uvmr_results.csv")[outcome == "HF_HERMES" & method == "Inverse variance weighted"]
fgivw  <- res[res$method == "Inverse variance weighted", ]
z <- (hermes$b - fgivw$b) / sqrt(hermes$se^2 + fgivw$se^2)
cat(sprintf("HERMES vs %s: z = %.2f, P = %.3f\n", fg_label, z, 2 * pnorm(-abs(z))))

# Steiger directionality for HERMES (reported in the revised manuscript; reproduce here)
hh <- fread("out/harmonised_HF_HERMES.csv")[mr_keep == TRUE]
hh$samplesize.outcome <- 1.7e6; hh$ncase.outcome <- 139533; hh$ncontrol.outcome <- 1.7e6 - 139533
hh$units.outcome <- "log odds"; hh$prevalence.outcome <- 0.02
hh$units.exposure <- "SD"
st <- steiger_filtering(as.data.frame(hh))
cat("Instruments in the expected direction (Steiger):", sum(st$steiger_dir), "of", nrow(st), "\n")
fwrite(st[, c("SNP", "rsq.exposure", "rsq.outcome", "steiger_dir", "steiger_pval")],
       "out/uvmr_steiger.csv")
