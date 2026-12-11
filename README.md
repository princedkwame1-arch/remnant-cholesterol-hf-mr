# Remnant cholesterol and heart failure: Mendelian randomization

Analysis code and summary-level results for:

> Remnant Cholesterol and Heart Failure: Disentangling Coronary and Nonischemic Pathways Through Mendelian Randomization. *Journal of Cardiac Failure* (submitted).

Two-sample Mendelian randomization (MR) of genetically predicted remnant cholesterol (RC) on all-cause, nonischemic and LVEF-defined heart failure (HF). It includes:

- mediation through coronary artery disease (CAD) and myocardial infarction (MI);
- multivariable MR with LDL-C, ApoB and triglycerides;
- cis-MR of lipid-modifying drug targets with colocalization;
- external validation in FinnGen.

All inputs are publicly available GWAS summary statistics. No individual-level data are used or shared.

## Repository contents

| Path | Contents |
|---|---|
| `analysis/01_rc_hf_mr_main.R` | Main pipeline, Sections 0–11. Covers instruments, univariable MR, the subtype difference test, multivariable MR, CAD/MI mediation, FinnGen release 5 analyses, drug-target MR, and the revision analyses: robust MR, MR-PRESSO, leave-one-locus-out, covariance-adjusted MVMR, Monte Carlo mediation and colocalization. |
| `analysis/02_finngen_r13_replication.R` | External validation in FinnGen release 13, plus Steiger directionality. |
| `results/` | Output tables from the runs reported in the manuscript (CSV), and univariable MR diagnostic plots (PDF). |
| `sessionInfo.txt` | R and package versions used. |

## Data sources

| Trait | Source | Access |
|---|---|---|
| Remnant cholesterol, LDL-C, ApoB, TG (NMR; N = 115,078) | UK Biobank NMR GWAS (Borges et al., BMC Med 2022) | OpenGWAS `met-d-Remnant_C`, `met-d-LDL_C`, `met-d-ApoB`, `met-d-Total_TG` |
| LDL-C, ApoB, TG (clinical chemistry) | UK Biobank (Richardson et al., PLoS Med 2020) | OpenGWAS `ieu-b-110`, `ieu-b-108`, `ieu-b-111` |
| All-cause, nonischemic, ni-HFrEF, ni-HFpEF HF | HERMES Consortium (Henry et al., Nat Genet 2025) | Cardiovascular Disease Knowledge Portal, https://cvd.hugeamp.org |
| All-cause HF, validation | FinnGen release 13 (`I9_HEARTFAIL`; 41,591 cases, 458,595 controls) | https://www.finngen.fi/en/access_results |
| All-cause HF, mediation and drug targets | FinnGen release 5 | OpenGWAS `finn-b-I9_HEARTFAIL` |
| CAD | CARDIoGRAMplusC4D + UK Biobank (van der Harst & Verweij, Circ Res 2018) | OpenGWAS `ebi-a-GCST005195` |
| MI | UK Biobank + FinnGen (Sakaue et al., Nat Genet 2021) | OpenGWAS `ebi-a-GCST90018877` |

HERMES and FinnGen summary statistics are not redistributed here. Download them from the sources above under their own terms. Harmonised per-SNP outcome files are written to `out/` when you run the code, and are excluded from this repository.

## How to run

1. Install R ≥ 4.5 and the packages TwoSampleMR, ieugwasr, MVMR, MRPRESSO, MendelianRandomization, coloc, data.table and dplyr. `sessionInfo.txt` lists the versions used.
2. Get an OpenGWAS token at https://api.opengwas.io. Add `OPENGWAS_JWT=<token>` to `~/.Renviron` and restart R. **Never commit the token.**
3. Download the four HERMES European-ancestry files into `02_outcomes/`, and set their names in Section 1 of the main script.
4. Set `proj` in Section 0 to your project folder. Then run `01_rc_hf_mr_main.R` one section at a time. Results are written to `out/`.
5. Download `finngen_R13_I9_HEARTFAIL.gz` into `~/Downloads`, then run `02_finngen_r13_replication.R`.

The random seed is fixed (`set.seed(2026)`). Monte Carlo mediation (1,000,000 draws) and bootstrap Q-minimization CIs (1,000 iterations) use this seed.

## Map from results files to manuscript

| Manuscript item | File(s) in `results/` |
|---|---|
| Univariable MR, all methods (Figure 2; Tables S2–S3) | `uvmr_results.csv`, `uvmr_heterogeneity.csv`, `uvmr_egger_intercept.csv`, `uvmr_mrpresso.csv` |
| Instruments (Table S1) | `rc_instruments.csv` |
| LVEF subtype difference test (Table S6) | `subtype_difference_tests.csv` |
| Multivariable MR (Table 2; Table S4) | `mvmr_results.csv`, `mvmr_followup_results.csv` |
| Mediation through CAD and MI (Figure 3; Tables S5, S12) | `mediation_step1_RC_to_CAD.csv`, `rev_mediation_MC.csv`, `rev_mediation_mvmr.csv` |
| Leave-one-locus-out (Table S9) | `rev_leave_one_locus_out.csv` |
| Drug-target MR (Figure 4; Tables S7, S8, S10) | `drugtarget_*.csv` |
| Colocalization (Table S14) | `rev_coloc.csv` |
| Robust MR and MR-PRESSO outliers (Table S11) | `rev_robust_uvmr.csv`, `rev_mrpresso_outliers.csv` |
| Covariance-adjusted MVMR and Q-minimization (Table S13) | `rev_mvmr_covariance_qhet.csv` |
| Steiger directionality | `uvmr_steiger.csv` |
| FinnGen validation | `finngen_r13_uvmr.csv` (release 13), `finngen_uvmr.csv` and `finngen_mvmr_RC_CAD.csv` (release 5) |
| Univariable diagnostic plots (Figures S1–S4) | `uvmr_plots_*.pdf` |

## License

Code: MIT License (see `LICENSE`). Results tables are derived from public summary statistics; cite the original GWAS when reusing them.

## Citation

If you use this code, please cite the article (citation will be added on publication) and the original GWAS listed above. Acknowledge FinnGen with: "We want to acknowledge the participants and investigators of the FinnGen study."
