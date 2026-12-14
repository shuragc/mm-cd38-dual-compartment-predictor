# Dual-Compartment Multi-Omics Prediction of Anti-CD38 Efficacy in Multiple Myeloma

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/doi/10.5281%2Fzenodo.25172923.svg)](https://doi.org/10.5281/zenodo.25172923)

Reproducible analysis pipeline, 20 mechanistically anchored dual-compartment gene modules, multi-cohort validation results (`Fig1`–`Fig9`), and standalone clinical decision support tool for predicting **Daratumumab** and **Isatuximab** efficacy and resistance in Multiple Myeloma (MM).

## Study Highlights

Across **8 independent MM clinical cohorts** + **1 causal perturbation reference** (**2,394 bulk/microarray biopsies**, **151,639 single bone marrow cells** including 35-plex surface CITE-seq ADT, **817 WES**, **727 FISH**, and **2,471 MD5-verified *ex vivo* EMMA pharmacosensitivity assays**):

1. **Baseline CD38 Target Paradox:** Neither baseline `CD38` mRNA (`S-BSST2098` nested CV AUROC = 0.426; `KYDAR` external AUROC = 0.660, *P* = 0.228; *ex vivo* daratumumab *ρ* = 0.011) nor malignant plasma cell surface CD38 protein density (mean ADT 6.304 vs 6.301, *P* = 0.852) predicts primary clinical response.
2. **Post-Transcriptional NK Surface CD16 (FcγRIIIa) Shedding:** Across 85,091 single BM cells (IFM2017-03, *n* = 21), `NK_pct_CD16hi` is the #1 microenvironmental determinant of response (CR 61.3% vs NR 28.2%, AUROC = **0.927**, *P* = 0.00038, **FDR = 0.0258**; LOPOCV = **0.873**) despite unchanged NK `FCGR3A` mRNA (AUROC = 0.49).
3. **Cellular Resolution of Compartment-Shift Simpson's Paradox:** `NFKB2`/`RELB` and `NFkB34` invert direction between purified MMPCs (NR-enriched, AUC 0.00–0.19) and infiltrating lymphocytes (CR-enriched, AUC 0.51–0.63), causing naïve cross-compartment transfer to fail (AUROC = 0.104) and mandating automated lineage-purity routing (`Delta_Purity`).
4. **Zero-Shot Dual-Compartment Synergy & External Trial Generalization:**
   - **IFM2017-03 Paired Dual CITE-seq (*n* = 14):** Zero-shot Tumor + BME fusion AUROC = **0.958** (*P* = 0.0027; Tier 1 CR 80% vs Tier 3 0%).
   - **KYDAR External Dara-KRd Trial (*n* = 28):** Zero-shot `EZH2/PRC2` (`q90` AUROC = **0.918**, FDR = 0.0080), `1q+/FOXM1` (`q90` AUROC = **0.878**), Unified Score (**0.857–0.884**), and cross-continental IFM-to-KYDAR transfer (**0.823**, *P* = 0.0101).
   - **Rotterdam External BM NK (*n* = 24, 36,752 cells):** Cytotoxic `CD56dim` NK depletion AUROC = **1.000** (FDR = 0.0013); **42.1% (8/19)** untreated NDMM patients display baseline ADCC collapse orthogonal to cytogenetic risk.
   - **Moffitt Tri-Modal (*n* = 708):** FISH `1q21+` → `1q+/FOXM1` (AUROC = **0.750**, *P* < 10⁻¹⁶), `t(4;14)` → `CDC` (*d* = +0.934), `t(11;14)` → `UPR/KYDAR` (*d* = +0.503), somatic `KDM6A` mutation → `EZH2/PRC2` (*d* = +0.943, FDR = 0.019), and *ex vivo* `CD47`/`BCL2` resistance with drug-specificity flips (`Venetoclax`, `Panobinostat`, `DARA+BTZ` 45.2%, `DARA+Selinexor` 50.7%).

## Quickstart: Clinical Scoring Engine & Interactive Decision Tool

- **Interactive Browser Dashboard (Offline, Zero Server):** Open [`results/CD38_DualCompartment_Clinical_Decision_Tool.html`](results/CD38_DualCompartment_Clinical_Decision_Tool.html) directly in any modern browser.
- **Reproducible R CLI Scorer:**
  ```powershell
  # Run 4-cohort validation self-test (139 patients)
  Rscript scripts/14_cd38_dual_compartment_scorer.R --demo

  # Score a new log2 expression matrix (genes in column 1, samples in columns 2..N)
  Rscript scripts/14_cd38_dual_compartment_scorer.R --input expr_log2.csv --out decision_report.csv
  ```

## Repository Structure

- `scripts/01`–`scripts/14`: Complete reproducible R and PowerShell analysis scripts (data curation, `ssGSEA`/`UCell` scoring, nested CV, LOPOCV, `tmerge` + IPTW Cox interaction, 3 external validations, figure generation, and clinical decision engine).
- `results/features/`: Curated 20 gene modules (`all_cd38_gene_modules.json`) and univariate/genomic/longitudinal statistical tables (Tables S1–S18).
- `results/models/`: Cross-validation, external validation, and Cox survival benchmark tables.
- `results/figures/`: All 9 publication-ready figures (`Fig1`–`Fig9`, 300 DPI PNG + vector PDF).
- `results/clinical_tool/`: Frozen multi-cohort reference parameters (`frozen_reference_params.json`) and 139 validated patient decision reports.
- `03_Manuscript_Draft_CD38_MultiOmics_MM.md`: Full manuscript draft with 9 main figure legends and 18 supplementary table references.

*Note: Raw third-party multi-omics datasets (>7 GB) are excluded from this repository and are publicly accessible under their original accessions (`S-BSST2098`, `GSE161195`, `GSE181277`, `GSE279782`, `GSE24080`, `GSE19784`, `GSE9782`, Mendeley `10.17632/vgcn99jrdh.1`, Synapse `10.7303/syn53254572`, and GDC `MMRF-COMMPASS`).*

## Authors & Correspondence

- **Authors:** Chao Guo (ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594)), Ya-yue Gao, Zhen-ling Li
- **Affiliation:** Department of Hematology, China-Japan Friendship Hospital
- **Corresponding Author:** Chao Guo ([guochao@cjfh.org.cn](mailto:guochao@cjfh.org.cn))
- **Funding:** Not applicable.
- **Conflict of Interest:** No conflict of interest was reported.

## Citation

> Guo C, Gao Y-y, Li Z-l. *Dual-Compartment Multi-Omics Prediction of Anti-CD38 Efficacy in Multiple Myeloma* (v1.0.0). Zenodo; 2026. https://doi.org/10.5281/zenodo.25172923

## License

This repository is licensed under the **MIT License**. See [LICENSE](LICENSE) for details.
