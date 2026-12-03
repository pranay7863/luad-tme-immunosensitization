# Patient-Stratified Immuno-Sensitization, Translational Escape Switches, and Multi-Cell Microenvironment Reprogramming in Human Lung Adenocarcinoma

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24782920.svg)](https://doi.org/10.5281/zenodo.24782920)
[![Preprint PDF](https://img.shields.io/badge/Preprint-PDF%20(4%20pages)-b31b1b.svg)](paper/preprint.pdf)
[![Prior Audit DOI](https://img.shields.io/badge/Prior%20Audit%20DOI-10.5281%2Fzenodo.24750051-blue.svg)](https://doi.org/10.5281/zenodo.24750051)
[![License: Apache 2.0 / CC BY 4.0](https://img.shields.io/badge/License-Apache%202.0%20%2F%20CC%20BY%204.0-green.svg)](LICENSE)
[![Cohort](https://img.shields.io/badge/Cohort-HTAN%20MSK%20LUAD%20(82%2C991%20cells)-purple.svg)](https://doi.org/10.1038/s41590-023-01504-2)

**Author:** Pranay Nitin Mane — *Stylomo AI Technologies Private Limited* (`hello@stylomo.com` | [stylomo.com](https://stylomo.com))  
**Date:** December 3, 2026 | **Release:** `v1.0.0`

---

## Overview

Preclinical immuno-oncology screens rely heavily on immortalized cell lines (such as A549), yet candidate immuno-sensitizers frequently fail in human tumors due to inter-patient heterogeneity, adaptive checkpoint induction, and stromal/myeloid suppression. Operating strictly inside the verified pharmacological operating envelope of Google DeepMind's **`google/cellgemma-e4b`** established in our prior 665-simulation audit ([DOI: 10.5281/zenodo.24750051](https://doi.org/10.5281/zenodo.24750051)), we executed a **192-simulation multi-compartment translational discovery study** across **8 clinically staged human lung adenocarcinoma (LUAD) patients** (`Stage IIB–IV`, Primary & Metastatic, Naive & Treated; Memorial Sloan Kettering HTAN cohort, *Nature Immunology* 2023, `82,991` cells, `23` donors).

Every regime was vetted through a **40-run Stage 0 biological gate** (pruning winner-take-all 2-drug small-molecule prompts and degenerate cancer-drug transfers onto primary `CD8+` T cells before scaling) and calibrated against an **`Aspirin` negative-control specificity audit** (excluding an unbalanced `Up/Down = 3.1–4.7` drift mode shared by `Decitabine` and `Pravastatin`), then orthogonally anchored with **ChEMBL** normalized bioactivity, **Open Targets** human genetics, **OpenAlex** novelty audits, **ClinicalTrials.gov**, and experimental **RCSB PDB** crystal structures (`4G5J`, `7JUR`, `8VB5`, `3CCW`, `1OVL`).

---

## Key Biological Discoveries

| Discovery Axis | Exact Quantitative Result (Real Human MSK LUAD Patients) | Translational / Mechanistic Implication |
| :--- | :--- | :--- |
| **1. Clean Type-I IFN / MHC-I / TGF-β–SMAD3 Leads** | **`Binimetinib`** (`MEK1/2i`): `+IFITM3` `8/8` (`p=0.0001`), `+IFITM1` `6/8` (`p=0.003`), `+ISG15` `6/8`, `+B2M`/`+HLA-A/B` `5/8`, **unique `-SMAD3` `4/8` vs. `0/120` (`p=6.9e-6`)**, `0/8` `CD274+`. **`Afatinib`** (covalent EGFR/HER2 Cys797, `PDB 4G5J`): `+IFITM1` `7/8` (`p=0.001`), `+IFITM3` `6/8`, `+ISG15` `6/8`, `+IFI6` `5/8`, `+B2M` `5/8`, `-CCND1` `6/8`, `0/8` escape. **`Trametinib`**: `-TGFB1` `6/8` (`p=0.003`), `0/8` escape. | Dual EGFR/HER2 blockade (**`Afatinib`**)—not HER2-only **`Tucatinib`** (`-CCND1 7/8`, `0/8` IFN)—triggers endogenous Type-I IFN/MHC-I induction (supporting Phase Ib `NCT02364609`); **`Binimetinib`** adds unique `SMAD3` suppression. |
| **2. Cell-Line → Patient Translational Cliff** | **`Ropivacaine` & `Levobupivacaine`** (`J=0.717`) flipped from `0/20` `CD274+` in A549 to **`14/16` (`87.5%`) `+CD274` (PD-L1) induction** (`p<1e-14` vs. all other 14 drugs; `0` OpenAlex papers). **`Pitavastatin`** engaged ChEMBL-confirmed **`NR4A2`** (`120 nM EC50`; `+NR4A2` `6/8`, `p=0.003`) and `+B2M` (`7/8`), **tightly coupled to `+SERPINE1` fibrotic escape (`7/8`, `p=0.001`; `0` OpenAlex papers)**. | Exposes two previously uncharacterized adaptive escape switches invisible in A549 cell lines, warning against unmonitored repurposing without PD-L1 / PAI-1 tracking. |
| **3. Baseline Patient Biomarker Stratification (`n=8`)** | Lower baseline tumor `B2M` predicts **higher** `+B2M` rescue (`rho = -0.755, p = 0.0305`) and `-TGFB1` suppression (`rho = -0.764, p = 0.0274`). Lower baseline `STK11` (`rho = -0.729, p = 0.0404`) and `SMAD3` (`rho = -0.770, p = 0.0255`) predict `+SERPINE1` escape. | MHC-I silencing in Stage III/IV human LUAD is dynamically reversible; `B2M`-low/`STK11`-low tumors gain the most from clean IFN/MHC-I priming (`Afatinib`, `Binimetinib`, `Trametinib`). |
| **4. Real Human `SPP1+/TREM2+` TAM Reprogramming (`4/4` Patients)** | Native `IFNG+TGFB1` overrides `TGFB1` (`mean J=0.411` vs. `0.054`), collapsing `-APOE/-GPNMB/-TREM2` (`4/4`) and `-SPP1` (`#1–#3`) while activating `+CXCL9/+GBP1/+HLA-A/+B2M` (`4/4`)—**and amplifying `+IDO1` to rank `#1–#2` (`4/4`) plus expanding `+CD274` (`1/4 → 3/4`)**. | Explains why unselected NSCLC `IDO1 + PD-1` trials (`KEYNOTE-654`/`NCT03322540`) failed and nominates TGF-β-rich / `SPP1+`-TAM-dense tumors as the missing biomarker stratum. |
| **5. Real Human CAF Antifibrotic Reprogramming & `POSTN` Valve** | Native `IFNG` suppresses `-COL1A1` (`4/4`) and `-SPARC` (`4/4`) and reverses Stage IV myofibroblasts under `IFNG+TGFB1` (`-ACTA2 #1` in `HTA8_1030`; `-COL1A1/3A1/SPARC/1A2 #1–#4` in `HTA8_1016`), **while Periostin (`+POSTN`, `3/4`) persists**. | Identifies Periostin (`POSTN`) as an IFN-γ-resistant stromal persistence target in human LUAD CAFs. |

*(Methodological transparency: `Tofacitinib` [JAK1/2/3i] unexpectedly up-shifted `IFITM1`/`B2M`/`ISG15` in unstimulated epithelial cells and is flagged openly in Figure 1B and the manuscript rather than claimed as an interferon inducer. All findings are computational hypotheses requiring wet-lab validation.)*

---

## Visual Highlights

### Figure 1 — Aspirin Negative-Control Specificity Audit & 13-Drug Real-Patient Penetrance
![Figure 1](paper/figures/fig1_translational_cliff_and_specificity.png)

### Figure 3 — Native Human TME Cytokine Antagonism (`SPP1+/TREM2+` TAMs & Matched CAFs)
![Figure 3](paper/figures/fig3_tme_tam_caf_reprogramming.png)

---

## Repository Structure

```text
luad-tme-immunosensitization/
├── 01_build_htan_msk_cohort.py            # Raw-UMI QC & 8-patient MSK LUAD cohort builder
├── 01_nsclc_tme_cocktails_colab.ipynb     # Stage 0 Biological Gate Colab L4 notebook (40 runs)
├── 02_trackA_real_patient_luad_colab.ipynb# Track A Part A (128) + Part B (24) Colab L4 notebook
├── 02_generate_colab_notebook.py          # Reproducible generator for Stage 0 notebook
├── 03_generate_trackA_notebook.py         # Reproducible generator for Track A notebook
├── 04_analyze_trackA_biology.py           # Stage-2 active decoding, PD checks & patient stats
├── 05_specificity_and_reactome.py         # Aspirin null-mode audit & filtered pathway signatures
├── study2_manifest.json                   # Stage 0 perturbation & drug SMILES manifest
├── trackA_manifest.json                   # Track A 16-drug + native cytokine manifest
├── data/processed/
│   ├── htan_msk_23patients_summary.csv    # Full 23-patient MSK HTAN LUAD TME summary
│   └── htan_msk_luad_cohort.json          # Preprocessed 8-patient cohort JSON (6.55 MB)
├── results/
│   ├── stage0_gate.jsonl                  # 40 Stage 0 Gate simulations
│   ├── trackA_partA_malignant_16x8.jsonl  # 128 Part A malignant tumor simulations
│   └── trackA_partB_tme_cytokines_24.jsonl# 24 Part B matched CAF & SPP1+ TAM simulations
├── stats/                                 # Derived CSV leaderboards, Jaccard & Spearman tables
├── validation/                            # Raw ChEMBL, Open Targets, OpenAlex & PDB JSON outputs
└── paper/
    ├── MANUSCRIPT.md                      # Complete Markdown manuscript
    ├── preprint.tex                       # Overleaf / arXiv / bioRxiv LaTeX source
    ├── preprint.pdf                       # Compiled 4-page preprint PDF (2.24 MB)
    ├── cellgemma_study2_luad_tme_latex_bundle_v1.0.zip
    ├── make_figures_study2.py             # Generates all 4 figures (300 DPI PNG + SVG)
    ├── build_pdf_study2.py                # Compiles preprint.pdf & LaTeX ZIP bundle
    └── figures/fig1..4.{png,svg}
```

---

## Reproducing the Analysis

1. **Raw Patient Data (Optional — Preprocessed Cohort Already Included):**
   * The `6.55 MB` CellGemma-ready cohort (`data/processed/htan_msk_luad_cohort.json`) is included directly so you can run Colab L4 immediately.
   * To rebuild it from raw counts, download CZ CELLxGENE dataset `d41f45c1-1b7b-4573-a998-ac5c5acb1647` (`htan_msk_luad_23patients.h5ad`) into `data/` and run `uv run --with anndata --with pandas --with numpy --with scipy python 01_build_htan_msk_cohort.py`.
2. **Re-Run Figures & Preprint Locally (from included `results/*.jsonl` & `stats/*.csv`):**
   ```bash
   uv run --with pandas --with numpy --with scipy --with matplotlib python paper/make_figures_study2.py
   uv run --python 3.12 --with reportlab --with pillow python paper/build_pdf_study2.py
   ```
3. **Re-Run GPU Simulations on Google Colab (NVIDIA L4):**
   * Upload `data/processed/htan_msk_luad_cohort.json` and `trackA_manifest.json` to Google Drive (`/MyDrive/CellGemma/study2_nsclc_tme/`) and execute `02_trackA_real_patient_luad_colab.ipynb` (~50 min on L4).

---

## Citation

If you use this work, please cite both this repository (`v1.0.0`) and our methodological foundation audit:

```bibtex
@misc{mane2026_luad_tme,
  author       = {Mane, Pranay Nitin},
  title        = {Patient-Stratified Immuno-Sensitization, Translational Escape Switches, and Multi-Cell Microenvironment Reprogramming in Human Lung Adenocarcinoma},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.24782920},
  url          = {https://doi.org/10.5281/zenodo.24782920}
}
```
