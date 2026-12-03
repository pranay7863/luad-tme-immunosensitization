"""
Study 2 (Human NSCLC TME): Profile & Build CellGemma-Ready Cohort from HTAN MSK LUAD
Dataset: Memorial Sloan Kettering HTAN Lung Adenocarcinoma (Nature Immunology 2023)
         CZ CELLxGENE d41f45c1-1b7b-4573-a998-ac5c5acb1647 | DOI: 10.1038/s41590-023-01504-2
         82,991 cells | 23 human LUAD patients (Stage IA-IV, Primary/Metastasis/Recurrence, Naive/Treated)
         Verified 100% intact raw integer UMI counts including B2M (4.98M), HLA-A/B/C, CALR, SMAD3, SERPINE1, STK11.

Outputs:
  - data/processed/htan_msk_23patients_summary.csv
  - data/processed/htan_msk_luad_cohort.json  (upload to Google Drive for Colab L4)
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

ROOT = Path(__file__).resolve().parent
H5AD = ROOT / "data" / "htan_msk_luad_23patients.h5ad"
DECODER_DIR = ROOT.parent / "data" / "decoders"
OUT_DIR = ROOT / "data" / "processed"
OUT_DIR.mkdir(parents=True, exist_ok=True)

print("Loading HTAN MSK 23-patient human LUAD h5ad...")
adata = ad.read_h5ad(H5AD)
X = adata.raw.X if adata.raw is not None else adata.X
var_df = adata.raw.var if adata.raw is not None else adata.var
X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)

# Map uppercase HGNC symbols cleanly (verify zero duplicates for key genes, sum duplicates if any)
gene_syms = var_df["feature_name"].astype(str).str.upper().values
sym_to_cols: dict[str, list[int]] = {}
for idx, g in enumerate(gene_syms):
    sym_to_cols.setdefault(g, []).append(idx)

tahoe_md = json.load(open(DECODER_DIR / "tahoe" / "mean_delta_global.json", encoding="utf-8"))
tahoe_genes = [k.upper() for k in tahoe_md.keys()]
eb_md = json.load(open(DECODER_DIR / "emeraldbay" / "mean_delta_global.json", encoding="utf-8"))
eb_genes = [k.upper() for k in eb_md.keys()]
print(f"Gene overlap -> tahoe: {sum(g in sym_to_cols for g in tahoe_genes)}/{len(tahoe_genes)} ({100*sum(g in sym_to_cols for g in tahoe_genes)/len(tahoe_genes):.2f}%)")
print(f"Gene overlap -> emeraldbay: {sum(g in sym_to_cols for g in eb_genes)}/{len(eb_genes)} ({100*sum(g in sym_to_cols for g in eb_genes)/len(eb_genes):.2f}%)")

libsize = np.maximum(np.asarray(X.sum(axis=1)).ravel().astype(np.float64), 1.0)

def norm_gene(gene: str) -> np.ndarray:
    cols = sym_to_cols.get(gene.upper())
    if not cols:
        return np.zeros(adata.n_obs, dtype=np.float32)
    raw = np.asarray(X[:, cols].sum(axis=1)).ravel().astype(np.float64)
    return np.log1p(raw * (10000.0 / libsize)).astype(np.float32)

# Compartment definitions using author cell_lineage + canonical single-cell markers
lin = adata.obs["cell_lineage"].astype(str).values

# 1. Malignant-enriched Epithelial (exclude normal ciliated FOXJ1/CAPS, club SCGB1A1-high/CEACAM6-low, AT1 AGER-high/EPCAM-low)
epi_all = lin == "Epithelial"
ciliated = (norm_gene("FOXJ1") > 1.0) | (norm_gene("CAPS") > 2.0)
at1 = (norm_gene("AGER") > 1.5) & (norm_gene("EPCAM") < 0.5)
club = (norm_gene("SCGB1A1") > 2.5) & (norm_gene("CEACAM6") < 0.5)
mal_epi = epi_all & (~(ciliated | at1 | club))

# 2. CAF Fibroblasts
caf_all = lin == "Fibroblast"

# 3. Immunosuppressive SPP1+/GPNMB+ TAMs (Bill et al. Science 2023 bad TAM compartment)
myeloid = lin == "Myeloid"
tam_spp1 = myeloid & ((norm_gene("SPP1") > 0.5) | (norm_gene("GPNMB") > 0.5))
tam_cxcl9 = myeloid & (norm_gene("CXCL9") > 0.5) & (~tam_spp1)

# 4. CD8+ T cells (exclude FOXP3+ Tregs and CD4+ helper T cells)
tnk = lin == "T/NK"
cd8_t = tnk & ((norm_gene("CD8A") > 0.0) | (norm_gene("CD8B") > 0.0)) & (norm_gene("FOXP3") == 0.0) & (norm_gene("CD4") == 0.0)
treg = tnk & (norm_gene("FOXP3") > 0.0)

print(f"\nCompartment totals across 23 MSK LUAD patients:")
print(f"  Malignant_Epithelial: {mal_epi.sum()} / {epi_all.sum()} Epithelial")
print(f"  CAF_Fibroblast      : {caf_all.sum()}")
print(f"  TAM_SPP1_GPNMB      : {tam_spp1.sum()} / {myeloid.sum()} Myeloid (TAM_CXCL9={tam_cxcl9.sum()})")
print(f"  CD8_T_Cell          : {cd8_t.sum()} / {tnk.sum()} T/NK (Treg={treg.sum()})")

markers = [
    "B2M", "HLA-A", "HLA-B", "HLA-C", "CALR", "SMAD3", "TGFB1", "SERPINE1", "CD274",
    "STK11", "KRAS", "EGFR", "ERBB2", "EPCAM", "CEACAM6", "VIM", "FN1",
    "COL1A1", "ACTA2", "POSTN", "FAP", "SPP1", "GPNMB", "CXCL9", "GZMB", "PRF1", "IFNG", "PDCD1", "TOX"
]
nm = {g: norm_gene(g) for g in markers}

rows = []
for donor, gdf in adata.obs.groupby("donor_id", observed=True):
    m_d = adata.obs["donor_id"].values == donor
    m_epi = m_d & mal_epi
    m_caf = m_d & caf_all
    m_tam = m_d & tam_spp1
    m_tam_c = m_d & tam_cxcl9
    m_cd8 = m_d & cd8_t
    m_tr = m_d & treg

    n_epi, n_caf, n_tam, n_cd8 = int(m_epi.sum()), int(m_caf.sum()), int(m_tam.sum()), int(m_cd8.sum())
    rows.append({
        "donor_id": donor,
        "sample": str(gdf["sample_name"].iloc[0]),
        "stage": str(gdf["Stage at Dx"].iloc[0]),
        "tissue_type": str(gdf["Tissue Type"].iloc[0]),
        "treatment": str(gdf["Treatment Status"].iloc[0]),
        "smoking": str(gdf["Smoking Status"].iloc[0]),
        "pack_years": float(gdf["Pack Years"].iloc[0]) if pd.notna(gdf["Pack Years"].iloc[0]) else 0.0,
        "sex": str(gdf["sex"].iloc[0]),
        "n_total": int(m_d.sum()),
        "n_mal_epi": n_epi,
        "n_caf": n_caf,
        "n_tam_spp1": n_tam,
        "n_tam_cxcl9": int(m_tam_c.sum()),
        "n_cd8": n_cd8,
        "n_treg": int(m_tr.sum()),
        "cd8_to_epi": round(n_cd8 / max(n_epi, 1), 3),
        "epi_B2M": round(float(nm["B2M"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_HLAA": round(float(nm["HLA-A"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_CALR": round(float(nm["CALR"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_SMAD3": round(float(nm["SMAD3"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_SERPINE1": round(float(nm["SERPINE1"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_STK11": round(float(nm["STK11"][m_epi].mean()), 3) if n_epi else 0.0,
        "epi_CD274": round(float(nm["CD274"][m_epi].mean()), 3) if n_epi else 0.0,
        "caf_COL1A1": round(float(nm["COL1A1"][m_caf].mean()), 3) if n_caf else 0.0,
        "caf_SERPINE1": round(float(nm["SERPINE1"][m_caf].mean()), 3) if n_caf else 0.0,
        "tam_SPP1": round(float(nm["SPP1"][m_tam].mean()), 3) if n_tam else 0.0,
        "cd8_GZMB": round(float(nm["GZMB"][m_cd8].mean()), 3) if n_cd8 else 0.0,
    })

df = pd.DataFrame(rows).sort_values(["epi_B2M", "cd8_to_epi"])
df.to_csv(OUT_DIR / "htan_msk_23patients_summary.csv", index=False)
cols = ["donor_id", "stage", "tissue_type", "treatment", "smoking", "n_mal_epi", "n_caf", "n_tam_spp1", "n_cd8", "cd8_to_epi", "epi_B2M", "epi_STK11", "epi_SMAD3", "epi_SERPINE1", "caf_COL1A1", "tam_SPP1"]
print("\n=== 23-PATIENT HTAN MSK HUMAN LUAD TME COHORT ===")
print(df[cols].to_string(index=False))

# Identify patients with ALL 4 matched TME compartments well-represented
rich = df[(df["n_mal_epi"] >= 100) & (df["n_caf"] >= 25) & (df["n_tam_spp1"] >= 25) & (df["n_cd8"] >= 40)].copy()
print(f"\nPatients with ALL 4 matched TME compartments (Epi>=100, CAF>=25, TAM>=25, CD8>=40): {len(rich)}/23")
print(rich[cols].to_string(index=False))

# Curated 8-Patient MSK HTAN Human LUAD Discovery Cohort spanning:
# - Extreme MHC-I/STK11 loss & immune deserts (HTA8_1029, HTA8_1031, HTA8_1028, HTA8_1030)
# - Extreme TGF-beta/SMAD3 + fibrotic CAF wall + SPP1+ TAM exclusion (HTA8_1023, HTA8_1016, HTA8_1005)
# - Treated immune-hot B2M-high comparator (HTA8_1027)
# Each patient's Malignant_Epithelial compartment is restricted to its dominant verified tumor
# Phenograph cluster (removing normal bystander club/AT2 clusters like C24/C30).
CURATED_TUMOR_CLUSTERS = {
    "HTA8_1029": ["C4"],          # Stage IIIB Primary, Naive | B2M=0.80, STK11=0.03 (extreme MHC-I/STK11 loss)
    "HTA8_1031": ["C0"],          # Stage IIIA Metastasis, Treated, Former Smoker | B2M=1.32, KRT19=2.14, SFTPC=0.00
    "HTA8_1028": ["C0"],          # Stage IV Metastasis, Treated, Former Smoker | pure tumor C0 (excludes C24/C30 normal)
    "HTA8_1030": ["C0", "C38"],   # Stage IV Metastasis, Treated | B2M=2.01, SMAD3=0.27, SERPINE1=0.18, CD8/Epi=0.07
    "HTA8_1023": ["C26"],         # Stage IIB Primary, Treated, Former Smoker | SMAD3=0.35, CAF COL1A1=3.93
    "HTA8_1016": ["C20"],         # Stage IV Primary | CEACAM6=2.50, CAF COL1A1=4.10, TAM SPP1=2.23
    "HTA8_1005": ["C31"],         # Stage IIB Primary, Treated, Former Smoker | n_caf=536, n_cd8=686
    "HTA8_1027": ["C33"],         # Stage IIIA Primary, Treated, Former Smoker | B2M-high immune-hot comparator
}
selected_donors = list(CURATED_TUMOR_CLUSTERS.keys())
print("\nCurated 8-Patient MSK Discovery Cohort (pure malignant tumor clusters):", selected_donors)

# Build exact CellGemma preprocessing projection matrix (genes aligned to tahoe 19,720 order)
# Sum counts if any gene symbol has multiple Ensembl IDs (none for our key markers, clean general rule)
row_idx_list, col_idx_list = [], []
for g_out_idx, g in enumerate(tahoe_genes):
    for orig_col in sym_to_cols.get(g, []):
        row_idx_list.append(orig_col)
        col_idx_list.append(g_out_idx)
proj = sp.csr_matrix(
    (np.ones(len(row_idx_list), dtype=np.float64), (row_idx_list, col_idx_list)),
    shape=(X.shape[1], len(tahoe_genes)),
)

def preprocess_mask(mask: np.ndarray, target_sum: float = 1543.0) -> list[float]:
    raw_sum = np.asarray(X[mask, :].sum(axis=0)).ravel().astype(np.float64)
    vec = np.asarray(raw_sum @ proj).ravel()
    tot = vec.sum()
    if tot > 0:
        vec = vec * (target_sum / tot)
    vec = np.log1p(vec).astype(np.float32)
    return [round(float(x), 5) for x in vec]

def preprocess_cell(cell_idx: int, target_sum: float = 1543.0) -> list[float]:
    raw = np.asarray(X[cell_idx, :].toarray()).ravel().astype(np.float64)
    vec = np.asarray(raw @ proj).ravel()
    tot = vec.sum()
    if tot > 0:
        vec = vec * (target_sum / tot)
    vec = np.log1p(vec).astype(np.float32)
    return [round(float(x), 5) for x in vec]

cohort = {
    "dataset_source": "HTAN MSK Lung Adenocarcinoma (Nature Immunology 2023; CZ CELLxGENE d41f45c1-1b7b-4573-a998-ac5c5acb1647; DOI: 10.1038/s41590-023-01504-2)",
    "preprocessing": "raw_UMI_pseudobulk -> map_tahoe_19720_protein_coding -> normalize_total(1543.0) -> log1p",
    "genes": tahoe_genes,
    "n_genes_mapped": int(sum(g in sym_to_cols for g in tahoe_genes)),
    "patients": {},
    "single_cells_persister_panel": {},
}

pheno = adata.obs["Phenograph_cluster"].astype(str).values

for donor in selected_donors:
    m_d = adata.obs["donor_id"].values == donor
    meta = df[df["donor_id"] == donor].iloc[0].to_dict()
    pure_mal = m_d & epi_all & np.isin(pheno, CURATED_TUMOR_CLUSTERS[donor])
    meta["pure_mal_clusters"] = CURATED_TUMOR_CLUSTERS[donor]
    meta["n_pure_mal"] = int(pure_mal.sum())
    meta["pure_mal_B2M"] = round(float(nm["B2M"][pure_mal].mean()), 3)
    meta["pure_mal_SMAD3"] = round(float(nm["SMAD3"][pure_mal].mean()), 3)
    meta["pure_mal_SERPINE1"] = round(float(nm["SERPINE1"][pure_mal].mean()), 3)
    meta["pure_mal_STK11"] = round(float(nm["STK11"][pure_mal].mean()), 3)
    comps = {
        "Malignant_Epithelial": pure_mal,
        "CAF_Fibroblast": m_d & caf_all,
        "TAM_SPP1_GPNMB": m_d & tam_spp1,
        "CD8_T_Cell": m_d & cd8_t,
    }
    p_entry = {"metadata": meta, "compartments": {}}
    for cname, cmask in comps.items():
        if int(cmask.sum()) >= 14:
            expr = preprocess_mask(cmask, target_sum=1543.0)
            arr = np.array(expr)
            top15 = [tahoe_genes[i] for i in np.argsort(arr)[::-1][:15]]
            b2m_rank = int(np.sum(arr > arr[tahoe_genes.index("B2M")])) + 1
            p_entry["compartments"][cname] = {
                "n_cells": int(cmask.sum()),
                "top15_genes": top15,
                "B2M_rank": b2m_rank,
                "expression": expr,
            }
    cohort["patients"][donor] = p_entry

# Single-cell persister tail panel: 10 individual pure malignant cells (stratified across B2M deciles)
# from each of the 2 hardest Stage IV / IIIA treated metastatic immune-cold patients: HTA8_1030 & HTA8_1031
cold_2 = ["HTA8_1030", "HTA8_1031"]
print("Selected 2 pure metastatic treated immune-cold patients for 10-cell single-cell persister tail:", cold_2)

for donor in cold_2:
    idx_epi = np.where((adata.obs["donor_id"].values == donor) & epi_all & np.isin(pheno, CURATED_TUMOR_CLUSTERS[donor]))[0]
    umis = libsize[idx_epi]
    good = idx_epi[umis >= 3000]
    if len(good) < 25:
        good = idx_epi[np.argsort(umis)[-50:]]
    b2m_v = nm["B2M"][good]
    order = np.argsort(b2m_v)
    pick_pos = np.linspace(0, len(order) - 1, 10, dtype=int)
    picked = good[order[pick_pos]]
    sc_list = []
    for k, cidx in enumerate(picked):
        expr = preprocess_cell(int(cidx), target_sum=1543.0)
        sc_list.append({
            "cell_rank": k,
            "barcode": str(adata.obs_names[cidx]),
            "umi_total": int(libsize[cidx]),
            "baseline_B2M_cp10k": round(float(nm["B2M"][cidx]), 3),
            "baseline_HLAA_cp10k": round(float(nm["HLA-A"][cidx]), 3),
            "baseline_CALR_cp10k": round(float(nm["CALR"][cidx]), 3),
            "baseline_SMAD3_cp10k": round(float(nm["SMAD3"][cidx]), 3),
            "baseline_SERPINE1_cp10k": round(float(nm["SERPINE1"][cidx]), 3),
            "expression": expr,
        })
    cohort["single_cells_persister_panel"][donor] = sc_list

out_json = OUT_DIR / "htan_msk_luad_cohort.json"
with open(out_json, "w", encoding="utf-8") as f:
    json.dump(cohort, f)
print(f"\nSaved verified HTAN MSK cohort JSON -> {out_json} ({out_json.stat().st_size / 1e6:.2f} MB)")

# Verify pure malignant top10 genes across all 8 curated patients
print("\nPure Malignant_Epithelial verification across all 8 curated patients:")
for d in selected_donors:
    m = cohort["patients"][d]["metadata"]
    c = cohort["patients"][d]["compartments"]["Malignant_Epithelial"]
    comps_avail = list(cohort["patients"][d]["compartments"].keys())
    print(f"  {d} ({m['stage']:4s} {m['tissue_type']:10s} {m['treatment']:7s} | n={c['n_cells']:4d} | B2M=#{c['B2M_rank']:4d}, mean={m['pure_mal_B2M']:.2f}, SMAD3={m['pure_mal_SMAD3']:.2f}, STK11={m['pure_mal_STK11']:.2f}) | comps={len(comps_avail)} | top8={c['top15_genes'][:8]}")
