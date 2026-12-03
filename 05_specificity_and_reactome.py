"""
Study 2 — Specificity Audit (Aspirin Null-Mode Check) + Unbiased Pathway Signatures
Separates true target-specific transcriptional programs from weak-drug/null-like baseline drift
across all 16 FDA drugs x 8 real human MSK LUAD patients.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
STATS = ROOT / "stats"
pa = [json.loads(l) for l in open(ROOT / "results" / "trackA_partA_malignant_16x8.jsonl", encoding="utf-8") if l.strip()]
pb = [json.loads(l) for l in open(ROOT / "results" / "trackA_partB_tme_cytokines_24.jsonl", encoding="utf-8") if l.strip()]
manifest = json.load(open(ROOT / "trackA_manifest.json", encoding="utf-8"))
drugs = manifest["drug_order"]
patients = manifest["patients_all8"]

by_dp = {(r["condition"], r["donor"]): r for r in pa}

def sset(r):
    return {f"+{g}" for g in r["up"]} | {f"-{g}" for g in r["down"]}

def jac(r1, r2):
    a, b = sset(r1), sset(r2)
    return len(a & b) / max(len(a | b), 1)

# 1. Compute 16x16 mean Jaccard similarity across all 8 patients (specifically checking similarity to Aspirin!)
print("=== 1. SIMILARITY TO NEGATIVE CONTROL (ASPIRIN) & INTERNAL PATIENT CONSISTENCY ===")
print(f"{'Drug':16s} | {'Class':11s} | {'J_vs_Asp':8s} | {'Self_PatJ':9s} | {'Up/Dn_Ratio':11s} | {'Nearest_Neighbor (mean J)'}")
print("-" * 100)
jmat = np.zeros((len(drugs), len(drugs)))
for i, d1 in enumerate(drugs):
    for j, d2 in enumerate(drugs):
        vals = [jac(by_dp[(d1, p)], by_dp[(d2, p)]) for p in patients]
        jmat[i, j] = float(np.mean(vals))

asp_idx = drugs.index("Aspirin")
for i, d1 in enumerate(drugs):
    # Cross-patient self-consistency (mean Jaccard across all 28 pairs of patients for same drug)
    pvals = [jac(by_dp[(d1, patients[a])], by_dp[(d1, patients[b])]) for a in range(8) for b in range(a+1, 8)]
    self_j = float(np.mean(pvals))
    ratios = [by_dp[(d1, p)]["n_up"] / max(by_dp[(d1, p)]["n_down"], 1) for p in patients]
    med_rat = float(np.median(ratios))
    # Nearest neighbor excluding self
    row = jmat[i].copy(); row[i] = -1
    nn_i = int(np.argmax(row))
    flag = " <-- NULL/ASPIRIN-LIKE MODE!" if (d1 != "Aspirin" and jmat[i, asp_idx] > 0.25) else ""
    print(f"{d1:16s} | {manifest['drugs'][d1]['drug_class']:11s} | {jmat[i, asp_idx]:8.3f} | {self_j:9.3f} | {med_rat:11.2f} | {drugs[nn_i]} ({row[nn_i]:.3f}){flag}")

pd.DataFrame(jmat, index=drugs, columns=drugs).round(4).to_csv(STATS / "partA_16x16_drug_jaccard.csv")

# 2. Aspirin-subtracted SPECIFIC immuno-oncology gene enrichment (Fisher exact vs Aspirin + non-target drugs)
print("\n=== 2. ASPIRIN-SUBTRACTED SPECIFICITY CHECK ON KEY IMMUNO-ONCOLOGY GENES ===")
key_genes = [
    ("B2M", "up"), ("HLA-A", "up"), ("HLA-B", "up"), ("HLA-C", "up"),
    ("IFITM1", "up"), ("IFITM3", "up"), ("ISG15", "up"), ("IFI6", "up"), ("STAT1", "up"),
    ("CALR", "up"), ("TGFB1", "down"), ("SMAD3", "down"), ("SERPINE1", "down"),
    ("SERPINE1", "up"), ("CD274", "up"), ("NR4A2", "up"), ("CCND1", "down"), ("EGR1", "down"),
]
asp_counts = {}
for g, direction in key_genes:
    asp_counts[(g, direction)] = sum(g in by_dp[("Aspirin", p)][direction] for p in patients)

print("Aspirin baseline hits (/8):", {f"{g}_{d[0]}": c for (g, d), c in asp_counts.items() if c > 0})
print("\nDrugs with >=4/8 hits AND >=+3 excess over Aspirin (TRUE SPECIFIC BIOLOGICAL SIGNALS):")
spec_rows = []
for drug in drugs:
    if drug == "Aspirin": continue
    hits = []
    for g, direction in key_genes:
        c = sum(g in by_dp[(drug, p)][direction] for p in patients)
        ac = asp_counts[(g, direction)]
        if c >= 4 and (c - ac) >= 3:
            # 2x2 Fisher exact vs Aspirin
            _, p_f = stats.fisher_exact([[c, 8 - c], [ac, 8 - ac]], alternative="greater")
            hits.append(f"{'+' if direction=='up' else '-'}{g}({c}/8 vs Asp {ac}/8, p={p_f:.3f})")
            spec_rows.append({"drug": drug, "gene": g, "dir": direction, "drug_hits": c, "aspirin_hits": ac, "fisher_p": round(p_f, 5)})
    if hits:
        print(f"  {drug:16s}: {', '.join(hits)}")
pd.DataFrame(spec_rows).to_csv(STATS / "partA_aspirin_subtracted_specific_hits.csv", index=False)

# 3. Export clean gene lists (>=5/8 patients, NOT recurrent in Aspirin >=4/8) for Reactome enrichment!
asp_up4 = {g for g, c in Counter(g for p in patients for g in by_dp[("Aspirin", p)]["up"]).items() if c >= 4}
asp_dn4 = {g for g, c in Counter(g for p in patients for g in by_dp[("Aspirin", p)]["down"]).items() if c >= 4}

sig_dir = STATS / "reactome_gene_lists"
sig_dir.mkdir(exist_ok=True)
focus_drugs = ["Afatinib", "Trametinib", "Binimetinib", "Pitavastatin", "Ropivacaine", "Levobupivacaine", "Abemaciclib", "Tucatinib", "Everolimus", "Panobinostat"]
print("\n=== 3. ASPIRIN-FILTERED RECURRENT SIGNATURES (>=5/8 PATIENTS) FOR REACTOME ===")
for drug in focus_drugs:
    uc = Counter(g for p in patients for g in by_dp[(drug, p)]["up"])
    dc = Counter(g for p in patients for g in by_dp[(drug, p)]["down"])
    up_spec = [g for g, c in uc.most_common() if c >= 5 and g not in asp_up4]
    dn_spec = [g for g, c in dc.most_common() if c >= 5 and g not in asp_dn4]
    (sig_dir / f"{drug}_up_spec.txt").write_text("\n".join(up_spec), encoding="utf-8")
    (sig_dir / f"{drug}_dn_spec.txt").write_text("\n".join(dn_spec), encoding="utf-8")
    print(f"  {drug:16s}: {len(up_spec):3d} specific UP ({up_spec[:8]}) | {len(dn_spec):3d} specific DN ({dn_spec[:8]})")

# Also export Part B TAM IFNG+TGFB1 (>=3/4 patients) & CAF IFNG (>=3/4 patients) lists
for comp, cond, tag in [
    ("TAM_SPP1_GPNMB", "IFNG+TGFB1", "TAM_IFNG_TGFB1"),
    ("TAM_SPP1_GPNMB", "IFNG", "TAM_IFNG"),
    ("CAF_Fibroblast", "IFNG", "CAF_IFNG"),
]:
    sub = [r for r in pb if r["compartment"] == comp and r["condition"] == cond]
    uc = Counter(g for r in sub for g in r["up"])
    dc = Counter(g for r in sub for g in r["down"])
    up3 = [g for g, c in uc.most_common() if c >= 3]
    dn3 = [g for g, c in dc.most_common() if c >= 3]
    (sig_dir / f"{tag}_up.txt").write_text("\n".join(up3), encoding="utf-8")
    (sig_dir / f"{tag}_dn.txt").write_text("\n".join(dn3), encoding="utf-8")
    print(f"  {tag:16s}: {len(up3):3d} UP ({up3[:8]}) | {len(dn3):3d} DN ({dn3[:8]})")
