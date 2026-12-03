"""
Generate Study 2 — Track A Streamlined Colab L4 Notebook (~45-55 min, 152 runs, 100% Gate-Passing):
  - trackA_manifest.json
  - 02_trackA_real_patient_luad_colab.ipynb

Track A Design (100% inside Stage-0 verified regimes):
  Part A (128 runs): 16 clinically diverse FDA drugs (single-agent, tahoe in-distribution)
                     x 8 real Memorial Sloan Kettering human LUAD patients (Stage IIB-IV pure malignant clusters)
                     -> Discovers which FDA drugs survive the A549-to-human-patient translational cliff
                        (MHC-I/B2M rescue + TGF-beta/EMT suppression with 0% CD274/SERPINE1 escape)
                        and maps baseline patient biomarkers predicting response vs escape.
  Part B (24 runs):  Native human cytokines (IFNG, TGFB1, IFNG+TGFB1 antagonism)
                     x 4 matched MSK patients x 2 TME compartments (CAF_Fibroblast & TAM_SPP1_GPNMB)
                     -> Quantifies real human CAF antifibrotic reprogramming (COL1A1/ACTA2/FN1)
                        and SPP1+/GPNMB+ TAM -> CXCL9+/HLA-DRA+ polarity flipping without cancer-drug keratin drift.
"""
import ast
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
tdf = pd.read_csv(ROOT.parent / "data" / "tahoe_metadata" / "drug_metadata.csv")
tmap = {str(r["drug"]).strip(): str(r["canonical_smiles"]).strip() for _, r in tdf.iterrows()}

DRUGS_16 = [
    ("Trametinib",       "Trametinib",                              "MEK1/2",      "Lead Stage-0 clean TGFB1 suppressor (AUROC 0.856 class)"),
    ("Binimetinib",      "Binimetinib",                             "MEK1/2",      "2nd FDA MEK1/2i class replicate"),
    ("Dabrafenib",       "Dabrafenib",                              "BRAF/RAF1",   "FDA NSCLC MAPK comparator"),
    ("Pitavastatin",     "Pitavastatin (Calcium)",                  "HMGCR/NR4A2", "Lipophilic statin (Stage-0 +B2M / +SERPINE1 switch)"),
    ("Pravastatin",      "Pravastatin (sodium)",                    "HMGCR",       "Hydrophilic statin class comparator"),
    ("Ropivacaine",      "Ropivacaine (hydrochloride monohydrate)", "SCN-Amide",   "Pipecoloxylidide amide (Stage-0 +CD274 translational cliff)"),
    ("Levobupivacaine",  "Levobupivacaine (hydrochloride)",         "SCN-Amide",   "2nd pipecoloxylidide class replicate"),
    ("Tucatinib",        "Tucatinib",                               "ERBB2",       "Selective HER2 TKI (IC50 2.0nM, 225x over EGFR)"),
    ("Afatinib",         "Afatinib",                                "EGFR/ERBB2",  "FDA NSCLC dual EGFR/HER2 covalent TKI"),
    ("Abemaciclib",      "Abemaciclib",                             "CDK4/6",      "FDA CDK4/6i MHC-I/viral-mimicry bench (AUROC 0.819 class)"),
    ("Decitabine",       "Decitabine",                              "DNMT",        "FDA hypomethylating MHC-I/IFN sensitizer (AUROC 0.778 class)"),
    ("Panobinostat",     "Panobinostat",                            "HDAC",        "FDA pan-HDACi epigenetic antigen-presentation opener"),
    ("Everolimus",       "Everolimus",                              "mTOR",        "FDA mTORi (highest CellGemma class AUROC 0.962)"),
    ("Tofacitinib",      "Tofacitinib",                             "JAK1/2/3",    "Clinical IFN/MHC-I blockade negative-immune control"),
    ("Dexamethasone",    "Dexamethasone",                           "NR3C1",       "Clinical steroid anti-PD-1 resistance control"),
    ("Aspirin",          "Aspirin",                                 "PTGS1/2",     "Inert / negative specificity control"),
]

drug_dict = {}
for short_name, tahoe_name, drug_class, role in DRUGS_16:
    if tahoe_name not in tmap:
        raise ValueError(f"Missing Tahoe drug: {tahoe_name}")
    drug_dict[short_name] = {
        "tahoe_name": tahoe_name,
        "smiles": tmap[tahoe_name],
        "conc_um": 0.5,
        "drug_class": drug_class,
        "role": role,
    }

MANIFEST = {
    "study_id": "study2_trackA_real_patient_luad_v1",
    "dataset": "HTAN MSK Lung Adenocarcinoma (Nature Immunology 2023; CZ CELLxGENE d41f45c1-1b7b-4573-a998-ac5c5acb1647; DOI: 10.1038/s41590-023-01504-2)",
    "cohort_file": "htan_msk_luad_cohort.json",
    "patients_all8": ["HTA8_1029", "HTA8_1031", "HTA8_1028", "HTA8_1030", "HTA8_1023", "HTA8_1016", "HTA8_1005", "HTA8_1027"],
    "patients_cyto4": ["HTA8_1030", "HTA8_1023", "HTA8_1016", "HTA8_1005"],
    "drug_order": [x[0] for x in DRUGS_16],
    "drugs": drug_dict,
    "cytokine_arms": [
        ("IFNG", ["IFNG"]),
        ("TGFB1", ["TGFB1"]),
        ("IFNG+TGFB1", ["IFNG", "TGFB1"]),
    ],
    "compartments_cyto": ["CAF_Fibroblast", "TAM_SPP1_GPNMB"],
}

manifest_path = ROOT / "trackA_manifest.json"
with open(manifest_path, "w", encoding="utf-8") as f:
    json.dump(MANIFEST, f, indent=2)
print(f"Wrote {manifest_path} ({manifest_path.stat().st_size} B)")

def md_cell(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": [line + "\n" for line in text.strip().split("\n")]}

def code_cell(code: str) -> dict:
    cleaned = "\n".join(line if not line.lstrip().startswith("!") else "pass" for line in code.strip().split("\n"))
    ast.parse(cleaned)
    return {"cell_type": "code", "execution_count": None, "metadata": {}, "outputs": [], "source": [line + "\n" for line in code.strip().split("\n")]}

cells = [
    md_cell("""
# Study 2 — Track A: Real-Patient Translational Immuno-Oncology & Escape Mapping in Human LUAD

**Validated by Stage 0 Gate:** 100% of runs stay strictly inside verified in-distribution regimes (single-agent FDA drugs on pure malignant epithelial tumor cells + native human cytokines on matched patient CAFs and `SPP1+` TAMs — zero winner-take-all 2-drug prompts, zero cancer-drug keratin drift on `CD8+` T cells).

**Cohort:** 8 curated real human **Memorial Sloan Kettering HTAN Lung Adenocarcinoma** patients (*Nature Immunology* 2023, DOI `10.1038/s41590-023-01504-2`, Stage IIB–IV, Primary & Metastatic, Naive & Treated).

**Total Budget (`152` runs, ~45–55 min on Colab L4, fully checkpointed to Google Drive):**
- **Part A (`128` runs):** `16` FDA drugs across `11` pharmacological classes × `8` real MSK LUAD pure malignant tumor profiles (`tahoe`, `0.5 uM`).
- **Part B (`24` runs):** Native human cytokines (`IFNG`, `TGFB1`, `IFNG+TGFB1` antagonism) × `4` matched MSK patients (`HTA8_1030`, `HTA8_1023`, `HTA8_1016`, `HTA8_1005`) × `2` TME compartments (`CAF_Fibroblast` & `TAM_SPP1_GPNMB`).

**Upload check:** Ensure `htan_msk_luad_cohort.json` (already uploaded for Stage 0!) and `trackA_manifest.json` (`6 KB`) are in `MyDrive/CellGemma/study2_nsclc_tme/`.
"""),

    code_cell("""
# 1. Mount Drive, Check GPU & Install Minimal HF Dependencies
from google.colab import drive
drive.mount('/content/drive')

!pip install -q -U transformers accelerate safetensors huggingface_hub scipy scikit-learn

import torch
print('PyTorch:', torch.__version__, '| CUDA:', torch.cuda.is_available())
if torch.cuda.is_available():
    print('GPU:', torch.cuda.get_device_name(0), '| VRAM:', round(torch.cuda.get_device_properties(0).total_memory / 1e9, 1), 'GB')
"""),

    code_cell("""
# 2. Load HTAN MSK Patient Cohort, Track A Manifest & Checkpointed CellGemma Engine
import json, time
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from huggingface_hub import hf_hub_download
from transformers import AutoModelForCausalLM, AutoTokenizer

BASE_DIR = Path('/content/drive/MyDrive/CellGemma')
DATA_DIR = BASE_DIR / 'data'
STUDY_DIR = BASE_DIR / 'study2_nsclc_tme'
OUT_DIR = STUDY_DIR / 'results'
OUT_DIR.mkdir(parents=True, exist_ok=True)
MODEL_ID = 'google/cellgemma-e4b'

COHORT_PATH = STUDY_DIR / 'htan_msk_luad_cohort.json'
MANIFEST_PATH = STUDY_DIR / 'trackA_manifest.json'
assert COHORT_PATH.is_file(), f'Missing {COHORT_PATH}'
assert MANIFEST_PATH.is_file(), f'Missing {MANIFEST_PATH} -- upload trackA_manifest.json to Drive first!'

with open(COHORT_PATH, encoding='utf-8') as f:
    COHORT = json.load(f)
with open(MANIFEST_PATH, encoding='utf-8') as f:
    MANIFEST = json.load(f)

GENES = [g.upper() for g in COHORT['genes']]
G2I = {g: i for i, g in enumerate(GENES)}
DRUGS = MANIFEST['drugs']
print(f"Loaded cohort ({len(COHORT['patients'])} patients) & Track A manifest ({len(DRUGS)} FDA drugs)")

def resolve_asset(rel_path: str) -> str:
    cand = DATA_DIR / rel_path
    return str(cand) if cand.is_file() else hf_hub_download(MODEL_ID, rel_path)

def load_json_asset(rel_path: str):
    with open(resolve_asset(rel_path), encoding='utf-8') as f:
        return json.load(f)

kg_sentences = load_json_asset('kg_sentences.json')
tahoe_md_raw = load_json_asset('decoders/tahoe/mean_delta_global.json')
TAHOE_MD = np.array([float(tahoe_md_raw.get(g, tahoe_md_raw.get(g.lower(), 0.0))) for g in GENES], dtype=np.float32)

tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
tokenizer.padding_side = 'left'
if tokenizer.pad_token_id is None:
    tokenizer.pad_token_id = tokenizer.eos_token_id

dtype = torch.bfloat16 if (torch.cuda.is_available() and torch.cuda.is_bf16_supported()) else torch.float16
model = AutoModelForCausalLM.from_pretrained(MODEL_ID, device_map='auto', dtype=dtype).eval()
EOT_ID = tokenizer.convert_tokens_to_ids('<turn|>')
print('Loaded CellGemma on:', model.device, '| dtype:', dtype)

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

def top_k_genes(vec: np.ndarray, k: int = 1000) -> str:
    order = np.argsort(vec)[::-1]
    return ' '.join([GENES[i] for i in order if vec[i] > 0][:k])

_prompt_cache = {}
def get_source_and_baseline(donor: str, comp: str):
    key = (donor, comp)
    if key not in _prompt_cache:
        ctrl = np.array(COHORT['patients'][donor]['compartments'][comp]['expression'], dtype=np.float32)
        base = np.maximum(0.0, ctrl + TAHOE_MD)
        _prompt_cache[key] = (top_k_genes(ctrl, 1000), top_k_genes(base, 1000))
    return _prompt_cache[key]

def fmt_drug(short_name: str) -> str:
    d = DRUGS[short_name]
    return f"Drug name: {d['tahoe_name']}\\nDrug SMILES: {d['smiles']}\\nConcentration: {d['conc_um']} uM"

def fmt_cytokines(gene_list: list) -> str:
    return '\\n\\n'.join(kg_sentences[g].strip() for g in gene_list)

def build_turn_prompt(pert_text: str, src_s: str, base_s: str) -> str:
    body = f"{PREAMBLE}\\n\\n{pert_text}\\n\\nSource: {src_s}\\n\\nMean Global prediction: {base_s}\\nTarget: "
    return f"<bos><|turn>user\\n{body}<turn|>\\n<|turn>model\\n"

def parse_genes(text: str):
    up, down, su, sd = [], [], set(), set()
    for tok in text.split():
        if tok.startswith('+'):
            g = tok[1:].upper()
            if g in G2I and g not in su:
                up.append(g); su.add(g)
        elif tok.startswith('-'):
            g = tok[1:].upper()
            if g in G2I and g not in sd:
                down.append(g); sd.add(g)
    return up, down

def generate_batch(prompts: list, max_new_tokens: int = 1024, seed: int = 2026) -> list:
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    inputs = tokenizer(prompts, return_tensors='pt', padding=True, add_special_tokens=False).to(model.device)
    in_len = inputs['input_ids'].shape[1]
    with torch.no_grad():
        outputs = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=True,
            temperature=0.7,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=[tokenizer.eos_token_id, EOT_ID],
        )
    return [tokenizer.decode(outputs[i, in_len:], skip_special_tokens=True).strip() for i in range(len(prompts))]

def run_jobs(jobs: list, jsonl_path: Path, batch_size: int = 8, max_new_tokens: int = 1024, base_seed: int = 2026):
    done_ids = set()
    if jsonl_path.is_file():
        with open(jsonl_path, encoding='utf-8') as f:
            for line in f:
                if line.strip():
                    done_ids.add(json.loads(line)['job_id'])
    todo = [j for j in jobs if j['job_id'] not in done_ids]
    print(f'[{jsonl_path.name}] Already done: {len(done_ids)} | Remaining: {len(todo)}')
    if not todo:
        return

    t0, i, cur_bs, completed = time.time(), 0, batch_size, 0
    while i < len(todo):
        chunk = todo[i:i + cur_bs]
        prompts = []
        for j in chunk:
            src_s, base_s = get_source_and_baseline(j['donor'], j['compartment'])
            prompts.append(build_turn_prompt(j['perturbation_text'], src_s, base_s))
        try:
            seed_use = base_seed + i
            texts = generate_batch(prompts, max_new_tokens=max_new_tokens, seed=seed_use)
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if cur_bs == 1:
                raise
            cur_bs = max(1, cur_bs // 2)
            print(f'  CUDA OOM -> batch_size={cur_bs}, retrying...')
            continue

        with open(jsonl_path, 'a', encoding='utf-8') as f:
            for j, txt in zip(chunk, texts):
                up, down = parse_genes(txt)
                rec = {
                    'job_id': j['job_id'], 'part': j['part'], 'donor': j['donor'],
                    'compartment': j['compartment'], 'condition': j['condition'],
                    'drug_class': j.get('drug_class', 'Cytokine'), 'seed': seed_use,
                    'n_up': len(up), 'n_down': len(down), 'up': up, 'down': down,
                }
                f.write(json.dumps(rec) + '\\n')
            f.flush()

        completed += len(chunk)
        i += len(chunk)
        rate = completed / max(time.time() - t0, 1e-6)
        eta = (len(todo) - completed) / max(rate, 1e-6) / 60.0
        print(f'  [{jsonl_path.name}] {completed:3d}/{len(todo)} ({rate*60:.1f} runs/min, ETA {eta:.1f} min) | last={chunk[-1]["job_id"]} (+{len(up)}/-{len(down)})')

BATCH_SIZE = 8
print('Track A Engine Ready!')
"""),

    md_cell("""
---
## PART A — 16 FDA Drugs × 8 Real Human MSK LUAD Patients (`128` runs, ~40–45 min)
All 128 runs are **single-agent FDA drugs on pure malignant human LUAD tumor clusters** (100% in-distribution, resumable per batch of 8).
"""),

    code_cell("""
# 3. Run PART A: 16 FDA Drugs x 8 Real Human MSK LUAD Patients (128 runs)
partA_jobs = []
for drug in MANIFEST['drug_order']:
    dclass = DRUGS[drug]['drug_class']
    ptxt = fmt_drug(drug)
    for donor in MANIFEST['patients_all8']:
        partA_jobs.append({
            'job_id': f'TA_Mal_{donor}_{drug}',
            'part': 'PartA_malignant_16x8',
            'donor': donor,
            'compartment': 'Malignant_Epithelial',
            'condition': drug,
            'drug_class': dclass,
            'perturbation_text': ptxt,
        })

PA_PATH = OUT_DIR / 'trackA_partA_malignant_16x8.jsonl'
print(f'Part A total jobs: {len(partA_jobs)}')
run_jobs(partA_jobs, PA_PATH, batch_size=BATCH_SIZE, max_new_tokens=1024, base_seed=6000)
"""),

    md_cell("""
---
## PART B — Native Human TME Cytokine Antagonism on Matched CAFs & `SPP1+` TAMs (`24` runs, ~8 min)
Tests **`IFNG`**, **`TGFB1`**, and **`IFNG + TGFB1`** directly on real human **`CAF_Fibroblast`** (`COL1A1`/`COL3A1`/`ACTA2`/`FN1`/`POSTN`) and **`TAM_SPP1_GPNMB`** (`SPP1`/`GPNMB`/`CXCL9`/`CXCL10`/`B2M`/`HLA-DRA`) across 4 matched MSK patients (`HTA8_1030`, `HTA8_1023`, `HTA8_1016`, `HTA8_1005`).
"""),

    code_cell("""
# 4. Run PART B: Native Cytokine Antagonism on Matched Patient CAFs & SPP1+ TAMs (24 runs)
partB_jobs = []
for comp in MANIFEST['compartments_cyto']:
    for donor in MANIFEST['patients_cyto4']:
        for cond, glist in MANIFEST['cytokine_arms']:
            partB_jobs.append({
                'job_id': f'TB_{comp}_{donor}_{cond}',
                'part': f'PartB_{comp}',
                'donor': donor,
                'compartment': comp,
                'condition': cond,
                'drug_class': 'Cytokine',
                'perturbation_text': fmt_cytokines(glist),
            })

PB_PATH = OUT_DIR / 'trackA_partB_tme_cytokines_24.jsonl'
print(f'Part B total jobs: {len(partB_jobs)}')
run_jobs(partB_jobs, PB_PATH, batch_size=BATCH_SIZE, max_new_tokens=1024, base_seed=7000)
"""),

    code_cell("""
# 5. Live Biological Discovery Report (Paste Output Back for Full Multi-Omics & 3D Analysis!)
from collections import defaultdict

pa_recs = [json.loads(l) for l in open(PA_PATH, encoding='utf-8') if l.strip()]
pb_recs = [json.loads(l) for l in open(PB_PATH, encoding='utf-8') if l.strip()]

print(f'Completed Part A: {len(pa_recs)}/128 | Completed Part B: {len(pb_recs)}/24\\n')

# --- Table 1: 16-Drug Translational Leaderboard Across 8 Real MSK LUAD Patients ---
by_drug = defaultdict(list)
for r in pa_recs:
    by_drug[r['condition']].append(r)

print('=== PART A: 16 FDA DRUGS x 8 REAL HUMAN MSK LUAD PATIENTS (STAGE-1 ACTIVE PENETRANCE) ===')
hdr = f'{"Drug":16s} | {"Class":11s} | N | B2M+ | HLA+ | CALR+ | TGFB1- | SMAD3- | SERP1- || ESCAPE: SERP1+ | CD274+ | CLEAN_SENS'
print(hdr)
print('-' * len(hdr))
for drug in MANIFEST['drug_order']:
    lst = by_drug[drug]
    n = len(lst)
    if not n: continue
    b2m   = sum('B2M' in r['up'] for r in lst)
    hla   = sum(any(g in r['up'] for g in ('HLA-A','HLA-B','HLA-C')) for r in lst)
    calr  = sum('CALR' in r['up'] for r in lst)
    tgfb  = sum('TGFB1' in r['down'] for r in lst)
    smad  = sum('SMAD3' in r['down'] for r in lst)
    serpd = sum('SERPINE1' in r['down'] for r in lst)
    serpu = sum('SERPINE1' in r['up'] for r in lst)
    pdl1u = sum('CD274' in r['up'] for r in lst)
    # Clean sensitization = (MHC-I or CALR up OR TGFB1/SMAD3/SERPINE1 down) AND ZERO CD274+ AND ZERO SERPINE1+
    clean = sum(
        (('B2M' in r['up'] or any(g in r['up'] for g in ('HLA-A','HLA-B','HLA-C')) or 'CALR' in r['up'])
         or ('TGFB1' in r['down'] or 'SMAD3' in r['down'] or 'SERPINE1' in r['down']))
        and ('CD274' not in r['up']) and ('SERPINE1' not in r['up'])
        for r in lst
    )
    print(f'{drug:16s} | {DRUGS[drug]["drug_class"]:11s} | {n:1d} | {b2m:2d}/{n} | {hla:2d}/{n} | {calr:2d}/{n}  | {tgfb:2d}/{n}   | {smad:2d}/{n}   | {serpd:2d}/{n}   ||         {serpu:2d}/{n}   | {pdl1u:2d}/{n}   | {clean:2d}/{n}')

# --- Table 2: Per-Patient Translational Escape Map (Which Patients Flip?) ---
print('\\n=== PART A: PER-PATIENT ESCAPE & SENSITIZATION PROFILE (ACROSS 16 DRUGS) ===')
by_pat = defaultdict(list)
for r in pa_recs: by_pat[r['donor']].append(r)
for donor in MANIFEST['patients_all8']:
    lst = by_pat[donor]
    m = COHORT['patients'][donor]['metadata']
    b2m_hits = [r['condition'] for r in lst if 'B2M' in r['up']]
    tgfb_hits = [r['condition'] for r in lst if 'TGFB1' in r['down']]
    pdl1_esc = [r['condition'] for r in lst if 'CD274' in r['up']]
    serp_esc = [r['condition'] for r in lst if 'SERPINE1' in r['up']]
    print(f'{donor} ({m["stage"]:4s} {m["tissue_type"]:10s} {m["treatment"]:7s} | B2M={m["pure_mal_B2M"]:.2f}, STK11={m["pure_mal_STK11"]:.2f}):')
    print(f'   B2M+ ({len(b2m_hits):2d}): {b2m_hits}')
    print(f'   TGFB1- ({len(tgfb_hits):2d}): {tgfb_hits}')
    print(f'   CD274+ escape ({len(pdl1_esc):2d}): {pdl1_esc}')
    print(f'   SERPINE1+ escape ({len(serp_esc):2d}): {serp_esc}')

# --- Table 3: Part B Native TME Cytokine Antagonism (CAFs & SPP1+ TAMs) ---
print('\\n=== PART B: NATIVE HUMAN TME CYTOKINE ANTAGONISM (IFNG vs TGFB1 vs IFNG+TGFB1) ===')
def check_g(r, gs):
    u, d = set(r['up']), set(r['down'])
    return ', '.join([f'+{g}(#{r["up"].index(g)+1})' if g in u else f'-{g}(#{r["down"].index(g)+1})' for g in gs if g in u or g in d]) or '(none)'

for comp, gpanel in [
    ('CAF_Fibroblast', ['COL1A1','COL1A2','COL3A1','ACTA2','FN1','POSTN','SERPINE1','SMAD3','TGFB1','IRF1','HLA-A','B2M']),
    ('TAM_SPP1_GPNMB', ['SPP1','GPNMB','CD163','MRC1','APOE','CXCL9','CXCL10','CCL5','STAT1','IRF1','HLA-DRA','B2M','CD274']),
]:
    print(f'\\n[{comp}]')
    for r in pb_recs:
        if r['compartment'] == comp:
            print(f'  {r["donor"]} | {r["condition"]:11s} (+{r["n_up"]:3d}/-{r["n_down"]:3d}) | {check_g(r, gpanel)}')
"""),
]

nb = {
    "nbformat": 4,
    "nbformat_minor": 5,
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.10.0"},
        "accelerator": "GPU",
    },
    "cells": cells,
}

nb_path = ROOT / "02_trackA_real_patient_luad_colab.ipynb"
with open(nb_path, "w", encoding="utf-8") as f:
    json.dump(nb, f, indent=1)
print(f"Generated & AST-verified {nb_path} ({len(cells)} cells)")
