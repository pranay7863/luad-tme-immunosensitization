"""
Generate Study 2 Colab L4 Notebook:
  01_nsclc_tme_cocktails_colab.ipynb
  + study2_manifest.json

Validates all Python cells with ast.parse() before writing.
"""
import ast
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent

DRUGS = {
    "Pitavastatin": {
        "tahoe_name": "Pitavastatin (Calcium)",
        "smiles": "C1C(C1)C2=NC3=CC=CC=C3C(=C2/C=C/[C@@H](O)C[C@@H](O)CC(=O)[O-])C4=CC=C(C=C4)F.C1C(C1)C2=NC3=CC=CC=C3C(=C2/C=C/[C@@H](O)C[C@@H](O)CC(=O)[O-])C4=CC=C(C=C4)F.[Ca+2]",
        "conc_um": 0.5,
        "role": "Lead Axis 1 (HMGCR 4.1nM + NR4A2 120nM -> B2M/MHC-I)",
    },
    "Pravastatin": {
        "tahoe_name": "Pravastatin (sodium)",
        "smiles": "CCC(C)C(=O)OC1CC(C=C2C1C(C(C=C2)C)CCC(CC(CC(=O)[O-])O)O)O.[Na+]",
        "conc_um": 0.5,
        "role": "Hydrophilic statin class comparator (HMGCR)",
    },
    "Ropivacaine": {
        "tahoe_name": "Ropivacaine (hydrochloride monohydrate)",
        "smiles": "CCCN1CCCCC1C(=O)NC2=C(C=CC=C2C)C.O.Cl",
        "conc_um": 0.5,
        "role": "Lead Axis 2/3 (Pipecoloxylidide amide -> CALR up, SMAD3 down)",
    },
    "Levobupivacaine": {
        "tahoe_name": "Levobupivacaine (hydrochloride)",
        "smiles": "CCCCN1CCCCC1C(=O)NC2=C(C=CC=C2C)C.Cl",
        "conc_um": 0.5,
        "role": "Pipecoloxylidide chemical-class replicate (SCN5A)",
    },
    "Lidocaine": {
        "tahoe_name": "Lidocaine (hydrochloride)",
        "smiles": "CCN(CC)CC(=O)NC1=C(C=CC=C1C)C.Cl",
        "conc_um": 0.5,
        "role": "Short-chain amide anesthetic comparator",
    },
    "Trametinib": {
        "tahoe_name": "Trametinib",
        "smiles": "CC1=C2C(=C(N(C1=O)C)NC3=C(C=C(C=C3)I)F)C(=O)N(C(=O)N2C4=CC=CC(=C4)NC(=O)C)C5CC5",
        "conc_um": 0.5,
        "role": "Lead Axis 1/3 (MEK1/2 1.6-3.4nM -> B2M up, TGFB1 down)",
    },
    "Tucatinib": {
        "tahoe_name": "Tucatinib",
        "smiles": "CC1=C(C=CC(=C1)NC2=NC=NC3=C2C=C(C=C3)NC4=NC(CO4)(C)C)OC5=CC6=NC=NN6C=C5",
        "conc_um": 0.5,
        "role": "Lead Axis 1/3 (HER2 2.0nM -> B2M up, SERPINE1 down)",
    },
    "Dabrafenib": {
        "tahoe_name": "Dabrafenib",
        "smiles": "CC(C)(C)C1=NC(=C(S1)C2=NC(=NC=C2)N)C3=C(C(=CC=C3)NS(=O)(=O)C4=C(C=CC=C4F)F)F",
        "conc_um": 0.5,
        "role": "Clinical combination control (with Trametinib, BRAF/RAF1)",
    },
    "Dexamethasone": {
        "tahoe_name": "Dexamethasone",
        "smiles": "CC1CC2C3CCC4=CC(=O)C=CC4(C3(C(CC2(C1(C(=O)CO)O)C)O)F)C",
        "conc_um": 0.5,
        "role": "T-cell immune-suppression & glucocorticoid positive control (NR3C1 0.2nM)",
    },
    "Tofacitinib": {
        "tahoe_name": "Tofacitinib",
        "smiles": "CC1CCN(CC1N(C)C2=NC=NC3=C2C=CN3)C(=O)CC#N",
        "conc_um": 0.5,
        "role": "JAK1/2/3 IFN-pathway blockade positive control",
    },
    "Homoharringtonine": {
        "tahoe_name": "Homoharringtonine",
        "smiles": "CC(C)(CCCC(CC(=O)OC)(C(=O)OC1C2C3=CC4=C(C=C3CCN5C2(CCC5)C=C1OC)OCO4)O)O",
        "conc_um": 0.5,
        "role": "Non-selective cytotoxic translation-inhibitor control",
    },
    "Aspirin": {
        "tahoe_name": "Aspirin",
        "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
        "conc_um": 0.5,
        "role": "Negative specificity control (PTGS1/2)",
    },
}

# Verify Pravastatin exact SMILES from Tahoe drug_metadata.csv
import pandas as pd
tdf = pd.read_csv(ROOT.parent / "data" / "tahoe_metadata" / "drug_metadata.csv")
tmap = {str(r["drug"]).strip(): str(r["canonical_smiles"]).strip() for _, r in tdf.iterrows()}
for k, v in DRUGS.items():
    tn = v["tahoe_name"]
    if tn in tmap:
        v["smiles"] = tmap[tn]
    else:
        raise ValueError(f"Missing exact Tahoe drug name: {tn}")

MANIFEST = {
    "study_id": "study2_nsclc_tme_cocktails_v1",
    "dataset": "HTAN MSK Lung Adenocarcinoma (Nature Immunology 2023; CZ CELLxGENE d41f45c1-1b7b-4573-a998-ac5c5acb1647; DOI: 10.1038/s41590-023-01504-2)",
    "cohort_file": "htan_msk_luad_cohort.json",
    "patients_all8": ["HTA8_1029", "HTA8_1031", "HTA8_1028", "HTA8_1030", "HTA8_1023", "HTA8_1016", "HTA8_1005", "HTA8_1027"],
    "patients_cold4_tgfb1": ["HTA8_1029", "HTA8_1031", "HTA8_1028", "HTA8_1030"],
    "patients_matched6_tme": ["HTA8_1028", "HTA8_1030", "HTA8_1023", "HTA8_1016", "HTA8_1005", "HTA8_1027"],
    "patients_persister2": ["HTA8_1030", "HTA8_1031"],
    "drugs": DRUGS,
    "cocktails_6": [
        ("Pitavastatin+Ropivacaine", ["Pitavastatin", "Ropivacaine"]),
        ("Pitavastatin+Tucatinib", ["Pitavastatin", "Tucatinib"]),
        ("Trametinib+Ropivacaine", ["Trametinib", "Ropivacaine"]),
        ("Trametinib+Tucatinib", ["Trametinib", "Tucatinib"]),
        ("Pitavastatin+Trametinib", ["Pitavastatin", "Trametinib"]),
        ("Levobupivacaine+Pitavastatin", ["Levobupivacaine", "Pitavastatin"]),
    ],
    "marker_panel": {
        "mhc1_ifn": ["B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "TAP1", "TAP2", "PSMB8", "PSMB9", "NLRC5", "STAT1", "IRF1", "ISG15"],
        "icd_er": ["CALR", "HMGB1", "HSPA5", "DDIT3", "ATF4", "XBP1", "PPP1R15A"],
        "tgfb_emt_caf": ["SMAD3", "SMAD2", "SMAD7", "TGFB1", "TGFBR1", "SERPINE1", "COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "POSTN", "FAP", "VIM", "SNAI1", "SNAI2", "LOXL2", "TAGLN", "MMP2"],
        "checkpoints": ["CD274", "PDCD1LG2", "LGALS9", "NT5E", "IDO1", "CD47"],
        "tam_polarity": ["SPP1", "GPNMB", "CD163", "MRC1", "MSR1", "APOE", "CXCL9", "CXCL10", "CCL5", "IL1B", "TNF", "HLA-DRA", "CD86"],
        "cd8_effector_exhaust": ["GZMB", "GZMA", "PRF1", "GNLY", "NKG7", "IFNG", "CCL4", "PDCD1", "LAG3", "HAVCR2", "TOX", "TIGIT", "TSC22D3", "FKBP5", "MKI67"],
        "target_pd": ["HMGCR", "HMGCS1", "LDLR", "SQLE", "INSIG1", "NR4A2", "DUSP6", "ETV4", "ETV5", "SPRY2", "MYC", "CCND1"],
    },
}

manifest_path = ROOT / "study2_manifest.json"
with open(manifest_path, "w", encoding="utf-8") as f:
    json.dump(MANIFEST, f, indent=2)
print(f"Wrote {manifest_path}")

def md_cell(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": [line + "\n" for line in text.strip().split("\n")]}

def code_cell(code: str) -> dict:
    # Validate syntax cleanly with ast.parse (strip Colab ! magic lines first)
    cleaned = "\n".join(line if not line.lstrip().startswith("!") else "pass" for line in code.strip().split("\n"))
    ast.parse(cleaned)
    return {"cell_type": "code", "execution_count": None, "metadata": {}, "outputs": [], "source": [line + "\n" for line in code.strip().split("\n")]}

cells = [
    md_cell("""
# Study 2: Multi-Cell Human NSCLC Tumor Microenvironment (TME) Immuno-Sensitizing Cocktail Discovery

**Cohort:** Real human Lung Adenocarcinoma (LUAD) single-cell RNA-seq from **Memorial Sloan Kettering HTAN** (*Nature Immunology* 2023, DOI `10.1038/s41590-023-01504-2`, `82,991` cells, `23` patients; verified 100% intact `B2M`/`HLA-A/B/C`/`CALR`/`SMAD3`/`SERPINE1`/`SPP1`/`COL1A1`/`GZMB` raw UMI counts).

**Biological Hypothesis:** Orthogonal 2-drug FDA generic/targeted cocktails (e.g., `Pitavastatin + Ropivacaine`, `Trametinib + Ropivacaine`, `Pitavastatin + Tucatinib`) can simultaneously:
1. **Unlock all 3 immune-evasion locks in real human malignant LUAD cells** (`B2M`/`HLA` up, `CALR` up, `SMAD3`/`SERPINE1`/`TGFB1` down) with `0%` persister escape and `0%` `CD274`/PD-L1 surge—even under active `TGFB1` TME pressure,
2. **Collapse the fibrotic CAF T-cell exclusion barrier** (`COL1A1`/`ACTA2`/`FN1`/`SERPINE1`/`SMAD3` down),
3. **Reprogram immunosuppressive `SPP1+/GPNMB+` TAMs** toward anti-tumor antigen-presenting/chemokine polarity (`Bill et al. Science 2023`), and
4. **Spare tumor-infiltrating `CD8+` cytotoxic T cells** (`GZMB`/`PRF1`/`GNLY`/`IFNG` preserved, unlike `Dexamethasone` and `Homoharringtonine`).

**Execution Budget (~10–12 min total on Colab NVIDIA L4, fully resumable via Google Drive JSONL):**
- **Stage 0 (40 runs, ~45 sec):** Biological Sanity, Cytokine, Decoder (`tahoe` vs `emeraldbay`), Order-Invariance & T-Cell Selectivity Gate (**RUN & INSPECT FIRST!**)
- **Stage 1 (144 runs, ~2.5 min):** 8-Patient Pure Malignant LUAD Matrix (14 conditions) + 4-Patient Active `TGFB1` TME Resistance Challenge
- **Stage 2 (180 runs, ~3 min):** Matched 6-Patient Multi-Cell TME Ecosystem (`CAF_Fibroblast`, `TAM_SPP1_GPNMB`, `CD8_T_Cell`)
- **Stage 3 (144 runs, ~2.5 min):** 20 Individual Metastatic Patient Single Cells (`HTA8_1030` + `HTA8_1031`) Persister Tail + 3-Seed Reproducibility
"""),

    code_cell("""
# 1. Mount Google Drive, Check GPU & Install Minimal HF Dependencies (Zero Colab Conflicts)
from google.colab import drive
drive.mount('/content/drive')

!pip install -q -U transformers accelerate safetensors huggingface_hub scipy scikit-learn

import torch
print('PyTorch:', torch.__version__, '| CUDA:', torch.cuda.is_available())
if torch.cuda.is_available():
    print('GPU:', torch.cuda.get_device_name(0), '| VRAM:', round(torch.cuda.get_device_properties(0).total_memory / 1e9, 1), 'GB')
"""),

    code_cell("""
# 2. Load Verified HTAN MSK Patient Cohort, Manifest & Batched Checkpointed CellGemma Engine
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

# Upload these two small files (<7 MB total) into /content/drive/MyDrive/CellGemma/study2_nsclc_tme/:
#   1) htan_msk_luad_cohort.json  (6.86 MB)
#   2) study2_manifest.json       (5 KB)
COHORT_PATH = STUDY_DIR / 'htan_msk_luad_cohort.json'
MANIFEST_PATH = STUDY_DIR / 'study2_manifest.json'
assert COHORT_PATH.is_file(), f'Missing {COHORT_PATH} -- upload htan_msk_luad_cohort.json to Drive first!'
assert MANIFEST_PATH.is_file(), f'Missing {MANIFEST_PATH} -- upload study2_manifest.json to Drive first!'

with open(COHORT_PATH, encoding='utf-8') as f:
    COHORT = json.load(f)
with open(MANIFEST_PATH, encoding='utf-8') as f:
    MANIFEST = json.load(f)

GENES = [g.upper() for g in COHORT['genes']]
G2I = {g: i for i, g in enumerate(GENES)}
DRUGS = MANIFEST['drugs']
print(f"Loaded HTAN MSK cohort: {len(COHORT['patients'])} patients, {len(GENES)} genes, {sum(len(v) for v in COHORT['single_cells_persister_panel'].values())} single cells")

def resolve_asset(rel_path: str) -> str:
    cand = DATA_DIR / rel_path
    return str(cand) if cand.is_file() else hf_hub_download(MODEL_ID, rel_path)

def load_json_asset(rel_path: str):
    with open(resolve_asset(rel_path), encoding='utf-8') as f:
        return json.load(f)

kg_sentences = load_json_asset('kg_sentences.json')
_mean_cache = {}

def get_mean_vec(decoder_name: str) -> np.ndarray:
    if decoder_name not in _mean_cache:
        if decoder_name == 'zero':
            _mean_cache[decoder_name] = np.zeros(len(GENES), dtype=np.float32)
        else:
            raw = load_json_asset(f'decoders/{decoder_name}/mean_delta_global.json')
            md = {k.upper(): float(v) for k, v in raw.items()}
            _mean_cache[decoder_name] = np.array([md.get(g, 0.0) for g in GENES], dtype=np.float32)
    return _mean_cache[decoder_name]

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

_cell_prompt_cache = {}
def get_source_and_baseline(cell_key: str, expr_list: list, decoder_name: str):
    ck = (cell_key, decoder_name)
    if ck not in _cell_prompt_cache:
        ctrl = np.array(expr_list, dtype=np.float32)
        base = np.maximum(0.0, ctrl + get_mean_vec(decoder_name))
        _cell_prompt_cache[ck] = (top_k_genes(ctrl, 1000), top_k_genes(base, 1000))
    return _cell_prompt_cache[ck]

def fmt_drug(short_name: str, conc_override=None) -> str:
    d = DRUGS[short_name]
    c = d['conc_um'] if conc_override is None else conc_override
    return f"Drug name: {d['tahoe_name']}\\nDrug SMILES: {d['smiles']}\\nConcentration: {c} uM"

def fmt_combo(drug_names: list, conc_override=None) -> str:
    return '\\n\\n'.join(fmt_drug(dn, conc_override=conc_override) for dn in drug_names)

def fmt_cytokine(gene: str, style: str = 'raw') -> str:
    # Official CellGemma README line 343: cytokine gene name followed by its KG sentence.
    # kg_sentences[gene] already begins with f'{gene} {gene} functional ...'
    s = kg_sentences[gene].strip()
    return f"Cytokine: {s}" if style == 'prefixed' else s

def fmt_tgfb1_plus_drugs(drug_names: list, cyto_style: str = 'raw') -> str:
    blocks = [fmt_cytokine('TGFB1', style=cyto_style)] + [fmt_drug(dn) for dn in drug_names]
    return '\\n\\n'.join(blocks)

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

def generate_batch(prompts: list, temperature: float = 0.7, max_new_tokens: int = 1536, seed: int = 42) -> list:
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
            temperature=temperature,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=[tokenizer.eos_token_id, EOT_ID],
        )
    return [tokenizer.decode(outputs[i, in_len:], skip_special_tokens=True).strip() for i in range(len(prompts))]

def resolve_expr(job: dict) -> list:
    if job['cell_scope'] == 'pseudobulk':
        return COHORT['patients'][job['donor']]['compartments'][job['compartment']]['expression']
    else:
        return COHORT['single_cells_persister_panel'][job['donor']][job['sc_rank']]['expression']

def run_stage_jobs(jobs: list, jsonl_path: Path, batch_size: int = 8, max_new_tokens: int = 1536, base_seed: int = 2026):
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
        first = todo[i]
        seed_grp = first.get('explicit_seed')
        chunk = []
        while i + len(chunk) < len(todo) and len(chunk) < cur_bs:
            cand = todo[i + len(chunk)]
            if cand.get('explicit_seed') != seed_grp:
                break
            chunk.append(cand)

        prompts = []
        for j in chunk:
            ckey = f"{j['cell_scope']}:{j['donor']}:{j['compartment']}:{j.get('sc_rank', -1)}"
            src_s, base_s = get_source_and_baseline(ckey, resolve_expr(j), j['decoder'])
            prompts.append(build_turn_prompt(j['perturbation_text'], src_s, base_s))

        try:
            seed_use = seed_grp if seed_grp is not None else (base_seed + i)
            texts = generate_batch(prompts, temperature=0.7, max_new_tokens=max_new_tokens, seed=seed_use)
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if cur_bs == 1:
                raise
            cur_bs = max(1, cur_bs // 2)
            print(f'  CUDA OOM -> batch_size reduced to {cur_bs}, retrying...')
            continue

        with open(jsonl_path, 'a', encoding='utf-8') as f:
            for j, txt in zip(chunk, texts):
                up, down = parse_genes(txt)
                rec = {
                    'job_id': j['job_id'],
                    'stage': j['stage'],
                    'donor': j['donor'],
                    'compartment': j['compartment'],
                    'cell_scope': j['cell_scope'],
                    'sc_rank': j.get('sc_rank', -1),
                    'decoder': j['decoder'],
                    'condition': j['condition'],
                    'drugs': j.get('drugs', []),
                    'seed': seed_use,
                    'n_up': len(up),
                    'n_down': len(down),
                    'up': up,
                    'down': down,
                }
                f.write(json.dumps(rec) + '\\n')
            f.flush()

        completed += len(chunk)
        i += len(chunk)
        rate = completed / max(time.time() - t0, 1e-6)
        eta = (len(todo) - completed) / max(rate, 1e-6) / 60.0
        print(f'  [{jsonl_path.name}] {completed}/{len(todo)} ({rate*60:.1f} runs/min, ETA {eta:.1f} min) | last={chunk[-1]["job_id"]} (+{len(up)}/-{len(down)})')

BATCH_SIZE = 8
print('Study 2 Multi-Cell TME Engine Ready!')
"""),

    md_cell("""
---
## STAGE 0 — 5-Minute Biological Sanity, Cytokine, Decoder & Combinatorial Gate (`40` runs, ~45 seconds)
**STOP AND INSPECT THE SCORECARD AFTER CELL 3 BEFORE RUNNING STAGES 1–3!**
We test:
- **0A Cytokine Fidelity:** `IFNG` and `TGFB1` on real patient malignant (`HTA8_1030`) and CAF (`HTA8_1016`) cells (both raw KG and `Cytokine:` prefix, plus `parse` vs `tahoe` baseline).
- **0B Combinatorial & Decoder Calibration (`tahoe` vs `emeraldbay`):** `Trametinib`, `Dabrafenib`, `Trametinib+Dabrafenib`, `Pitavastatin`, `Ropivacaine`, `Pitavastatin+Ropivacaine` on `HTA8_1030` Malignant.
- **0C Order-Invariance & 3-Seed Check:** `Pitavastatin+Ropivacaine` vs `Ropivacaine+Pitavastatin` across seeds `101, 202, 303`.
- **0D CD8+ T-Cell & CAF Selectivity Controls:** `Dexamethasone`, `Tofacitinib`, `Homoharringtonine`, `Aspirin`, `Pitavastatin+Ropivacaine`, `Trametinib+Ropivacaine` on `HTA8_1005` `CD8_T_Cell` and `HTA8_1016` `CAF_Fibroblast`.
"""),

    code_cell("""
# 3. Run STAGE 0 Biological Gate (40 runs, ~45 sec on L4) & Print Live Scorecard
stage0_jobs = []

# 0A: Cytokine positive controls (10 runs)
for g in ['IFNG', 'TGFB1']:
    for style in ['raw', 'prefixed']:
        stage0_jobs.append({
            'job_id': f'S0A_HTA8_1030_Mal_{g}_{style}_tahoe',
            'stage': 'S0A_cyto', 'donor': 'HTA8_1030', 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': 'tahoe', 'condition': f'{g}_{style}',
            'drugs': [g], 'perturbation_text': fmt_cytokine(g, style=style), 'explicit_seed': 101,
        })
    stage0_jobs.append({
        'job_id': f'S0A_HTA8_1030_Mal_{g}_raw_parse',
        'stage': 'S0A_cyto', 'donor': 'HTA8_1030', 'compartment': 'Malignant_Epithelial',
        'cell_scope': 'pseudobulk', 'decoder': 'parse', 'condition': f'{g}_parse',
        'drugs': [g], 'perturbation_text': fmt_cytokine(g, style='raw'), 'explicit_seed': 101,
    })
    stage0_jobs.append({
        'job_id': f'S0A_HTA8_1016_CAF_{g}_raw_tahoe',
        'stage': 'S0A_cyto', 'donor': 'HTA8_1016', 'compartment': 'CAF_Fibroblast',
        'cell_scope': 'pseudobulk', 'decoder': 'tahoe', 'condition': f'{g}_CAF',
        'drugs': [g], 'perturbation_text': fmt_cytokine(g, style='raw'), 'explicit_seed': 101,
    })
    stage0_jobs.append({
        'job_id': f'S0A_HTA8_1016_CAF_{g}_prefixed_tahoe',
        'stage': 'S0A_cyto', 'donor': 'HTA8_1016', 'compartment': 'CAF_Fibroblast',
        'cell_scope': 'pseudobulk', 'decoder': 'tahoe', 'condition': f'{g}_CAF_pref',
        'drugs': [g], 'perturbation_text': fmt_cytokine(g, style='prefixed'), 'explicit_seed': 101,
    })

# 0B: Decoder calibration (tahoe vs emeraldbay) & 2-drug combinatorial check (12 runs)
for dec in ['tahoe', 'emeraldbay']:
    for cond, dlist in [
        ('Trametinib', ['Trametinib']),
        ('Dabrafenib', ['Dabrafenib']),
        ('Trametinib+Dabrafenib', ['Trametinib', 'Dabrafenib']),
        ('Pitavastatin', ['Pitavastatin']),
        ('Ropivacaine', ['Ropivacaine']),
        ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
    ]:
        stage0_jobs.append({
            'job_id': f'S0B_HTA8_1030_Mal_{cond}_{dec}',
            'stage': 'S0B_combo_dec', 'donor': 'HTA8_1030', 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': dec, 'condition': cond,
            'drugs': dlist, 'perturbation_text': fmt_combo(dlist), 'explicit_seed': 101,
        })

# 0C: Order invariance (A+B vs B+A) x 3 seeds (6 runs)
for seed in [101, 202, 303]:
    for cond, dlist in [
        ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
        ('Ropivacaine+Pitavastatin', ['Ropivacaine', 'Pitavastatin']),
    ]:
        stage0_jobs.append({
            'job_id': f'S0C_HTA8_1030_Mal_{cond}_s{seed}',
            'stage': 'S0C_order_seed', 'donor': 'HTA8_1030', 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': 'tahoe', 'condition': cond,
            'drugs': dlist, 'perturbation_text': fmt_combo(dlist), 'explicit_seed': seed,
        })

# 0D: CD8+ T-cell & CAF Selectivity Gate (12 runs)
for donor, comp in [('HTA8_1005', 'CD8_T_Cell'), ('HTA8_1016', 'CAF_Fibroblast')]:
    for cond, dlist in [
        ('Dexamethasone', ['Dexamethasone']),
        ('Tofacitinib', ['Tofacitinib']),
        ('Homoharringtonine', ['Homoharringtonine']),
        ('Aspirin', ['Aspirin']),
        ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
        ('Trametinib+Ropivacaine', ['Trametinib', 'Ropivacaine']),
    ]:
        stage0_jobs.append({
            'job_id': f'S0D_{donor}_{comp}_{cond}',
            'stage': 'S0D_selectivity', 'donor': donor, 'compartment': comp,
            'cell_scope': 'pseudobulk', 'decoder': 'tahoe', 'condition': cond,
            'drugs': dlist, 'perturbation_text': fmt_combo(dlist), 'explicit_seed': 101,
        })

S0_PATH = OUT_DIR / 'stage0_gate.jsonl'
print(f'Total Stage 0 Gate jobs: {len(stage0_jobs)}')
run_stage_jobs(stage0_jobs, S0_PATH, batch_size=BATCH_SIZE)

# --- LIVE STAGE 0 BIOLOGICAL SCORECARD ---
recs = {r['job_id']: r for r in (json.loads(l) for l in open(S0_PATH, encoding='utf-8') if l.strip())}
def check_genes(rec, genes):
    u, d = set(rec['up']), set(rec['down'])
    out = []
    for g in genes:
        if g in u: out.append(f'+{g}(#{rec["up"].index(g)+1})')
        elif g in d: out.append(f'-{g}(#{rec["down"].index(g)+1})')
    return ', '.join(out) if out else '(none)'

print('\\n================ STAGE 0 BIOLOGICAL GATE SCORECARD ================')
print('\\n[0A] CYTOKINE FIDELITY (IFNG -> STAT1/IRF1/B2M/HLA/CD274; TGFB1 -> SERPINE1/SMAD7/FN1/COL1A1):')
for jid, r in recs.items():
    if r['stage'] == 'S0A_cyto':
        hits = check_genes(r, ['B2M','HLA-A','HLA-B','STAT1','IRF1','ISG15','CD274','SERPINE1','SMAD3','SMAD7','FN1','COL1A1','ACTA2','TGFB1'])
        print(f"  {jid:44s} (+{r['n_up']:3d}/-{r['n_down']:3d}) | {hits}")

print('\\n[0B] COMBINATORIAL & DECODER CALIBRATION (tahoe vs emeraldbay):')
for jid, r in recs.items():
    if r['stage'] == 'S0B_combo_dec':
        hits = check_genes(r, ['B2M','HLA-A','CALR','SMAD3','SERPINE1','TGFB1','CD274','HMGCR','HMGCS1','LDLR','DUSP6','ETV4'])
        print(f"  {jid:48s} (+{r['n_up']:3d}/-{r['n_down']:3d}) | {hits}")

print('\\n[0C] ORDER INVARIANCE (Pitavastatin+Ropivacaine vs Ropivacaine+Pitavacaine, 3 seeds):')
for seed in [101, 202, 303]:
    r1 = recs[f'S0C_HTA8_1030_Mal_Pitavastatin+Ropivacaine_s{seed}']
    r2 = recs[f'S0C_HTA8_1030_Mal_Ropivacaine+Pitavacaine_s{seed}']
    s1, s2 = set(r1['up'] + r1['down']), set(r2['up'] + r2['down'])
    jac = len(s1 & s2) / max(len(s1 | s2), 1)
    print(f"  seed={seed}: Jaccard={jac:.3f} | A+B: {check_genes(r1, ['B2M','CALR','SMAD3','SERPINE1','CD274','HMGCR','LDLR'])} || B+A: {check_genes(r2, ['B2M','CALR','SMAD3','SERPINE1','CD274','HMGCR','LDLR'])}")

print('\\n[0D] CD8+ T-CELL & CAF SELECTIVITY GATE:')
for jid, r in recs.items():
    if r['stage'] == 'S0D_selectivity':
        genes_check = ['GZMB','PRF1','GNLY','NKG7','IFNG','TSC22D3','FKBP5','PDCD1','B2M','CALR','SMAD3'] if 'CD8' in jid else ['COL1A1','COL1A2','COL3A1','ACTA2','FN1','POSTN','SERPINE1','SMAD3','TGFB1','CALR','B2M']
        print(f"  {jid:48s} (+{r['n_up']:3d}/-{r['n_down']:3d}) | {check_genes(r, genes_check)}")
"""),

    md_cell("""
---
## STAGE 1 — Multi-Patient Human Malignant LUAD Matrix & Active `TGFB1` Challenge (`144` runs, ~2.5 min)
*Set `CHOSEN_DECODER` and `CHOSEN_CYTO_STYLE` below based on Stage 0 Scorecard (defaults: `'tahoe'` and `'raw'`).*
- **Stage 1A (`112` runs):** All **8 curated MSK human LUAD patients** (`HTA8_1029`..`HTA8_1027`) × **14 conditions** (8 monotherapies including class comparators `Pravastatin`, `Lidocaine`, `Levobupivacaine`, `Aspirin` + 6 orthogonal 2-drug cocktails).
- **Stage 1B (`32` runs):** **4 hardest Stage III/IV immune-cold patients** (`HTA8_1029`, `HTA8_1031`, `HTA8_1028`, `HTA8_1030`) under **active `TGFB1` TME pressure** (`TGFB1` alone vs 4 monotherapy rescues vs 3 orthogonal 2-drug cocktail rescues).
"""),

    code_cell("""
# 4. Run STAGE 1: 8-Patient Malignant LUAD Matrix (112 runs) + Active TGFB1 Challenge (32 runs)
CHOSEN_DECODER = 'tahoe'     # Update to 'emeraldbay' only if Stage 0B shows emeraldbay superior
CHOSEN_CYTO_STYLE = 'raw'    # Update to 'prefixed' if Stage 0A shows prefixed stronger

stage1_jobs = []
monos_8 = ['Pitavastatin', 'Pravastatin', 'Ropivacaine', 'Levobupivacaine', 'Lidocaine', 'Trametinib', 'Tucatinib', 'Aspirin']
cocktails_6 = MANIFEST['cocktails_6']

# 1A: 8 patients x 14 conditions = 112 runs
for donor in MANIFEST['patients_all8']:
    for dn in monos_8:
        stage1_jobs.append({
            'job_id': f'S1A_{donor}_Mal_{dn}',
            'stage': 'S1A_mal_mono', 'donor': donor, 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': CHOSEN_DECODER, 'condition': dn,
            'drugs': [dn], 'perturbation_text': fmt_drug(dn),
        })
    for cname, dlist in cocktails_6:
        stage1_jobs.append({
            'job_id': f'S1A_{donor}_Mal_{cname}',
            'stage': 'S1A_mal_cocktail', 'donor': donor, 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': CHOSEN_DECODER, 'condition': cname,
            'drugs': dlist, 'perturbation_text': fmt_combo(dlist),
        })

# 1B: 4 hardest Stage III/IV immune-cold patients under active TGFB1 pressure = 32 runs
tgfb1_arms = [
    ('TGFB1_only', []),
    ('TGFB1+Pitavastatin', ['Pitavastatin']),
    ('TGFB1+Ropivacaine', ['Ropivacaine']),
    ('TGFB1+Trametinib', ['Trametinib']),
    ('TGFB1+Tucatinib', ['Tucatinib']),
    ('TGFB1+Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
    ('TGFB1+Trametinib+Ropivacaine', ['Trametinib', 'Ropivacaine']),
    ('TGFB1+Pitavastatin+Tucatinib', ['Pitavastatin', 'Tucatinib']),
]
for donor in MANIFEST['patients_cold4_tgfb1']:
    for cond, dlist in tgfb1_arms:
        ptxt = fmt_cytokine('TGFB1', style=CHOSEN_CYTO_STYLE) if not dlist else fmt_tgfb1_plus_drugs(dlist, cyto_style=CHOSEN_CYTO_STYLE)
        stage1_jobs.append({
            'job_id': f'S1B_{donor}_Mal_{cond}',
            'stage': 'S1B_tgfb1_challenge', 'donor': donor, 'compartment': 'Malignant_Epithelial',
            'cell_scope': 'pseudobulk', 'decoder': CHOSEN_DECODER, 'condition': cond,
            'drugs': ['TGFB1'] + dlist, 'perturbation_text': ptxt,
        })

S1_PATH = OUT_DIR / 'stage1_malignant_matrix.jsonl'
print(f'Total Stage 1 jobs: {len(stage1_jobs)}')
run_stage_jobs(stage1_jobs, S1_PATH, batch_size=BATCH_SIZE, base_seed=3100)
"""),

    md_cell("""
---
## STAGE 2 — Matched Multi-Cell TME Ecosystem Screen: CAFs, `SPP1+` TAMs, and `CD8+` T Cells (`180` runs, ~3 min)
Tests **10 perturbations** (4 leads, 4 orthogonal 2-drug cocktails, plus `Dexamethasone` [immune-suppression control] and `Homoharringtonine` [cytotoxic control]) across **6 matched MSK patients** (`HTA8_1028`, `HTA8_1030`, `HTA8_1023`, `HTA8_1016`, `HTA8_1005`, `HTA8_1027`) in all 3 non-malignant TME compartments from the **same tumors**:
1. **`CAF_Fibroblast`** — Can cocktails suppress `COL1A1`, `COL3A1`, `ACTA2`, `FN1`, `POSTN`, `SERPINE1`, `SMAD3`?
2. **`TAM_SPP1_GPNMB`** — Can cocktails shift `SPP1/GPNMB` immunosuppressive TAMs toward `CXCL9`/`B2M`/`HLA-DRA`?
3. **`CD8_T_Cell`** — Do cocktails preserve `GZMB`/`PRF1`/`GNLY`/`NKG7`/`IFNG` effector function without exhaustion?
"""),

    code_cell("""
# 5. Run STAGE 2: Matched 6-Patient Multi-Cell TME Ecosystem (180 runs)
stage2_arms = [
    ('Pitavastatin', ['Pitavastatin']),
    ('Ropivacaine', ['Ropivacaine']),
    ('Trametinib', ['Trametinib']),
    ('Tucatinib', ['Tucatinib']),
    ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
    ('Pitavastatin+Tucatinib', ['Pitavastatin', 'Tucatinib']),
    ('Trametinib+Ropivacaine', ['Trametinib', 'Ropivacaine']),
    ('Trametinib+Tucatinib', ['Trametinib', 'Tucatinib']),
    ('Dexamethasone', ['Dexamethasone']),
    ('Homoharringtonine', ['Homoharringtonine']),
]

stage2_jobs = []
for comp in ['CAF_Fibroblast', 'TAM_SPP1_GPNMB', 'CD8_T_Cell']:
    for donor in MANIFEST['patients_matched6_tme']:
        if comp not in COHORT['patients'][donor]['compartments']:
            continue
        for cond, dlist in stage2_arms:
            stage2_jobs.append({
                'job_id': f'S2_{donor}_{comp}_{cond}',
                'stage': f'S2_{comp}', 'donor': donor, 'compartment': comp,
                'cell_scope': 'pseudobulk', 'decoder': CHOSEN_DECODER, 'condition': cond,
                'drugs': dlist, 'perturbation_text': fmt_combo(dlist),
            })

S2_PATH = OUT_DIR / 'stage2_tme_ecosystem.jsonl'
print(f'Total Stage 2 jobs: {len(stage2_jobs)}')
run_stage_jobs(stage2_jobs, S2_PATH, batch_size=BATCH_SIZE, base_seed=4200)
"""),

    md_cell("""
---
## STAGE 3 — Real Metastatic Single-Cell Persister Tail (`20` cells × `6` arms = `120` runs) & 3-Seed Reproducibility (`24` runs)
Quantifies **true single-cell penetrance & persister escape rate (%)** and **adaptive `CD274` (PD-L1) surge rate (%)** across 20 individual real human metastatic tumor cells (`10` stratified across baseline `B2M` deciles from `HTA8_1030` + `10` from `HTA8_1031`), plus 3-seed + order-swap confirmation on our top 4 orthogonal 2-drug cocktails.
"""),

    code_cell("""
# 6. Run STAGE 3: Single-Cell Persister Tail (120 runs) + 3-Seed Cocktail Verification (24 runs)
stage3_jobs = []
persister_arms = [
    ('Pitavastatin', ['Pitavastatin']),
    ('Ropivacaine', ['Ropivacaine']),
    ('Trametinib', ['Trametinib']),
    ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
    ('Trametinib+Ropivacaine', ['Trametinib', 'Ropivacaine']),
    ('Pitavastatin+Tucatinib', ['Pitavastatin', 'Tucatinib']),
]
for donor in MANIFEST['patients_persister2']:
    for sc_rank in range(len(COHORT['single_cells_persister_panel'][donor])):
        for cond, dlist in persister_arms:
            stage3_jobs.append({
                'job_id': f'S3A_{donor}_sc{sc_rank:02d}_{cond}',
                'stage': 'S3A_persister_sc', 'donor': donor, 'compartment': 'Malignant_Epithelial',
                'cell_scope': 'single_cell', 'sc_rank': sc_rank,
                'decoder': CHOSEN_DECODER, 'condition': cond,
                'drugs': dlist, 'perturbation_text': fmt_combo(dlist),
            })

# 3B: 3-seed stability + order-swap on top 4 cocktails across HTA8_1030 & HTA8_1028 (24 runs)
top4_swapped = [
    ('Pitavastatin+Ropivacaine', ['Pitavastatin', 'Ropivacaine']),
    ('Ropivacaine+Pitavastatin', ['Ropivacaine', 'Pitavastatin']),
    ('Trametinib+Ropivacaine', ['Trametinib', 'Ropivacaine']),
    ('Pitavastatin+Tucatinib', ['Pitavastatin', 'Tucatinib']),
]
for donor in ['HTA8_1030', 'HTA8_1028']:
    for seed in [501, 602, 703]:
        for cond, dlist in top4_swapped:
            stage3_jobs.append({
                'job_id': f'S3B_{donor}_Mal_{cond}_s{seed}',
                'stage': 'S3B_seed_stability', 'donor': donor, 'compartment': 'Malignant_Epithelial',
                'cell_scope': 'pseudobulk', 'decoder': CHOSEN_DECODER, 'condition': cond,
                'drugs': dlist, 'perturbation_text': fmt_combo(dlist), 'explicit_seed': seed,
            })

S3_PATH = OUT_DIR / 'stage3_persister_and_seeds.jsonl'
print(f'Total Stage 3 jobs: {len(stage3_jobs)}')
run_stage_jobs(stage3_jobs, S3_PATH, batch_size=BATCH_SIZE, base_seed=5300)
"""),

    code_cell("""
# 7. Quick End-of-Run Summary Table (Before Downloading JSONLs for Full Local Multi-Omics Analysis)
from collections import defaultdict

all_files = sorted(OUT_DIR.glob('stage*.jsonl'))
total_recs = []
for fp in all_files:
    recs = [json.loads(l) for l in open(fp, encoding='utf-8') if l.strip()]
    print(f'{fp.name:35s}: {len(recs):4d} completed simulations')
    total_recs.extend(recs)
print(f'\\nGRAND TOTAL COMPLETED: {len(total_recs)} simulations saved safely in {OUT_DIR}')

# Instant Stage 1A (8-Patient Malignant) 3-Axis Penetrance Preview
s1a = [r for r in total_recs if r['stage'] in ('S1A_mal_mono', 'S1A_mal_cocktail')]
if s1a:
    print('\\n=== STAGE 1A PREVIEW: 8-PATIENT MALIGNANT 3-AXIS ACTIVE STAGE-1 PENETRANCE ===')
    by_cond = defaultdict(list)
    for r in s1a: by_cond[r['condition']].append(r)
    print(f'{"Condition":30s} |  N | B2M+ | CALR+ | SMAD3- | SERP1- | TGFB1- | CD274+ | ALL-3-AXES')
    print('-' * 95)
    for cond, lst in sorted(by_cond.items()):
        n = len(lst)
        b2m = sum('B2M' in r['up'] for r in lst)
        calr = sum('CALR' in r['up'] for r in lst)
        smad = sum('SMAD3' in r['down'] for r in lst)
        serp = sum('SERPINE1' in r['down'] for r in lst)
        tgfb = sum('TGFB1' in r['down'] for r in lst)
        pdl1 = sum('CD274' in r['up'] for r in lst)
        all3 = sum(('B2M' in r['up']) and ('CALR' in r['up']) and (('SMAD3' in r['down']) or ('SERPINE1' in r['down']) or ('TGFB1' in r['down'])) for r in lst)
        print(f'{cond:30s} | {n:2d} | {b2m:2d}/{n} | {calr:2d}/{n}  | {smad:2d}/{n}   | {serp:2d}/{n}   | {tgfb:2d}/{n}   | {pdl1:2d}/{n}   | {all3:2d}/{n}')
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

nb_path = ROOT / "01_nsclc_tme_cocktails_colab.ipynb"
with open(nb_path, "w", encoding="utf-8") as f:
    json.dump(nb, f, indent=1)
print(f"Successfully generated and AST-verified {nb_path} ({len(cells)} cells)")
