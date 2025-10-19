# VCF Prioritizer (ANN) — Franklin × VarSome‑inspired

A Streamlit app to:
- Upload an **ANN‑annotated VCF** (SnpEff/SnpSift).
- Enter phenotype as **plain text** or paste **HPO IDs**.
- Convert text → HPO and **prioritize** variants.
- Return **Top 10** prioritized variants with downloads.

## Quick Start (Local)

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Deploy on Streamlit Cloud

1. Push this folder to a public GitHub repo.
2. On https://streamlit.io/cloud, create a new app pointing to `app.py`.
3. (Optional) Add `data/hp.obo` and `data/phenotype.hpoa` (or `genes_to_phenotype.txt`) to improve phenotype→HPO and gene mapping.

## Data Folder (Optional but Recommended)

Create `data/` alongside `app.py` and add:
- `hp.obo` — Human Phenotype Ontology terms.
- `phenotype.hpoa` *(or)* `genes_to_phenotype.txt` — Gene↔HPO associations.

The app auto-detects and uses them if present.

## Notes

- **VCF must contain an `ANN` INFO field** (SnpEff style).
- Scoring combines **impact**, **deleteriousness predictors** (CADD, SIFT, PolyPhen when present), **rarity (AF/gnomAD)**, **zygosity**, and **phenotype match** (if gene↔HPO map is available).
- This is intended for **research support**. Validate clinically significant findings.
