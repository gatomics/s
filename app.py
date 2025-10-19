# app.py
import pathlib
import pandas as pd
import streamlit as st

from utils.phenotype import text_to_hpos, load_optional_hpo_maps
from utils.vcf_parser import parse_vcf_stream
from utils.prioritize import prioritize_score

st.set_page_config(page_title="VCF Prioritizer (ANN) — Franklin × VarSome vibe", layout="wide")

# ---- Custom CSS ----
with open("assets/styles.css", "r", encoding="utf-8") as f:
    st.markdown(f"<style>{f.read()}</style>", unsafe_allow_html=True)

st.markdown('<div class="app-title">🧬 ANN‑VCF Prioritizer</div>', unsafe_allow_html=True)
st.caption("Upload an ANN-annotated VCF (SnpEff), describe phenotype in plain text → automatic HPO, then variant prioritization.")

# ---- Sidebar inputs ----
st.sidebar.header("1) Upload VCF")
vcf_file = st.sidebar.file_uploader("VCF (.vcf / .vcf.gz) with ANN field", type=["vcf", "gz"])

st.sidebar.header("2) Patient Phenotype")
raw_pheno = st.sidebar.text_area("Plain text or HPO IDs (HP:0001263)", height=160, placeholder="e.g., developmental delay, hypotonia, seizures, microcephaly...")

st.sidebar.header("Options")
max_rows = st.sidebar.number_input("Max rows to parse", min_value=1000, max_value=2_000_000, value=200_000, step=1000)
use_gene_hpo = st.sidebar.checkbox("Use local HPO gene associations (data/)", value=True)

# ---- Load optional phenotype resources ----
gene_to_hpos, hpo_name_to_id = load_optional_hpo_maps(enable=use_gene_hpo)

# ---- Phenotype → HPO ----
patient_hpos, used_map = text_to_hpos(raw_pheno, hpo_name_to_id=hpo_name_to_id)
with st.expander("Phenotype → HPO mapping", expanded=True):
    if patient_hpos:
        st.markdown("**Detected HPO terms:** " + ", ".join(sorted(patient_hpos)))
        if used_map:
            st.dataframe(pd.DataFrame([{'HPO': k, 'matched_from': v} for k, v in used_map.items()]).sort_values('HPO'), use_container_width=True)
    else:
        st.info("No HPO IDs detected yet. Add more specific terms or paste HPOs like HP:0001263.")

# ---- Tabs for UX ----
tab_parse, tab_top10, tab_all = st.tabs(["🔎 Parse & Score", "🏅 Top 10 Variants", "📚 Full Table (preview)"])

with tab_parse:
    st.markdown("Upload a VCF to parse and score variants.")

df_scored = None
if vcf_file is not None:
    with st.spinner("Parsing VCF…"):
        df = parse_vcf_stream(vcf_file, max_rows=max_rows)

    if df.empty:
        st.error("No variants parsed. Ensure your VCF contains the ANN field.")
    else:
        # Score
        df_scored = df.copy()
        df_scored["score"] = df_scored.apply(lambda r: prioritize_score(r, patient_hpos, gene_to_hpos), axis=1)

        with tab_parse:
            st.success(f"Parsed {len(df_scored):,} variant annotations.")
            # Show brief stats card
            col1, col2, col3, col4 = st.columns(4)
            col1.metric("Variants (rows)", f"{len(df_scored):,}")
            col2.metric("Genes (unique)", f"{df_scored['gene'].nunique():,}")
            col3.metric("HPO terms", f"{len(patient_hpos)}")
            col4.metric("Using gene↔HPO map", "Yes" if gene_to_hpos else "No")

        # ---- Top 10 ----
        topn = df_scored.sort_values(["score"], ascending=False).head(10)

        def pretty_variant_card(row):
            pos = f"{row.get('chrom')}:{row.get('pos')}"
            gene = row.get("gene","")
            effect = row.get("effect","")
            impact = row.get("impact","")
            hgvsc = row.get("hgvsc","")
            hgvsp = row.get("hgvsp","")
            zyg = row.get("zygosity","")
            af = row.get("AF","") or row.get("gnomAD_AF","")
            cadd = row.get("CADD_PHRED","")
            info = []
            if af not in ("", None): info.append(f"AF {af}")
            if cadd not in ("", None): info.append(f"CADD {cadd}")
            info_line = " · ".join(info)

            return f"""
<div class="card">
  <div class="card-header">
    <div><span class="tag">{impact or 'NA'}</span> <span class="gene">{gene}</span> — <span class="effect">{effect}</span></div>
    <div class="score">Score: {row.get('score'):.2f}</div>
  </div>
  <div class="card-body">
    <div><strong>{pos}</strong></div>
    <div>{hgvsc} &nbsp; {hgvsp}</div>
    <div>Zygosity: {zyg}</div>
    <div class="muted">{info_line}</div>
  </div>
</div>
"""

        with tab_top10:
            st.markdown('<div class="section-title">Top 10 Prioritized Variants</div>', unsafe_allow_html=True)
            for _, r in topn.iterrows():
                st.markdown(pretty_variant_card(r), unsafe_allow_html=True)

            # Downloads
            csv = topn.to_csv(index=False).encode("utf-8")
            st.download_button("⬇️ Download Top 10 (CSV)", data=csv, file_name="top10_variants.csv", mime="text/csv")

            json_data = topn.to_json(orient="records").encode("utf-8")
            st.download_button("⬇️ Download Top 10 (JSON)", data=json_data, file_name="top10_variants.json", mime="application/json")

        with tab_all:
            show_cols = [
                "score","gene","impact","effect","hgvsc","hgvsp","zygosity","chrom","pos","ref","alt",
                "AF","gnomAD_AF","CADD_PHRED","SIFT","PolyPhen","REVEL","SpliceAI","transcript"
            ]
            present_cols = [c for c in show_cols if c in df_scored.columns]
            st.dataframe(df_scored[present_cols].reset_index(drop=True).head(10_000), use_container_width=True)

else:
    with tab_parse:
        st.info("Upload a VCF to begin.")
