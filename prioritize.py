# utils/prioritize.py
from typing import Dict, Set
import re

IMPACT_WEIGHTS = {"HIGH": 3.0, "MODERATE": 2.0, "LOW": 1.0, "MODIFIER": 0.2}

def _get_info_float(row, keys, default=None):
    for k in keys:
        if k in row:
            v = row.get(k)
            if v in (None, ""): continue
            try:
                return float(v)
            except Exception:
                try:
                    return min(float(x) for x in re.split(r"[;,]", str(v)) if x)
                except Exception:
                    pass
    return default

def prioritize_score(row, patient_hpos: Set[str], gene_to_hpos: Dict[str, set]) -> float:
    score = IMPACT_WEIGHTS.get(str(row.get("impact","")).upper(), 0.0)

    # CADD
    try:
        cadd = float(row.get("CADD_PHRED")) if row.get("CADD_PHRED") not in (None, "") else None
    except Exception:
        cadd = None
    if cadd is not None and cadd > 10:
        score += min((cadd - 10) / 10, 3)

    # SIFT / PolyPhen
    if str(row.get("SIFT_pred","")).upper().startswith("D") or str(row.get("SIFT","")).upper().startswith("D"):
        score += 0.5
    poly = str(row.get("PolyPhen","")).lower()
    if "damaging" in poly or poly.startswith("d"):
        score += 0.5

    # AF (prefer rarer)
    af = _get_info_float(row, ["gnomAD_AF","gnomad_af","AF"], None)
    if af is not None:
        if af <= 0.05:
            score += (0.05 - af) / 0.05 * 2.0
    else:
        score += 0.5

    # Zygosity
    zyg = str(row.get("zygosity",""))
    if zyg == "hom": score += 0.7
    elif zyg == "het": score += 0.3

    # Phenotype match
    gene = str(row.get("gene","")).upper()
    if gene and patient_hpos and gene in gene_to_hpos:
        inter = len(patient_hpos.intersection(gene_to_hpos[gene]))
        score += min(2.5, inter * 0.5)

    return float(score)
