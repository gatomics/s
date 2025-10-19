# utils/phenotype.py
import re
from typing import Dict, Tuple, Set
try:
    from rapidfuzz import process, fuzz
    RAPID = True
except Exception:
    RAPID = False

# Minimal built-in keyword map (extend as needed)
BUILTIN_TEXT2HPO = {
    "developmental delay": "HP:0001263",
    "intellectual disability": "HP:0001249",
    "microcephaly": "HP:0000252",
    "macrocephaly": "HP:0000256",
    "seizures": "HP:0001250",
    "epilepsy": "HP:0001250",
    "ataxia": "HP:0001251",
    "hypotonia": "HP:0001252",
    "hypertonia": "HP:0001276",
    "hearing loss": "HP:0000365",
    "vision loss": "HP:0000505",
    "retinopathy": "HP:0000488",
    "cardiomyopathy": "HP:0001638",
    "arrhythmia": "HP:0011675",
    "liver fibrosis": "HP:0001395",
    "hepatomegaly": "HP:0002240",
    "splenomegaly": "HP:0001744",
    "neutropenia": "HP:0001875",
    "anemia": "HP:0001903",
    "thrombocytopenia": "HP:0001873",
    "hyperbilirubinemia": "HP:0002904",
    "elevated transaminases": "HP:0002910",
    "elevated alkaline phosphatase": "HP:0003155",
    "short stature": "HP:0004322",
    "tall stature": "HP:0000098",
    "autism": "HP:0000717",
}

HPO_ID_RE = re.compile(r"HP:\s*\d{7}", re.I)

def load_optional_hpo_maps(enable: bool=True):
    """
    Optionally load HPO name and gene↔HPO maps located in ./data
    Files supported: ./data/hp.obo, ./data/phenotype.hpoa or genes_to_phenotype.txt
    Returns: (gene_to_hpos: dict[str,set], hpo_name_to_id: dict[str,str])
    """
    if not enable:
        return {}, {}

    import pathlib, gzip
    DATA_DIR = pathlib.Path("data")
    gene_to_hpos = {}
    hpo_name_to_id = {}

    obo = DATA_DIR / "hp.obo"
    if obo.exists():
        current_id, current_name = None, None
        with obo.open("r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                line = line.strip()
                if line == "[Term]":
                    if current_id and current_name:
                        hpo_name_to_id[current_name.lower()] = current_id
                    current_id, current_name = None, None
                elif line.startswith("id: "):
                    current_id = line.split("id: ", 1)[1]
                elif line.startswith("name: "):
                    current_name = line.split("name: ", 1)[1]
        if current_id and current_name:
            hpo_name_to_id[current_name.lower()] = current_id

    hpoa = None
    for cand in ("phenotype.hpoa", "phenotype.hpoa.gz", "genes_to_phenotype.txt", "genes_to_phenotype.txt.gz"):
        p = DATA_DIR / cand
        if p.exists():
            hpoa = p
            break

    if hpoa:
        opener = gzip.open if hpoa.suffix == ".gz" else open
        with opener(hpoa, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 3:
                    continue
                if "genes_to_phenotype" in hpoa.name:
                    gene_symbol = parts[1]
                    hpo_id = parts[2]
                else:
                    gene_symbol = parts[-1]
                    hpo_id = next((p for p in parts if p.startswith("HP:")), None) or (parts[4] if len(parts) >= 5 else None)
                if gene_symbol and hpo_id and hpo_id.startswith("HP:"):
                    gene_to_hpos.setdefault(gene_symbol.upper(), set()).add(hpo_id)

    return gene_to_hpos, hpo_name_to_id

def text_to_hpos(text: str, hpo_name_to_id: Dict[str,str] | None=None) -> tuple[Set[str], Dict[str,str]]:
    """Return (set_of_HPO_IDs, mapping hpo_id→label_used)"""
    text = (text or "").strip()
    if not text:
        return set(), {}

    hpos = set()
    used = {}

    # explicit IDs
    for m in HPO_ID_RE.finditer(text):
        hpo = m.group(0).upper().replace(" ", "")
        hpos.add(hpo)
        used[hpo] = hpo

    # built-in keywords
    lowered = text.lower()
    for key, hpo in BUILTIN_TEXT2HPO.items():
        if key in lowered:
            hpos.add(hpo)
            used[hpo] = key

    # fuzzy name matching
    if RAPID and hpo_name_to_id:
        tokens = [t for t in re.split(r"[^a-z0-9+]+", lowered) if len(t) >= 4]
        names = list(hpo_name_to_id.keys())
        for tok in sorted(set(tokens)):
            match = process.extractOne(tok, names, scorer=fuzz.partial_ratio)
            if match and match[1] >= 90:
                hpo_id = hpo_name_to_id.get(match[0])
                if hpo_id:
                    hpos.add(hpo_id)
                    used[hpo_id] = tok

    return hpos, used
