# utils/vcf_parser.py
import io, gzip, re
import pandas as pd

try:
    from cyvcf2 import VCF
    CYVCF2_OK = True
except Exception:
    CYVCF2_OK = False

ANN_HEADER_ORDER = [
    "Allele","Annotation","Annotation_Impact","Gene_Name","Gene_ID","Feature_Type","Feature_ID",
    "Transcript_BioType","Rank","HGVS.c","HGVS.p","cDNA.pos / cDNA.length","CDS.pos / CDS.length",
    "AA.pos / AA.length","Distance","ERRORS / WARNINGS / INFO"
]

def parse_ann_field(ann_value: str):
    if not ann_value:
        return []
    recs = []
    for ann in ann_value.split(","):
        parts = ann.split("|")
        parts += [""] * (len(ANN_HEADER_ORDER) - len(parts))
        recs.append({k: v for k, v in zip(ANN_HEADER_ORDER, parts)})
    return recs

def parse_vcf_stream(fileobj, max_rows=200_000) -> pd.DataFrame:
    rows = []
    if CYVCF2_OK:
        v = VCF(fileobj)
        for i, rec in enumerate(v):
            if i >= max_rows:
                break
            info = {k: rec.INFO.get(k) for k in rec.INFO.keys()} if hasattr(rec.INFO, 'keys') else dict(rec.INFO)
            ann_list = parse_ann_field(info.get("ANN", ""))
            anns = ann_list if ann_list else [{}]
            # zygosity (first sample if present)
            zyg = "unk"
            if rec.FORMAT and rec.format("GT") is not None:
                gt_arr = rec.genotypes
                if len(gt_arr) > 0:
                    a, b, phased, _ = gt_arr[0]
                    if a is None or b is None:
                        zyg = "unk"
                    elif a == b and a != 0:
                        zyg = "hom"
                    elif (a != b) and (a != 0 or b != 0):
                        zyg = "het"
            pos = f"{rec.CHROM}:{rec.POS}"
            for ann in anns:
                row = {
                    "chrom": rec.CHROM,
                    "pos": rec.POS,
                    "ref": rec.REF,
                    "alt": rec.ALT[0] if rec.ALT else None,
                    "position": pos,
                    "gene": ann.get("Gene_Name",""),
                    "impact": ann.get("Annotation_Impact",""),
                    "effect": ann.get("Annotation",""),
                    "transcript": ann.get("Feature_ID",""),
                    "hgvsc": ann.get("HGVS.c",""),
                    "hgvsp": ann.get("HGVS.p",""),
                    "zygosity": zyg,
                }
                for key in ["AF","gnomAD_AF","gnomAD_AF_popmax","CADD_PHRED","SIFT","SIFT_pred","PolyPhen","REVEL","SpliceAI"]:
                    val = info.get(key)
                    if isinstance(val, (list, tuple)):
                        val = val[0] if val else None
                    row[key] = val
                rows.append(row)
    else:
        opener = gzip.open if getattr(fileobj, 'name', "").endswith(".gz") else (lambda x, mode: x)
        fh = opener(fileobj, "rt") if opener != (lambda x, mode: x) else io.TextIOWrapper(fileobj, encoding="utf-8")
        headers = []
        for i, line in enumerate(fh):
            if i >= max_rows: break
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                headers = line.strip().lstrip("#").split("\t")
                continue
            if not headers: continue
            parts = line.strip().split("\t")
            if len(parts) < 8: continue
            chrom, pos, _id, ref, alt, qual, flt, info_str = parts[:8]
            info = {}
            for kv in info_str.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    info[k] = v
                else:
                    info[kv] = True
            ann_list = parse_ann_field(info.get("ANN", ""))
            anns = ann_list if ann_list else [{}]
            for ann in anns:
                row = {
                    "chrom": chrom,
                    "pos": int(pos),
                    "ref": ref,
                    "alt": alt.split(",")[0],
                    "position": f"{chrom}:{pos}",
                    "gene": ann.get("Gene_Name",""),
                    "impact": ann.get("Annotation_Impact",""),
                    "effect": ann.get("Annotation",""),
                    "transcript": ann.get("Feature_ID",""),
                    "hgvsc": ann.get("HGVS.c",""),
                    "hgvsp": ann.get("HGVS.p",""),
                    "zygosity": "unk",
                    "AF": info.get("AF")
                }
                rows.append(row)
        try:
            fh.detach()
        except Exception:
            pass
    return pd.DataFrame(rows)
