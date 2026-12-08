"""Strict cohort membership, explicit read years, and unordered group pairs."""
import csv
from itertools import combinations
from pathlib import Path
import re

DESIGN = {
    "HEK_2016": {"WT": (3,2016), "K42R": (3,2016), "Kaiso_KO": (3,2016)},
    "HEK_2025": {"WT": (3,2025), "Trim_KO": (3,2025)},
    "Caki": {"WT": (3,2019), "Trim_KO": (3,2023), "DKO": (3,2023),
             "E535": (3,2021), "K42R": (4,2023), "Kaiso_KO": (3,2019)},
}
NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
LABELS = {"WT":"WT","Trim_KO":"TRIM28_KO","DKO":"DKO","E535":"E535","K42R":"K42R","Kaiso_KO":"Kaiso_KO"}

def read_design(path, count_dirs=(), bulk_dir="data/bulk", reuse=False):
    groups={c:{g:[] for g in spec} for c,spec in DESIGN.items()}
    samples={}; used=set()
    with open(path,newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        required={"cohort","cell_line","condition","year","sample","display","fastq","reuse_count_id"}
        if not required<=set(reader.fieldnames or []):
            raise ValueError("Use the updated samples.pairwise.example.tsv; missing: "+str(required-set(reader.fieldnames or [])))
        for row in reader:
            row={k:(v or "").strip() for k,v in row.items()}
            c,g,s=row["cohort"],row["condition"],row["sample"]
            if c not in DESIGN or g not in DESIGN[c]: raise ValueError(f"Unknown cohort/condition {c}/{g}")
            if row["year"]!=str(DESIGN[c][g][1]): raise ValueError(f"Incorrect year for {s}")
            if row["cell_line"]!=("Caki-1" if c=="Caki" else "HEK293"): raise ValueError(f"Incorrect cell line: {s}")
            if not NAME.fullmatch(s) or not NAME.fullmatch(row["display"]) or s in samples:
                raise ValueError(f"Invalid or duplicate sample {s}")
            raw=row["fastq"].replace("{bulk}",str(bulk_dir))
            if not raw.endswith((".fastq",".fq",".fastq.gz",".fq.gz")): raise ValueError(f"Invalid FASTQ: {raw}")
            if c=="Caki" and g=="Kaiso_KO" and (s.endswith("_1") or Path(raw).name=="Caki_KaisoKO_1.fastq.gz"):
                raise ValueError("Excluded low-quality Caki Kaiso KO replicate 1")
            rid=row["reuse_count_id"]
            if rid and not NAME.fullmatch(rid): raise ValueError(f"Invalid reuse ID {rid}")
            existing=next((str(Path(d)/(rid+".counts")) for d in count_dirs if reuse and rid and (Path(d)/(rid+".counts")).is_file()),None)
            canonical=Path(raw).resolve()
            if canonical in used: raise ValueError(f"Repeated FASTQ: {raw}")
            used.add(canonical)
            row.update(fastq=raw,existing_count=existing)
            samples[s]=row; groups[c][g].append(row)
    for c,spec in DESIGN.items():
        for g,(n,year) in spec.items():
            if len(groups[c][g])!=n: raise ValueError(f"{c}/{g}: expected {n} samples")
        displays=[r["display"] for rows in groups[c].values() for r in rows]
        if len(displays)!=len(set(displays)): raise ValueError(f"Repeated display label: {c}")
    reused=[Path(r["existing_count"]).resolve() for r in samples.values() if r["existing_count"]]
    if len(reused)!=len(set(reused)): raise ValueError("Same count file reused for different samples")
    pairs={}
    collections={"all_HEK_2016":[],"all_HEK_2025":[],"all_Caki":[],"Caki_DKO_vs_TRIM_KO":[]}
    for c,gs in groups.items():
        for control,treatment in combinations(gs,2):
            key=f"{c}_{LABELS[treatment]}_vs_{LABELS[control]}"
            rows=gs[control]+gs[treatment]
            batches=[r.get("batch","") for r in rows]
            if any(batches) and not all(batches): raise ValueError(f"Incomplete optional batch data: {key}")
            pairs[key]={"cohort":c,"control":control,"treatment":treatment,
                        "samples":[r["sample"] for r in rows],"rows":rows,
                        "control_samples":[r["sample"] for r in gs[control]],
                        "treatment_samples":[r["sample"] for r in gs[treatment]],"batch":batches if all(batches) else [],
                        "cross_year":DESIGN[c][control][1]!=DESIGN[c][treatment][1]}
            collections["all_"+c].append(key)
            if c=="Caki" and control=="Trim_KO" and treatment=="DKO":
                collections["Caki_DKO_vs_TRIM_KO"].append(key)
    return samples,pairs,collections
