"""Export clean presentation tables without changing pair-local DESeq2 results."""
import csv
import math
from pathlib import Path

METRIC_MAP = [
    ("baseMean", "baseMean"),
    ("log2FoldChange_shrunk", "log2FoldChange"),
    ("lfcSE_shrunk", "lfcSE"),
    ("stat", "stat"),
    ("pvalue", "pvalue"),
    ("padj", "padj"),
]

def contrast_label(pair):
    for prefix in ("HEK_2016_", "HEK_2025_", "Caki_"):
        if pair.startswith(prefix):
            return pair[len(prefix):].lower()
    raise ValueError(f"Unknown contrast: {pair}")

def sample_label(sample):
    for prefix in ("Caki_", "HEK_"):
        if sample.startswith(prefix):
            return sample[len(prefix):]
    return sample

def report_columns(header):
    if header[:3] != ["GeneID", "ENSEMBL", "SYMBOL"] or len(set(header)) != len(header):
        raise ValueError("Invalid machine-readable aggregate header")
    pairs = list(dict.fromkeys(c.split("__", 1)[0] for c in header[3:]))
    expr, stats = [], []
    for pair in pairs:
        suffix = contrast_label(pair)
        prefix = pair + "__"
        norms = [c for c in header if c.startswith(prefix + "norm_")]
        if not norms:
            raise ValueError(f"No normalized counts for {pair}")
        for c in norms:
            sample = sample_label(c[len(prefix + "norm_"):])
            expr.append((c, f"{sample}__{suffix}"))
        for raw, label in METRIC_MAP:
            c = prefix + raw
            if c not in header:
                raise ValueError(f"Missing field: {c}")
            stats.append((c, f"{label}_{suffix}"))
    fields = [("ENSEMBL", "ENSEMBL"), ("SYMBOL", "SYMBOL")] + expr + stats
    names = [name for _, name in fields]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate presentation column")
    return [header.index(c) for c, _ in fields], names

def export_report(src, dst):
    Path(dst).parent.mkdir(parents=True, exist_ok=True)
    with open(src, newline="", encoding="utf-8") as fi, open(dst, "w", newline="", encoding="utf-8") as fo:
        reader = csv.reader(fi)
        header = next(reader)
        indexes, names = report_columns(header)
        writer = csv.writer(fo, lineterminator="\n")
        writer.writerow(names)
        for row in reader:
            if len(row) != len(header):
                raise ValueError("Malformed CSV row")
            writer.writerow([row[i] for i in indexes])

def export_excel(src, dst, sheet_name="RNA"):
    import xlsxwriter
    Path(dst).parent.mkdir(parents=True, exist_ok=True)
    with open(src, newline="", encoding="utf-8") as f, xlsxwriter.Workbook(str(dst), {
        "constant_memory": True, "strings_to_formulas": False, "strings_to_urls": False
    }) as w:
        reader = csv.reader(f)
        header = next(reader)
        if header[:2] != ["ENSEMBL", "SYMBOL"]:
            raise ValueError("Expected clean presentation CSV")
        if len(header) > 16384:
            raise ValueError("Excel column limit exceeded")
        ws = w.add_worksheet(sheet_name)
        ws.write_row(0, 0, header)
        ws.freeze_panes(1, 2)
        ws.set_column(0, 1, 22)
        ws.set_column(2, len(header)-1, 20)
        for i, row in enumerate(reader, 1):
            if i >= 1048576:
                raise ValueError("Excel row limit exceeded")
            if len(row) != len(header):
                raise ValueError("Malformed CSV row")
            for j, v in enumerate(row):
                if not v:
                    continue
                if j < 2:
                    ws.write_string(i, j, v)
                else:
                    number = float(v)
                    if math.isfinite(number):
                        ws.write_number(i, j, number)

if "snakemake" in globals():
    if str(snakemake.output[0]).endswith(".csv"):
        export_report(snakemake.input[0], snakemake.output[0])
    else:
        export_excel(snakemake.input[0], snakemake.output[0], str(snakemake.wildcards.collection))

elif __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Export a clean report CSV from a machine-readable pairwise CSV")
    parser.add_argument("source")
    parser.add_argument("destination")
    args = parser.parse_args()
    export_report(args.source, args.destination)
