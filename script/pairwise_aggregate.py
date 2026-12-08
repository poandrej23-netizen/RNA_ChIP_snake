"""Stream a wide table of pair-local fields; never average or transform values."""
import csv
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

IDS=["GeneID","ENSEMBL","SYMBOL"]
def aggregate(paths, comparisons, out):
    if not paths or len(paths)!=len(comparisons) or len(set(comparisons))!=len(comparisons):
        raise ValueError("Invalid comparison inputs")
    Path(out).parent.mkdir(parents=True,exist_ok=True)
    with ExitStack() as stack:
        readers=[csv.reader(stack.enter_context(open(p,newline="",encoding="utf-8"))) for p in paths]
        headers=[next(r) for r in readers]
        if any(h[:3]!=IDS or len(h)!=len(set(h)) for h in headers):
            raise ValueError("Invalid pair table header")
        writer=csv.writer(stack.enter_context(open(out,"w",newline="",encoding="utf-8")),lineterminator="\n")
        writer.writerow(IDS+[f"{pair}__{v}" for pair,h in zip(comparisons,headers) for v in h[3:]])
        previous=None
        for rows in zip_longest(*readers):
            if any(r is None for r in rows): raise ValueError("Pair table row counts differ")
            if any(len(r)!=len(h) for r,h in zip(rows,headers)): raise ValueError("Malformed pair row")
            if any(r[:3]!=rows[0][:3] for r in rows): raise ValueError("Pair gene IDs/annotations differ")
            if previous is not None and rows[0][0]<=previous: raise ValueError("Gene IDs must be sorted and unique")
            previous=rows[0][0]
            writer.writerow(rows[0][:3]+[v for r in rows for v in r[3:]])

if "snakemake" in globals():
    aggregate(list(snakemake.input.tables),list(snakemake.params.comparisons),snakemake.output[0])
