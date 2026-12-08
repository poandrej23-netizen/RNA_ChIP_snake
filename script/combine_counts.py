import csv


def read_counts(path):
    counts = {}
    with open(path, newline="") as handle:
        for gene, value in csv.reader(handle, delimiter="\t"):
            if gene.startswith("__"):
                continue
            if gene in counts:
                raise ValueError(f"Duplicate gene {gene} in {path}")
            n = int(value)
            if n < 0:
                raise ValueError(f"Negative count for {gene} in {path}")
            counts[gene] = n
    if not counts:
        raise ValueError(f"No gene counts in {path}")
    return counts


samples = list(snakemake.params.samples)
tables = [read_counts(path) for path in snakemake.input]
genes = list(tables[0])
for path, table in zip(snakemake.input, tables):
    if set(table) != set(genes):
        raise ValueError(f"Gene IDs differ in {path}; check GTF and counts")
with open(snakemake.output[0], "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["GeneID"] + samples)
    for gene in genes:
        writer.writerow([gene] + [table[gene] for table in tables])
