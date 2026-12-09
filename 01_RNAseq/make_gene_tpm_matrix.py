#!/usr/bin/env python3
# 从StringTie -A abundance.tsv提取Gene ID和第9列TPM，合并为基因×样本矩阵。
import csv
import sys
from pathlib import Path

if len(sys.argv) < 4:
    raise SystemExit("用法：make_gene_tpm_matrix.py <abundance目录> <输出TSV> <sample1> ...")
indir = Path(sys.argv[1])
outfile = Path(sys.argv[2])
samples = sys.argv[3:]
values = {}
order = []
for sample in samples:
    path = indir / f"{sample}_abundance.tsv"
    if not path.is_file():
        raise SystemExit(f"缺少abundance文件：{path}")
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader, None)
        sample_values = {}
        for row in reader:
            if len(row) < 9:
                continue
            gene = row[0].strip()
            if not gene:
                continue
            try:
                tpm = float(row[8])
            except ValueError:
                continue
            gene = gene.split("|", 1)[0]
            sample_values[gene] = tpm
            if gene not in order:
                order.append(gene)
    values[sample] = sample_values
with outfile.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["GeneID", *samples])
    for gene in order:
        writer.writerow([gene, *[values[s].get(gene, 0.0) for s in samples]])
print(f"写出 {len(order)} 个基因、{len(samples)} 个样本：{outfile}")
