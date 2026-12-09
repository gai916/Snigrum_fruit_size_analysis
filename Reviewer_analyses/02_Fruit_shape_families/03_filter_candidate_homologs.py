import csv
import sys
from pathlib import Path
from collections import defaultdict

root = Path(sys.argv[1])

source = root / "results/fruit_shape_family_hits.tsv"
output = root / "results/candidate_homologs.tsv"
gene_file = root / "results/candidate_homolog_gene_ids.txt"

family_genes = defaultdict(set)
reference_genes = defaultdict(set)
all_genes = set()
selected = []

with open(source) as f:
    reader = csv.DictReader(f, delimiter="\t")
    fields = reader.fieldnames

    for row in reader:

        # 初步同源基因筛选
        if (
            float(row["Evalue"]) <= 1e-10
            and float(row["Pident"]) >= 30
            and float(row["Qcovs"]) >= 50
        ):
            selected.append(row)

            gid = row["Snigrum_ID"]

            family_genes[row["Family"]].add(gid)
            reference_genes[row["Reference_Symbol"]].add(gid)
            all_genes.add(gid)

# 输出候选同源基因比对信息
with open(output, "w") as f:
    writer = csv.DictWriter(
        f, fieldnames=fields, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(selected)

# 输出去重后的龙葵基因ID
with open(gene_file, "w") as f:
    for gid in sorted(all_genes):
        f.write(gid + "\n")

print("========== 各参考基因候选数量 ==========")

for gene, ids in sorted(reference_genes.items()):
    print(gene, len(ids))

print("\n========== 各家族候选基因数量 ==========")

for family, ids in sorted(family_genes.items()):
    print(family, len(ids))

print("\n========== 总体结果 ==========")
print("筛选后比对记录数：", len(selected))
print("去重后龙葵基因数：", len(all_genes))
print("候选同源基因表：", output)
print("候选基因ID文件：", gene_file)
