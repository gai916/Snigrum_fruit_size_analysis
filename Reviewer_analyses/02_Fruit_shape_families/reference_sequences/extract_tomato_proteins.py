import csv

source = "ITAG4.0_proteins.fasta"
query_file = "../reference_gene_queries.tsv"

records = {}

# 读取番茄参考蛋白
header = None
seq = []

with open(source) as f:
    for line in f:
        line = line.strip()

        if line.startswith(">"):
            if header:
                records[header.split()[0][1:]] = "".join(seq)
            header = line
            seq = []
        else:
            seq.append(line)

    if header:
        records[header.split()[0][1:]] = "".join(seq)

# 读取参考基因清单
queries = []

with open(query_file) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        if row["Species"] == "Solanum_lycopersicum":
            queries.append(row)

output = []
metadata = []
missing = []

for row in queries:
    gid = row["Reference_Gene_ID"]

    matches = [
        (k, v) for k, v in records.items()
        if k == gid or k.startswith(gid + ".")
    ]

    if not matches:
        missing.append(gid)
        continue

    for protein_id, protein in matches:
        protein = protein.rstrip("*")

        title = (
            f'>{row["Family"]}|{row["Species"]}|'
            f'{gid}|{row["Symbol"]}'
        )

        output.append(title + "\n" + protein + "\n")

        metadata.append([
            row["Family"], row["Species"], gid,
            row["Symbol"], protein_id, len(protein)
        ])

with open("tomato_reference.fasta", "w") as f:
    f.writelines(output)

with open("tomato_reference_metadata.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow([
        "Family", "Species", "Reference_Gene_ID",
        "Symbol", "ITAG4_Protein_ID", "Protein_Length"
    ])
    w.writerows(metadata)

print("成功提取：", len(metadata))
print("未匹配基因：", missing)
print("FASTA：tomato_reference.fasta")
print("Metadata：tomato_reference_metadata.tsv")
