#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict

# ==================== 1. 路径设置 ====================

ROOT = Path(".")

REF = Path(
    "Snigrum_5module_pipeline/"
    "Snigrum_reviewer_code_20261125/"
    "02_Fruit_shape_families"
)

RESULT = REF / "results"
RESULT.mkdir(exist_ok=True)

CANDIDATE_FILE = RESULT / "candidate_homolog_gene_ids.txt"
HOMOLOG_FILE = RESULT / "candidate_homologs.tsv"

EXPR_AVAILABLE = RESULT / "expression_available_gene_ids.txt"

DEG_DIR = ROOT / "Transcriptome/DEG_result"

STAGES = ["0DPA", "25DPA", "40DPA", "55DPA"]

# ==================== 2. 读取候选基因 ====================

with open(CANDIDATE_FILE) as f:
    candidates = sorted({
        x.strip() for x in f if x.strip()
    })

print("候选基因数量：", len(candidates))

# ==================== 3. 读取家族信息 ====================

gene_family = defaultdict(set)
gene_symbols = defaultdict(set)
gene_reference_ids = defaultdict(set)
gene_hit_count = defaultdict(int)

with open(HOMOLOG_FILE) as f:

    for row in csv.DictReader(f, delimiter="\t"):

        gid = row["Snigrum_ID"]

        gene_family[gid].add(row["Family"])
        gene_symbols[gid].add(row["Reference_Symbol"])
        gene_reference_ids[gid].add(
            row["Reference_Gene_ID"]
        )

        gene_hit_count[gid] += 1

# ==================== 4. 读取Count匹配情况 ====================

if EXPR_AVAILABLE.exists():

    with open(EXPR_AVAILABLE) as f:
        available = {
            x.strip() for x in f if x.strip()
        }

else:
    available = set()

# ==================== 5. 读取四时期DEG结果 ====================

deg_data = {}

for stage in STAGES:

    file = DEG_DIR / (
        f"{stage}_BIG_vs_SN14_all_genes.csv"
    )

    if not file.exists():
        raise FileNotFoundError(file)

    data = {}

    with open(file, newline="") as f:

        reader = csv.DictReader(f)

        required = {
            "baseMean",
            "log2FoldChange",
            "lfcSE",
            "stat",
            "pvalue",
            "padj",
            "geneID"
        }

        if not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{stage} 文件表头不符合预期"
            )

        for row in reader:

            gid = row["geneID"]

            if gid in data:
                raise ValueError(
                    f"{stage} 存在重复基因ID：{gid}"
                )

            data[gid] = row

    deg_data[stage] = data

    print(
        stage,
        "DEG基因数量：",
        len(data)
    )

# ==================== 6. 提取候选基因 ====================

output = []

for gid in candidates:

    row_out = {
        "Gene_ID": gid,

        "Families": ";".join(
            sorted(gene_family[gid])
        ),

        "Reference_symbols": ";".join(
            sorted(gene_symbols[gid])
        ),

        "Reference_gene_IDs": ";".join(
            sorted(gene_reference_ids[gid])
        ),

        "Reference_hit_count": gene_hit_count[gid],

        "Count_available": (
            "Yes" if gid in available else "No"
        )
    }

    deg_stages = []

    for stage in STAGES:

        result = deg_data[stage].get(gid)

        if result is None:

            values = {
                "baseMean": "NA",
                "log2FC": "NA",
                "lfcSE": "NA",
                "stat": "NA",
                "pvalue": "NA",
                "padj": "NA",
                "DEG": "NA",
                "Direction": "NA"
            }

        else:

            lfc = result["log2FoldChange"]
            padj = result["padj"]

            if lfc in ("", "NA") or padj in ("", "NA"):
                is_deg = None

            else:
                lfc = float(lfc)
                padj = float(padj)

                is_deg = (
                    padj < 0.05
                    and abs(lfc) > 0.5
                )

            if is_deg is None:
                deg = "NA"
                direction = "NA"

            elif is_deg:
                deg = "Yes"

                direction = (
                    "Higher_in_BIG"
                    if lfc > 0
                    else "Higher_in_SN14"
                )

                deg_stages.append(stage)

            else:
                deg = "No"
                direction = "Not_significant"

            values = {
                "baseMean": result["baseMean"],
                "log2FC": result["log2FoldChange"],
                "lfcSE": result["lfcSE"],
                "stat": result["stat"],
                "pvalue": result["pvalue"],
                "padj": result["padj"],
                "DEG": deg,
                "Direction": direction
            }

        for key, value in values.items():
            row_out[f"{stage}_{key}"] = value

    row_out["DEG_stages"] = (
        ";".join(deg_stages)
        if deg_stages else "None"
    )

    output.append(row_out)

# ==================== 7. 输出完整表达表 ====================

columns = [
    "Gene_ID",
    "Families",
    "Reference_symbols",
    "Reference_gene_IDs",
    "Reference_hit_count",
    "Count_available"
]

for stage in STAGES:

    columns += [
        f"{stage}_{x}"
        for x in [
            "baseMean",
            "log2FC",
            "lfcSE",
            "stat",
            "pvalue",
            "padj",
            "DEG",
            "Direction"
        ]
    ]

columns.append("DEG_stages")

out_file = RESULT / "Fruit_shape_homolog_expression.tsv"

with open(out_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=columns,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(output)

# ==================== 8. 家族统计 ====================

summary = []

for family in ["SUN", "OVATE", "OFP", "TRM"]:

    family_genes = [
        gid for gid in candidates
        if family in gene_family[gid]
    ]

    for stage in STAGES:

        big_up = 0
        sn14_up = 0
        not_sig = 0
        missing = 0

        for gid in family_genes:

            result = deg_data[stage].get(gid)

            if result is None:
                missing += 1
                continue

            lfc = result["log2FoldChange"]
            padj = result["padj"]

            if lfc in ("", "NA") or padj in ("", "NA"):
                missing += 1
                continue

            lfc = float(lfc)
            padj = float(padj)

            if padj < 0.05 and abs(lfc) > 0.5:

                if lfc > 0:
                    big_up += 1
                else:
                    sn14_up += 1

            else:
                not_sig += 1

        summary.append({
            "Family": family,
            "Stage": stage,
            "Total_genes": len(family_genes),
            "Count_available": sum(
                gid in available
                for gid in family_genes
            ),
            "Higher_in_BIG": big_up,
            "Higher_in_SN14": sn14_up,
            "Not_significant": not_sig,
            "Missing": missing
        })

summary_file = (
    RESULT / "Fruit_shape_homolog_expression_summary.tsv"
)

with open(summary_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(summary[0].keys()),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(summary)

# ==================== 9. 输出检查 ====================

print("\n========== 最终结果 ==========")

print("候选基因：", len(candidates))
print("Count匹配：", len(available & set(candidates)))
print("Count未匹配：", len(set(candidates) - available))

print("完整表达表：", out_file)
print("家族统计表：", summary_file)

print("\n========== 各时期显著差异基因 ==========")

for stage in STAGES:

    big = sum(
        1 for r in output
        if r[f"{stage}_Direction"] == "Higher_in_BIG"
    )

    sn14 = sum(
        1 for r in output
        if r[f"{stage}_Direction"] == "Higher_in_SN14"
    )

    print(
        stage,
        "BIG高表达：", big,
        "SN-14高表达：", sn14
    )

print("\n分析完成。")
