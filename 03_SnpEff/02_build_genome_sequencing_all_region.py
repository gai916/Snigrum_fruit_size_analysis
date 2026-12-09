#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""按历史方法从SnpEff VCF重建WGS变异关联基因表。

历史筛选定义（对应已核查的rebuild_genome_sequencing_all_region_v2.py）：
1. 只比较BIG与SN-14：0/0 vs 1/1，或1/1 vs 0/0；不要求SN-17和6n同时相反纯合。
2. 跳过多ALT记录；缺失、杂合及其他基因型组合排除。
3. 仅保留SnpEff HIGH/MODERATE；不限制CDS区域，也不额外增加变异效应类别限制。
4. ANN字段第5项（索引4）为GeneID，不使用第4项GeneName。
5. 输出历史兼容的11列、无表头文件。
"""
import argparse
import gzip
from collections import Counter
from pathlib import Path


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def get_gt(sample_text, fmt_keys):
    fields = sample_text.split(":")
    try:
        gt = fields[fmt_keys.index("GT")]
    except (ValueError, IndexError):
        return "./."
    return gt.replace("|", "/")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("vcf")
    p.add_argument("output")
    p.add_argument("--big-sample", default="Big_LK")
    p.add_argument("--small-sample", default="SN_14")
    a = p.parse_args()
    src, out = Path(a.vcf), Path(a.output)
    if not src.is_file():
        raise SystemExit(f"输入VCF不存在：{src}")
    out.parent.mkdir(parents=True, exist_ok=True)

    header_samples = None
    counts = Counter()
    genes = set()
    records = 0
    with open_text(src) as fin, out.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                header_samples = header[9:]
                for sample in (a.big_sample, a.small_sample):
                    if sample not in header_samples:
                        raise SystemExit(f"VCF缺少样本列：{sample}；实际样本：{header_samples}")
                continue
            if line.startswith("#") or not line.strip():
                continue
            if header_samples is None:
                raise SystemExit("VCF中未找到#CHROM表头")
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 + len(header_samples):
                counts["skip_short_record"] += 1
                continue
            records += 1
            if "," in cols[4]:
                counts["skip_multiallelic"] += 1
                continue
            fmt = cols[8].split(":")
            i_big = 9 + header_samples.index(a.big_sample)
            i_small = 9 + header_samples.index(a.small_sample)
            gt_big = get_gt(cols[i_big], fmt)
            gt_small = get_gt(cols[i_small], fmt)
            if gt_big == "1/1" and gt_small == "0/0":
                group = "LK_alt_SN14_ref"
            elif gt_big == "0/0" and gt_small == "1/1":
                group = "LK_ref_SN14_alt"
            else:
                counts["skip_non_fixed_BIG_SN14"] += 1
                continue

            ann_value = None
            for item in cols[7].split(";"):
                if item.startswith("ANN="):
                    ann_value = item[4:]
                    break
            if not ann_value:
                counts["skip_no_ANN"] += 1
                continue
            for ann in ann_value.split(","):
                f = ann.split("|")
                if len(f) < 11:
                    counts["skip_short_ANN"] += 1
                    continue
                allele, effect, impact = f[0], f[1], f[2]
                gene_id, feature_type = f[4], f[5]
                hgvs_c, hgvs_p = f[9], f[10]
                if allele != cols[4] or impact not in ("HIGH", "MODERATE"):
                    continue
                if not gene_id.startswith("Snigrum_"):
                    continue
                row = [gene_id, cols[0], cols[1], cols[3], cols[4],
                       effect, impact, feature_type, hgvs_c, hgvs_p, group]
                fout.write("\t".join(row) + "\n")
                counts["written_annotations"] += 1
                genes.add(gene_id)

    if header_samples is None:
        raise SystemExit("没有读取到VCF样本表头")
    summary = out.with_suffix(out.suffix + ".summary.txt")
    with summary.open("w", encoding="utf-8") as f:
        f.write(f"VCF records scanned\t{records}\n")
        f.write(f"BIG sample\t{a.big_sample}\nSN-14 sample\t{a.small_sample}\n")
        for key in sorted(counts):
            f.write(f"{key}\t{counts[key]}\n")
        f.write(f"unique_gene_IDs\t{len(genes)}\n")
        f.write("columns\tGeneID Chr Pos Ref Alt Effect Impact Feature_Type HGVS_c HGVS_p Group\n")
    print(f"扫描VCF记录：{records}")
    print(f"输出注释记录：{counts['written_annotations']}")
    print(f"唯一变异关联基因数：{len(genes)}")
    print(f"统计：{summary}")


if __name__ == "__main__":
    main()
