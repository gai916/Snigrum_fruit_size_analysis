#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WGS基因集 ∩ RNA时序候选，按历史名单排除两个NLR，形成515基因集。

输出：
- intersection_genes.list：原始517交集（不丢失任何ID）
- candidate_515.list：明确排除历史两个NLR后的正式515候选
- table_final_intersection_all517.tsv：原始交集的转录本注释表
- table_final_intersection.tsv：正式515候选的转录本注释表
- excluded_2_NLR.tsv：排除名单及复现说明
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

ATTR = re.compile(r'([A-Za-z0-9_.:-]+) "([^"]*)"')


def norm_gene(x):
    return re.sub(r"\.[0-9]+$", "", x.strip())


def read_gene_list(path):
    genes = set()
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            gene = line.rstrip("\n").split("\t")[0].strip()
            if gene and gene.lower() not in {"gene_id", "geneid", "gene"}:
                genes.add(norm_gene(gene))
    return genes


def read_gtf(path):
    mapping = defaultdict(list)
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "transcript":
                continue
            attrs = dict(ATTR.findall(c[8]))
            gid = norm_gene(attrs.get("gene_id", ""))
            tid = attrs.get("transcript_id", "")
            if gid and tid:
                mapping[gid].append((tid, c[0], c[3], c[4], c[6]))
    for gid in mapping:
        mapping[gid] = sorted(set(mapping[gid]))
    return mapping


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def read_annotation(path):
    anno = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) < 7:
                continue
            gid = norm_gene(row[3])
            if gid.startswith("Snigrum_"):
                anno[gid] = (row[4], row[5], row[6])
    return anno


def write_table(path, genes, gtf_map, cds, pep, anno):
    genes_with_gtf, transcript_rows, placeholder_rows = set(), 0, 0
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for gid in sorted(genes):
            transcripts = gtf_map.get(gid, [])
            if not transcripts:
                # 517全集审计表保留无transcript记录的基因，不静默丢失ID。
                w.writerow([gid, "-", "-", "-", "-", "-", "-", "-", "-", "-", "-"])
                placeholder_rows += 1
                continue
            for tid, chrom, start, end, strand in transcripts:
                genes_with_gtf.add(gid)
                a = anno.get(gid, ("-", "-", "-"))
                w.writerow([gid, chrom, start, end, strand,
                            cds.get(tid, "-"), tid, pep.get(tid, "-"), *a])
                transcript_rows += 1
    return len(genes_with_gtf), transcript_rows, placeholder_rows


def main():
    p = argparse.ArgumentParser()
    for name in ("wgs", "rna", "gtf", "cds", "pep", "anno", "exclude-list", "outdir"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--strict", type=int, default=1)
    a = p.parse_args()
    for x in (a.wgs, a.rna, a.gtf, a.cds, a.pep, a.anno, a.exclude_list):
        if not Path(x).is_file():
            raise SystemExit(f"输入文件不存在：{x}")
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    wgs, rna = read_gene_list(a.wgs), read_gene_list(a.rna)
    overlap = wgs & rna
    excluded = read_gene_list(a.exclude_list)
    historical_exclusions = {"Snigrum_NLR_00G000850", "Snigrum_NLR_00G015550"}
    if excluded != historical_exclusions:
        raise SystemExit("历史排除名单必须恰好包含两个已核实NLR：" + ", ".join(sorted(historical_exclusions)))
    missing_exclusions = excluded - overlap
    if missing_exclusions:
        raise SystemExit("历史排除名单中的基因不在本次517交集中：" + ", ".join(sorted(missing_exclusions)))
    retained = overlap - excluded
    gtf_map, cds, pep, anno = read_gtf(a.gtf), read_fasta(a.cds), read_fasta(a.pep), read_annotation(a.anno)
    missing_gtf = retained - set(gtf_map)
    if missing_gtf:
        (out / "retained_without_transcript_GTF.txt").write_text("\n".join(sorted(missing_gtf)) + "\n", encoding="utf-8")
        raise SystemExit(f"历史515候选中仍有{len(missing_gtf)}个基因缺少transcript GTF记录；已输出清单。请先核查GTF版本，不得静默丢弃。")

    (out / "intersection_genes.list").write_text("\n".join(sorted(overlap)) + "\n", encoding="utf-8")
    (out / "candidate_515.list").write_text("\n".join(sorted(retained)) + "\n", encoding="utf-8")
    exclusion_reasons = {
        "Snigrum_NLR_00G000850": "Absent from the historical transcript-level table because the historical GTF transcript mapping did not contain a transcript feature record",
        "Snigrum_NLR_00G015550": "Excluded from the historical 515 list; the legacy AWK parser misread the transcript_id-first GTF attribute string",
    }
    with (out / "excluded_2_NLR.tsv").open("w", encoding="utf-8") as f:
        f.write("GeneID\tHistorical_Exclusion_Reason\n")
        for gid in sorted(excluded):
            f.write(gid + "\t" + exclusion_reasons[gid] + "\n")

    all_stats = write_table(out / "table_final_intersection_all517.tsv", overlap, gtf_map, cds, pep, anno)
    retained_stats = write_table(out / "table_final_intersection.tsv", retained, gtf_map, cds, pep, anno)

    summary_lines = [
        f"WGS unique genes\t{len(wgs)}",
        f"RNA temporal candidate genes\t{len(rna)}",
        f"WGS intersection RNA before historical exclusion\t{len(overlap)}",
        f"Historical NLR exclusions\t{len(excluded)}",
        f"Final integrated candidate genes\t{len(retained)}",
        f"GTF gene IDs\t{len(gtf_map)}",
        f"CDS transcript sequences\t{len(cds)}",
        f"Protein transcript sequences\t{len(pep)}",
        f"Functional annotation IDs\t{len(anno)}",
        f"All517 genes with transcript GTF\t{all_stats[0]}",
        f"All517 transcript rows\t{all_stats[1]}",
        f"All517 placeholder rows for genes without transcript feature\t{all_stats[2]}",
        f"Final515 genes with transcript GTF\t{retained_stats[0]}",
        f"Final515 transcript rows\t{retained_stats[1]}",
        f"Final515 placeholder rows\t{retained_stats[2]}",
    ]
    (out / "integration_summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    print("\n".join(summary_lines))

    if a.strict == 1:
        checks = {
            "WGS unique genes": (len(wgs), int(__import__("os").environ.get("EXPECTED_WGS_GENES", "56497"))),
            "RNA temporal candidates": (len(rna), int(__import__("os").environ.get("EXPECTED_TEMPORAL_GENES", "1217"))),
            "WGS∩RNA intersection": (len(overlap), int(__import__("os").environ.get("EXPECTED_INTERSECTION_GENES", "517"))),
            "historical retained candidates": (len(retained), int(__import__("os").environ.get("EXPECTED_INITIAL_CANDIDATES", "515"))),
        }
        failed = [f"{k}: expected {e}, observed {v}" for k, (v, e) in checks.items() if v != e]
        if failed:
            raise SystemExit("严格复现数量核查失败：\n" + "\n".join(failed))
    print(f"\n正式515候选列表：{out / 'candidate_515.list'}")


if __name__ == "__main__":
    main()
