#!/usr/bin/env python3
# 从StringTie merged GTF建立网络表达ID与参考Snigrum基因ID映射。
import re
import sys
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit("用法：02_build_id_mapping.py <merged_transcript.gtf> <mapping.tsv>")
gtf, out = map(Path, sys.argv[1:])
if not gtf.is_file():
    raise SystemExit(f"GTF不存在：{gtf}")
attr_re = re.compile(r'([A-Za-z0-9_.:-]+) "([^"]*)"')
rows = set()
with gtf.open(encoding="utf-8") as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] not in ("gene", "transcript"):
            continue
        attrs = dict(attr_re.findall(c[8]))
        network_id = attrs.get("gene_id", "").strip()
        ref_id = attrs.get("ref_gene_id", "").strip()
        if network_id.startswith("Snigrum_") and not ref_id:
            ref_id = network_id
        if network_id and ref_id.startswith("Snigrum_"):
            ref_id = re.sub(r"\.[0-9]+$", "", ref_id)
            rows.add((network_id, ref_id))
out.parent.mkdir(parents=True, exist_ok=True)
with out.open("w", encoding="utf-8") as f:
    f.write("Network_ID\tSnigrum_ID\n")
    for network_id, ref_id in sorted(rows):
        f.write(f"{network_id}\t{ref_id}\n")
print(f"映射记录：{len(rows)}；输出：{out}")
