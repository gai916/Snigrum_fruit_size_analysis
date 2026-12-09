#!/usr/bin/env python3
"""Convert BLASTP tabular output into ranked S. nigrum gene-level family hits."""
import csv, re, sys
from collections import defaultdict

if len(sys.argv) != 3:
    raise SystemExit("Usage: 02_summarize_blast_hits.py <blastp_all_hits.tsv> <family_hits.tsv>")
infile, outfile = sys.argv[1:]
hits = defaultdict(list)
with open(infile) as f:
    for line in f:
        if not line.strip():
            continue
        q, s, pident, length, qlen, slen, evalue, bitscore, qcovs = line.rstrip("\n").split("\t")
        # Query header convention: Family|Species|ReferenceGeneID|Symbol
        parts = q.split("|")
        family = parts[0] if len(parts) > 0 else "Unknown"
        species = parts[1] if len(parts) > 1 else "Unknown"
        refid = parts[2] if len(parts) > 2 else q
        symbol = parts[3] if len(parts) > 3 else q
        # Protein FASTA headers are expected to begin with transcript IDs.
        gene_id = re.sub(r"\.[0-9]+.*$", "", s)
        hits[q].append({
            "Family": family, "Reference_Species": species,
            "Reference_Gene_ID": refid, "Reference_Symbol": symbol,
            "Snigrum_ID": gene_id, "Protein_ID": s,
            "Pident": float(pident), "Alignment_Length": int(length),
            "Query_Length": int(qlen), "Subject_Length": int(slen),
            "Evalue": float(evalue), "Bitscore": float(bitscore), "Qcovs": float(qcovs)
        })
cols = ["Family", "Reference_Species", "Reference_Gene_ID", "Reference_Symbol", "Snigrum_ID",
        "Protein_ID", "Rank", "Pident", "Alignment_Length", "Query_Length", "Subject_Length",
        "Evalue", "Bitscore", "Qcovs"]
rows=[]
for q, arr in hits.items():
    arr.sort(key=lambda x: (-x["Bitscore"], x["Evalue"], -x["Qcovs"]))
    seen=set(); rank=0
    for x in arr:
        if x["Snigrum_ID"] in seen: continue
        seen.add(x["Snigrum_ID"]); rank += 1
        x["Rank"] = rank
        rows.append(x)
with open(outfile, "w", newline="") as f:
    w=csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print(f"Unique query-to-gene hits: {len(rows)}; output: {outfile}")
