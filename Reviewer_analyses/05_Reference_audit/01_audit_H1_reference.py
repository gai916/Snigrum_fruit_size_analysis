#!/usr/bin/env python3
"""Audit whether FASTA/GTF/VCF use the H1 S. nigrum reference and retain A/B1/B2 loci."""
import argparse, collections, gzip, os, re

def gtf_attrs(s):
    return dict(re.findall(r'([A-Za-z0-9_.:-]+) "([^"]*)"',s))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("reference_fasta")
    ap.add_argument("gtf")
    ap.add_argument("--vcf",default=None)
    ap.add_argument("--out",default="H1_reference_audit")
    a=ap.parse_args()
    fa={}; cur=None
    with open(a.reference_fasta) as f:
        for line in f:
            if line.startswith(">"):
                cur=line[1:].strip().split()[0];fa[cur]=0
            elif cur: fa[cur]+=len(line.strip())
    gtf_chr=collections.Counter(); gene_chr=collections.defaultdict(set); gene_loci=collections.defaultdict(list)
    genes_by_subgenome=collections.defaultdict(set)
    with open(a.gtf) as f:
        for line in f:
            if not line.strip() or line.startswith("#"): continue
            c=line.rstrip("\n").split("\t")
            if len(c)<9: continue
            gtf_chr[c[0]]+=1
            at=gtf_attrs(c[8]); gid=re.sub(r"\.[0-9]+$","",at.get("gene_id",""))
            if gid:
                gene_chr[gid].add(c[0])
                sm=re.search(r"Chr\d+(A|B1|B2)$", c[0])
                genes_by_subgenome[sm.group(1) if sm else "OTHER"].add(gid)
                if c[2] in ("gene","transcript"):
                    gene_loci[gid].append((c[0],int(c[3]),int(c[4])))
    missing_gtf=sorted(set(gtf_chr)-set(fa)); missing_fasta=sorted(set(fa)-set(gtf_chr))
    h1_contigs=[x for x in fa if x.startswith("H1Chr")]
    sub=collections.Counter()
    for x in h1_contigs:
        m=re.search(r"Chr\d+(A|B1|B2)$",x)
        sub[m.group(1) if m else "OTHER"]+=1
    cross_chr=[g for g,chs in gene_chr.items() if len(chs)>1]
    lines=[]
    lines += [f"FASTA_contigs\t{len(fa)}",f"GTF_feature_records_by_seqid\t{sum(gtf_chr.values())}",
              f"GTF_unique_gene_IDs\t{len(gene_chr)}",f"H1Chr_contigs\t{len(h1_contigs)}"]
    for k in ("A","B1","B2","OTHER"):
        lines.append(f"H1_subgenome_{k}_contigs\t{sub[k]}")
        lines.append(f"H1_subgenome_{k}_unique_gene_IDs\t{len(genes_by_subgenome[k])}")
    lines += [f"GTF_seqids_missing_from_FASTA\t{len(missing_gtf)}",f"FASTA_seqids_without_GTF_features\t{len(missing_fasta)}",
              f"Gene_IDs_spanning_multiple_seqids\t{len(cross_chr)}"]
    if a.vcf:
        op=gzip.open if a.vcf.endswith(".gz") else open
        vcf_chr=set()
        with op(a.vcf,"rt") as f:
            for line in f:
                if line.startswith("#"): continue
                vcf_chr.add(line.split("\t",1)[0])
        lines += [f"VCF_seqids\t{len(vcf_chr)}",f"VCF_seqids_missing_from_FASTA\t{len(vcf_chr-set(fa))}"]
        with open(a.out+".vcf_seqids_missing_from_fasta.list","w") as f: f.write("\n".join(sorted(vcf_chr-set(fa)))+"\n")
    with open(a.out+".tsv","w") as f: f.write("Metric\tValue\n"+"\n".join(x.replace("\t","\t",1) for x in lines)+"\n")
    with open(a.out+".gtf_seqids_missing_from_fasta.list","w") as f: f.write("\n".join(missing_gtf)+"\n")
    with open(a.out+".genes_spanning_multiple_seqids.list","w") as f: f.write("\n".join(cross_chr)+"\n")
    print("\n".join(lines));print("Audit written to",a.out+".tsv")
if __name__=="__main__": main()
