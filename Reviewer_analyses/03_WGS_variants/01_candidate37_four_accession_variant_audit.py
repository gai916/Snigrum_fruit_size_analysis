#!/usr/bin/env python3
"""Audit all SnpEff-annotated candidate-37 variants with four accession genotypes.

Input must be ONE joint VCF that contains SnpEff ANN annotations and GT calls for
BIG, SN-14, SN-17 and 6n/A6n. Do not combine genotype calls from a different VCF
by position only; that can mis-handle multiallelic records and allele indexes.
"""
import argparse, csv, re, sys
from collections import defaultdict

IMPACT_RANK = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1, "": 0}

def parse_info(info):
    out = {}
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1); out[k] = v
        else:
            out[item] = True
    return out

def parse_gt(sample_field, fmt_keys, alt_index):
    vals = sample_field.split(":")
    if "GT" not in fmt_keys:
        return {"gt": ".", "ploidy": 0, "alt_dosage": "", "class": "NO_GT"}
    i = fmt_keys.index("GT")
    gt = vals[i] if i < len(vals) else "."
    alleles = re.split(r"[/|]", gt)
    if not alleles or any(a in (".", "") for a in alleles):
        return {"gt": gt, "ploidy": len(alleles), "alt_dosage": "", "class": "MISSING"}
    try:
        nums = [int(a) for a in alleles]
    except ValueError:
        return {"gt": gt, "ploidy": len(alleles), "alt_dosage": "", "class": "INVALID_GT"}
    dosage = sum(a == alt_index for a in nums)
    if all(a == 0 for a in nums): cls = "HOM_REF"
    elif all(a == alt_index for a in nums): cls = "HOM_ALT"
    elif dosage > 0 and all(a in (0, alt_index) for a in nums): cls = "HET_REF_ALT"
    elif dosage > 0: cls = "ALT_WITH_OTHER_ALT"
    else: cls = "OTHER_ALT_ONLY"
    return {"gt": gt, "ploidy": len(nums), "alt_dosage": dosage, "class": cls}

def clean_gene_id(x):
    return re.sub(r"\.[0-9]+.*$", "", x.strip())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf", help="SnpEff-annotated joint four-accession VCF, plain or .gz")
    ap.add_argument("candidate_list", help="37 gene IDs, one per line")
    ap.add_argument("outdir")
    ap.add_argument("--big", default="Big_LK")
    ap.add_argument("--sn14", default="SN_14")
    ap.add_argument("--sn17", default="SN_17")
    ap.add_argument("--sixn", default="A6n")
    args = ap.parse_args()
    import gzip, os
    os.makedirs(args.outdir, exist_ok=True)
    candidates = {clean_gene_id(x) for x in open(args.candidate_list) if x.strip() and not x.startswith("#")}
    if len(candidates) != 37:
        raise SystemExit(f"Expected 37 unique candidate IDs, observed {len(candidates)}")
    sample_aliases = {"BIG": args.big, "SN_14": args.sn14, "SN_17": args.sn17, "6n": args.sixn}
    required = list(sample_aliases.values())
    opener = gzip.open if args.vcf.endswith(".gz") else open
    records=[]
    missing_ann=0; missing_candidate_ann=0; header_samples=None
    with opener(args.vcf, "rt") as f:
        for line in f:
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                h=line.rstrip("\n").split("\t")
                header_samples=h[9:]
                miss=[s for s in required if s not in header_samples]
                if miss: raise SystemExit("VCF missing required samples: " + ",".join(miss))
                continue
            if line.startswith("#"): continue
            x=line.rstrip("\n").split("\t")
            if len(x) < 10: continue
            chrom,pos,vid,ref,altstr,qual,filt,info,fmt=x[:9]
            alts=altstr.split(",")
            inf=parse_info(info)
            ann=inf.get("ANN")
            if not ann:
                missing_ann += 1; continue
            fmt_keys=fmt.split(":")
            sample_cols={s: x[9+header_samples.index(s)] for s in required}
            for ann_entry in str(ann).split(","):
                p=ann_entry.split("|")
                p += [""] * (16-len(p))
                allele, effect, impact, gene_name, gene_id, feature_type, feature_id, biotype, rank, hgvs_c, hgvs_p = p[:11]
                gid=clean_gene_id(gene_id or gene_name)
                if gid not in candidates: continue
                # SnpEff ANN allele is matched to the ALT allele string, not assumed to be ALT1.
                if allele in alts:
                    alt_index=alts.index(allele)+1
                elif len(alts)==1:
                    alt_index=1
                else:
                    # Ambiguous multi-allelic ANN allele: keep record, but mark genotypes as unresolved.
                    alt_index=None
                g={}
                for label,sample in sample_aliases.items():
                    if alt_index is None:
                        g[label]={"gt": sample_cols[sample].split(":")[0], "ploidy":"", "alt_dosage":"", "class":"ANN_ALT_UNRESOLVED"}
                    else:
                        g[label]=parse_gt(sample_cols[sample], fmt_keys, alt_index)
                big=g["BIG"]; sn14=g["SN_14"]
                fixed = ((big["class"]=="HOM_REF" and sn14["class"]=="HOM_ALT") or
                         (big["class"]=="HOM_ALT" and sn14["class"]=="HOM_REF"))
                records.append({
                    "Gene_ID":gid,"Chr":chrom,"Pos":pos,"REF":ref,"ALT":allele,
                    "Effect":effect,"Impact":impact,"Gene_Name":gene_name,"SnpEff_Gene_ID":gene_id,
                    "Feature_Type":feature_type,"Feature_ID":feature_id,"Transcript_Biotype":biotype,
                    "Rank":rank,"HGVS_c":hgvs_c,"HGVS_p":hgvs_p,
                    "BIG_GT":big["gt"],"BIG_class":big["class"],"BIG_alt_dosage":big["alt_dosage"],
                    "SN14_GT":sn14["gt"],"SN14_class":sn14["class"],"SN14_alt_dosage":sn14["alt_dosage"],
                    "SN17_GT":g["SN_17"]["gt"],"SN17_class":g["SN_17"]["class"],"SN17_alt_dosage":g["SN_17"]["alt_dosage"],
                    "6n_GT":g["6n"]["gt"],"6n_class":g["6n"]["class"],"6n_alt_dosage":g["6n"]["alt_dosage"],
                    "BIG_vs_SN14_fixed_homozygous_difference":fixed,
                    "VCF_ID":vid,"QUAL":qual,"FILTER":filt
                })
    if header_samples is None: raise SystemExit("VCF header #CHROM not found")
    out_all=os.path.join(args.outdir,"candidate37_all_variants_four_accessions.tsv")
    cols=list(records[0].keys()) if records else ["Gene_ID","Chr","Pos","REF","ALT","Effect","Impact"]
    with open(out_all,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter="\t");w.writeheader();w.writerows(records)
    out_hm=os.path.join(args.outdir,"candidate37_HIGH_MODERATE_four_accessions.tsv")
    with open(out_hm,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter="\t");w.writeheader()
        w.writerows(r for r in records if r.get("Impact") in ("HIGH","MODERATE"))

    # Collapse transcript-level ANN records to unique gene/site for impact counts.
    site_best={}
    for r in records:
        k=(r["Gene_ID"],r["Chr"],r["Pos"],r["REF"],r["ALT"])
        if k not in site_best or IMPACT_RANK.get(r["Impact"],0)>IMPACT_RANK.get(site_best[k]["Impact"],0):
            site_best[k]=r
    summary=[]
    for gene in sorted(candidates):
        rr=[r for r in site_best.values() if r["Gene_ID"]==gene]
        high=sum(r["Impact"]=="HIGH" for r in rr)
        moderate=sum(r["Impact"]=="MODERATE" for r in rr)
        fixed=sum(bool(r["BIG_vs_SN14_fixed_homozygous_difference"]) for r in rr)
        variable4=sum(len({r[f+"_class"] for f in ("BIG","SN14","SN17","6n") if r[f+"_class"] not in ("MISSING","NO_GT","ANN_ALT_UNRESOLVED")})>1 for r in rr)
        summary.append({"Gene_ID":gene,"Unique_variant_sites":len(rr),"HIGH_sites":high,"MODERATE_sites":moderate,
                        "LOW_sites":sum(r["Impact"]=="LOW" for r in rr),"MODIFIER_sites":sum(r["Impact"]=="MODIFIER" for r in rr),
                        "BIG_vs_SN14_fixed_sites":fixed,"Sites_with_genotype_class_difference_among_four":variable4,
                        "Transcript_ANN_records":sum(r["Gene_ID"]==gene for r in records)})
    out_sum=os.path.join(args.outdir,"candidate37_variant_summary_four_accessions.tsv")
    with open(out_sum,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0].keys()),delimiter="\t");w.writeheader();w.writerows(summary)
    high_genes=sorted({r["Gene_ID"] for r in site_best.values() if r["Impact"]=="HIGH"})
    high_sites=[r for r in site_best.values() if r["Impact"]=="HIGH"]
    out_high=os.path.join(args.outdir,"candidate37_HIGH_sites_four_accessions.tsv")
    with open(out_high,"w",newline="") as f:
        hcols=list(high_sites[0].keys()) if high_sites else cols
        w=csv.DictWriter(f,fieldnames=hcols,delimiter="\t");w.writeheader();w.writerows(high_sites)
    print("Candidates:",len(candidates))
    print("ANN records mapped to candidate genes:",len(records))
    print("Unique gene/variant sites:",len(site_best))
    print("HIGH-impact unique sites:",len(high_sites))
    print("Genes with HIGH-impact sites:",", ".join(high_genes) if high_genes else "None")
    print("VCF records without ANN:",missing_ann)
    print("Outputs:",out_all,out_hm,out_sum,out_high,sep="\n")

if __name__=="__main__": main()
