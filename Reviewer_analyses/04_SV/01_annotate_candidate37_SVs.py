#!/usr/bin/env python3
"""Overlap a four-accession structural-variant VCF with the 37 candidate genes.

This script annotates an existing SV VCF; it does not call SVs from reads.
Gene-body overlaps are reported separately from optional flanking overlaps.
"""
import argparse, csv, gzip, os, re

def attrs(s):
    d={}
    for m in re.finditer(r'([A-Za-z0-9_.:-]+) "([^"]*)"',s): d[m.group(1)]=m.group(2)
    return d

def gt_class(gt):
    a=re.split(r"[/|]",gt)
    if not a or any(x in (".","") for x in a): return "MISSING"
    if all(x=="0" for x in a): return "HOM_REF"
    if len(set(a))==1: return "HOM_ALT"
    return "HET_OR_MULTI"

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("sv_vcf")
    ap.add_argument("gtf")
    ap.add_argument("candidate_list")
    ap.add_argument("outdir")
    ap.add_argument("--flank",type=int,default=2000,help="Up/downstream window; 0 disables flanks")
    ap.add_argument("--samples",default="Big_LK,SN_14,SN_17,A6n")
    a=ap.parse_args(); os.makedirs(a.outdir,exist_ok=True)
    genes={x.strip() for x in open(a.candidate_list) if x.strip() and not x.startswith("#")}
    intervals={}
    with open(a.gtf) as f:
        for line in f:
            if not line.strip() or line.startswith("#"): continue
            c=line.rstrip("\n").split("\t")
            if len(c)<9: continue
            at=attrs(c[8]); gid=re.sub(r"\.[0-9]+$","",at.get("gene_id",""))
            if gid not in genes: continue
            chrom=c[0]; start=int(c[3]); end=int(c[4]); strand=c[6]
            if gid not in intervals: intervals[gid]=[chrom,start,end,strand]
            else:
                intervals[gid][1]=min(intervals[gid][1],start); intervals[gid][2]=max(intervals[gid][2],end)
    missing=genes-set(intervals)
    opener=gzip.open if a.sv_vcf.endswith(".gz") else open
    required=[x.strip() for x in a.samples.split(",")]
    rows=[]; samples=None
    with opener(a.sv_vcf,"rt") as f:
        for line in f:
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                h=line.rstrip().split("\t"); samples=h[9:]
                miss=set(required)-set(samples)
                if miss: raise SystemExit("SV VCF missing samples: "+",".join(sorted(miss)))
                continue
            if line.startswith("#"): continue
            c=line.rstrip().split("\t")
            chrom,pos,vid,ref,alt,qual,filt,info,fmt=c[:9]
            info_d={}
            for z in info.split(";"):
                if "=" in z:
                    k,v=z.split("=",1);info_d[k]=v
            svtype=info_d.get("SVTYPE",alt.strip("<>").split(":")[0])
            start=int(pos); end=int(info_d.get("END",start))
            if end<start: start,end=end,start
            fmtkeys=fmt.split(":"); gt_i=fmtkeys.index("GT") if "GT" in fmtkeys else None
            gts={}
            for s in required:
                val=c[9+samples.index(s)].split(":")
                gt=val[gt_i] if gt_i is not None and gt_i<len(val) else "."
                gts[s]=gt
            big_cls=gt_class(gts[required[0]]); sn_cls=gt_class(gts[required[1]])
            for gene,(gchr,gstart,gend,strand) in intervals.items():
                if chrom!=gchr: continue
                overlap=max(0,min(end,gend)-max(start,gstart)+1)
                if overlap>0: region="GENE_BODY"
                elif a.flank and end>=max(1,gstart-a.flank) and start<=gend+a.flank: region="FLANK_{}BP".format(a.flank)
                else: continue
                rows.append({"Gene_ID":gene,"Chr":chrom,"SV_Start":start,"SV_End":end,"SV_ID":vid,
                             "SVTYPE":svtype,"SVLEN":info_d.get("SVLEN",""),"Region":region,
                             "Gene_Start":gstart,"Gene_End":gend,"Overlap_bp":overlap,
                             "BIG_GT":gts[required[0]],"SN14_GT":gts[required[1]],
                             "SN17_GT":gts[required[2]],"6n_GT":gts[required[3]],
                             "BIG_class":big_cls,"SN14_class":sn_cls,
                             "BIG_vs_SN14_GT_class_diff":big_cls!=sn_cls})
    out=os.path.join(a.outdir,"candidate37_SV_gene_overlaps.tsv")
    cols=list(rows[0].keys()) if rows else ["Gene_ID","Chr","SV_Start","SV_End","SV_ID","SVTYPE","Region"]
    with open(out,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter="\t");w.writeheader();w.writerows(rows)
    with open(os.path.join(a.outdir,"candidate37_SV_missing_GTF_IDs.list"),"w") as f:
        f.write("\n".join(sorted(missing))+ ("\n" if missing else ""))
    print("Candidate genes with GTF coordinates:",len(intervals),"/",len(genes))
    print("SV overlap rows:",len(rows));print("Output:",out)
if __name__=="__main__": main()
