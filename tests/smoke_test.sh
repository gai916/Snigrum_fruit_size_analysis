#!/usr/bin/env bash
# 不需要R/WGCNA；检查WGS解析、517->515名单处理、GTF ID映射的关键逻辑。
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

cat > "$TMP/test.snpeff.vcf" <<'VCF'
##fileformat=VCFv4.2
##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Big_LK	SN_14	SN_17	A6n
H1Chr01	100	.	A	G	60	PASS	ANN=G|missense_variant|MODERATE|GENEMARK_NAME|Snigrum_00G000001|transcript|tx1|protein_coding||c.1A>G|p.Lys1Arg	GT:DP	1/1:20	0/0:18	0/0:15	0/0:15
H1Chr01	200	.	C	T	60	PASS	ANN=T|stop_gained|HIGH|GENEMARK_NAME|Snigrum_00G000002|transcript|tx2|protein_coding||c.2C>T|p.Gln1*	DP:GT	20:0/0	18:1/1	15:0/0	15:0/0
H1Chr01	300	.	A	G,T	60	PASS	ANN=G|missense_variant|MODERATE|x|Snigrum_00G000003|transcript|tx3|protein_coding||c.3A>G|p.Ala1Gly	GT:DP	1/1:20	0/0:20	0/0:20	0/0:20
H1Chr01	400	.	A	C	60	PASS	ANN=C|missense_variant|MODERATE|x|Snigrum_00G000004|transcript|tx4|protein_coding||c.4A>C|p.Ala2Pro	GT:DP	0/1:20	0/0:20	0/0:20	0/0:20
VCF

python3 "$ROOT/03_SnpEff/02_build_genome_sequencing_all_region.py" \
  "$TMP/test.snpeff.vcf" "$TMP/wgs_genes.tsv" --big-sample Big_LK --small-sample SN_14 >/dev/null
[[ "$(wc -l < "$TMP/wgs_genes.tsv")" -eq 2 ]]
grep -q 'Snigrum_00G000001' "$TMP/wgs_genes.tsv"
grep -q 'Snigrum_00G000002' "$TMP/wgs_genes.tsv"
! grep -q 'Snigrum_00G000003' "$TMP/wgs_genes.tsv"

cat > "$TMP/wgs.tsv" <<'WGS'
Snigrum_00G000001	chr1	1	2	+	A	T	missense	MODERATE	CDS	group
Snigrum_00G000002	chr1	3	4	+	A	T	missense	MODERATE	CDS	group
Snigrum_00G000003	chr1	5	6	+	A	T	missense	MODERATE	CDS	group
Snigrum_NLR_00G000850	chr1	7	8	+	A	T	missense	MODERATE	CDS	group
Snigrum_NLR_00G015550	chr1	9	10	+	A	T	missense	MODERATE	CDS	group
WGS
cat > "$TMP/rna.txt" <<'RNA'
Snigrum_00G000001
Snigrum_00G000002
Snigrum_00G000003
Snigrum_NLR_00G000850
Snigrum_NLR_00G015550
RNA
cat > "$TMP/test.gtf" <<'GTF'
chr1	test	transcript	1	2	.	+	.	gene_id "Snigrum_00G000001"; transcript_id "tx1";
chr1	test	transcript	3	4	.	+	.	transcript_id "tx2"; gene_id "Snigrum_00G000002";
chr1	test	transcript	5	6	.	+	.	gene_id "Snigrum_00G000003"; transcript_id "tx3";
chr1	test	transcript	9	10	.	+	.	transcript_id "tx_nlr2"; gene_id "Snigrum_NLR_00G015550";
GTF
cat > "$TMP/cds.fa" <<'CDS'
>tx1
ATG
>tx2
ATG
>tx3
ATG
>tx_nlr2
ATG
CDS
cat > "$TMP/pep.fa" <<'PEP'
>tx1
M
>tx2
M
>tx3
M
>tx_nlr2
M
PEP
cat > "$TMP/anno.tsv" <<'ANNO'
Chr	Start	End	GeneID	GO	IPR	Ara
chr1	1	2	Snigrum_00G000001	GO:1	IPR:1	AT1G1
chr1	3	4	Snigrum_00G000002	GO:2	IPR:2	AT1G2
chr1	5	6	Snigrum_00G000003	GO:3	IPR:3	AT1G3
ANNO

python3 "$ROOT/04_Integration/build_intersection_tables.py" \
  --wgs "$TMP/wgs.tsv" --rna "$TMP/rna.txt" --gtf "$TMP/test.gtf" \
  --cds "$TMP/cds.fa" --pep "$TMP/pep.fa" --anno "$TMP/anno.tsv" \
  --exclude-list "$ROOT/04_Integration/historical_excluded_NLR_geneIDs.txt" \
  --outdir "$TMP/integration" --strict 0 >/dev/null
[[ "$(wc -l < "$TMP/integration/intersection_genes.list")" -eq 5 ]]
[[ "$(wc -l < "$TMP/integration/candidate_515.list")" -eq 3 ]]
grep -q 'Snigrum_NLR_00G000850' "$TMP/integration/excluded_2_NLR.tsv"
grep -q 'Snigrum_NLR_00G015550' "$TMP/integration/excluded_2_NLR.tsv"
[[ "$(wc -l < "$TMP/integration/table_final_intersection_all517.tsv")" -eq 5 ]]

cat > "$TMP/map.gtf" <<'MAP'
chr1	test	transcript	1	2	.	+	.	transcript_id "MSTRG.1.1"; gene_id "MSTRG.1"; ref_gene_id "Snigrum_00G000001";
chr1	test	gene	1	2	.	+	.	gene_id "Snigrum_00G000002";
MAP
python3 "$ROOT/05_WGCNA/02_build_id_mapping.py" "$TMP/map.gtf" "$TMP/map.tsv" >/dev/null
grep -q $'MSTRG.1\tSnigrum_00G000001' "$TMP/map.tsv"
grep -q $'Snigrum_00G000002\tSnigrum_00G000002' "$TMP/map.tsv"
[[ "$(wc -l < "$ROOT/05_WGCNA/expected_candidate37_geneIDs.txt")" -eq 37 ]]

echo "SMOKE TEST PASSED: historical BIG-vs-SN14 variant parsing; 517->515 NLR exclusion; GTF ID mapping; 37-ID reference list."
