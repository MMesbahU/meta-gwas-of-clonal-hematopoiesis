#!/bin/bash

## UKB200k data: /medpop/esp2/projects/UK_Biobank/WES_200K/dbNSFP/result/WES_200K.pick_v2.dbNSFP.vep.gz
# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/mask_files
## for chr in {1..22}; do bash /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02.GWAS/3.RVAS/ukbb/1.prepare_VEP_input.sh /medpop/esp2/projects/UK_Biobank/WES_200K/dbNSFP/result/WES_200K.pick_v2.dbNSFP.vep.gz /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/mask_files/chr${chr}.UKB_2000K_WES.vep.hc_LOF.annotation chr${chr}; done &
in_vep=${1}
out_regenie_annot=${2}
chrom=${3}

zgrep -v '^##' ${in_vep}  | \
awk -v chr=${chrom} '
BEGIN{FS=OFS="\t"}
NR==1{
  for(i=1;i<=NF;i++){
  	if($i=="#Uploaded_variation") vid=i
	if($i=="Chr") CHROM=i
        if($i=="Gene") gene=i
	if($i=="SYMBOL") gene_SYMBOL=i
	if($i=="IMPACT") impact=i
	if($i=="LoF") lof=i
     }
     next   
}
$CHROM==chr && $impact=="HIGH" && $lof=="HC" {
	print $vid,$gene":"$gene_SYMBOL,"LoF"
}' | awk '!seen[$1]++' > ${out_regenie_annot}

