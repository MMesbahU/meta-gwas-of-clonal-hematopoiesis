#!/bin/bash

# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/{mask_files,step2}

## for chr in {1..22}; do bash /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02.GWAS/3.RVAS/topmed/1.prepare_VEP_input.sh /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr${chr}.exome_region.variant_only.tsv.gz /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/TOPMed_N72883.freeze.12c.chr${chr}.vep.hc_LOF.annotation; done
in_vep=${1}
out_regenie_annot=${2}
zgrep -v '^##' ${in_vep}  | \
awk '
BEGIN{FS=OFS="\t"}
NR==1{
  for(i=1;i<=NF;i++){
  	if($i=="#Uploaded_variation") vid=i
        if($i=="Gene") gene=i
	if($i=="IMPACT") impact=i
	if($i=="LoF") lof=i
     }
     next   
}
$impact=="HIGH" && $lof=="HC" {
	print $vid,$gene,"LoF"
}' | awk '!seen[$1]++' > ${out_regenie_annot}

