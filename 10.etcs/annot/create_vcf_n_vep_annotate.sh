#!/bin/bash


##
# echo -e "##fileformat=VCFv4.2" > vcf/TOPMed_N72883.freeze.12c.chr1_22.variant_only.vcf
# echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" >> vcf/TOPMed_N72883.freeze.12c.chr1_22.variant_only.vcf
# for chr in {1..22}; do awk 'NR>1{print $0"\t.\t.\t."}' TOPMed_N72883.freeze.12c.chr${chr}.pass_only.pvar >> vcf/TOPMed_N72883.freeze.12c.chr1_22.variant_only.vcf; done 
##


##
for chr in {1..22}; do bcftools view -r ${chr} TOPMed_N72883.freeze.12c.chr1_22.exome_region.variant_only.vcf.gz -Oz -o TOPMed_N72883.freeze.12c.chr${chr}.exome_region.variant_only.vcf.gz; done

