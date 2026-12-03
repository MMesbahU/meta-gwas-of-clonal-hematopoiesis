#!/bin/bash

# bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv CH_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/result/finemap 1>>/home/jupyter/result/log_file.CH_MultiANC.txt 2>>/home/jupyter/result/err_file.CH_MultiANC.txt &
#
#
#
bash_script=${1} # /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh
interval_file=${2} # /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv
trait=$3 # CH_MultiANC
geno_dir=$4 # /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22
zfileDir=$5 # /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_summary
bgenDir=$6 # /home/jupyter/tmpBgenDir
gwas_suffix=$7 # GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99
ldstore_outdir=$8 # /home/jupyter/ldstore_outdir
finemap_outdir_root=$9 # /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output
# 
bash ${bash_script} ${interval_file} ${trait} ${geno_dir} ${zfileDir} ${bgenDir} ${gwas_suffix} ${ldstore_outdir} ${finemap_outdir_root}

