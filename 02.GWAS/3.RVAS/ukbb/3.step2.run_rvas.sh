#!/bin/bash

## /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/wes200k_fam/ukb23156_c22_v1.genotype_variant_sample_QCed.app7089.fam

## UKB200k step1: /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/inputUKB/2024_ukbb/step1/MultiAnc/NULL_MODEL_pred.list
## WES liked to "app17488"
## UKB:  mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/step2
## NOTE: change sample ids to our ukb app 7089 link_app <- fread("/medpop/esp2/projects/UK_Biobank/WES_200K/QCED_plink/ukb_app17488_app7089_link.csv", header=T)
# ukb200k_chip <- fread("/Volumes/medpop_esp2/mesbah/datasets/CHIP/UKBB/ukb450_2023/CH_phenoCovar.ukb200k_N193342.28cols.03_05_2024.tsv.gz", header=T)

## Sep 21, 2026
# AAF: [5%,1%,0.1%,0.01%,0.001%]
# qsub -t 1-22 -wd /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/tmpdir -R y -l h_vmem=30G -l h_rt=10:00:00 -pe smp 2 -binding linear:2 -N step2.ukbb200k_rvas /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02.GWAS/3.RVAS/ukbb/3.step2.run_rvas.sh /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/step2 2 "0.05,0.01,0.001,0.0001,0.00001" /medpop/esp2/mesbah/datasets/CHIP/UKBB/ukb450_2023/CH_phenoCovar.ukb200k_N193342.28cols.03_05_2024.tsv.gz "hasCH,hasCHvaf10,hasDNMT3A,hasTET2,hasASXL1,hasSF,hasDDR" "PC{1:10},Age_at_recruitment,sqrtAge_at_recruitment" "Genetic_Sex,GenoBatch,knn" /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/inputUKB/2024_ukbb/step1/MultiAnc/NULL_MODEL_pred.list "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/mask_files/chr" ".UKB_2000K_WES.vep.hc_LOF.gene.annotation" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/mask_files/chr" ".UKB_2000K_WES.vep.hc_LOF.gene.setlist" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/rvas/mask_files/lof.mask" "UKB200kMultiAnc_WES_RVAS" "UKB_200K_WES_MultiAnc.RVAS_out_firth.chr"

##########################################################################
source /broad/software/scripts/useuse

source /home/unix/muddin/.bashrc

use Anaconda3

## to install
# conda create -n regenie_env -c conda-forge -c bioconda regenie
## Update from v3.1g to v3.1.3g to 4.1
# conda update -n regenie_env -c conda-forge -c bioconda regenie
# conda update -n base conda
# source activate regenie_env
# source activate /home/unix/muddin/micromamba/envs/regenie_env
# conda init bash

conda activate regenie_env

# conda deactivate
#########################################################################
chr=${SGE_TASK_ID}
# /medpop/esp2/projects/UK_Biobank/WES_200K/QCED_plink/ukb23156_c22_v1.genotype_variant_sample_QCed.{bim,bed}
bed_bim_prefix="/medpop/esp2/projects/UK_Biobank/WES_200K/QCED_plink/ukb23156_c${chr}_v1.genotype_variant_sample_QCed"
fam_file="/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/UKBB200k/wes200k_fam/ukb23156_c${chr}_v1.genotype_variant_sample_QCed.app7089.fam"
###
cp ${bed_bim_prefix}.bim /broad/hptmp/mesbah/RefSeq/wes200k/
cp ${fam_file} /broad/hptmp/mesbah/RefSeq/wes200k/$(basename ${bed_bim_prefix} ).fam
cp ${bed_bim_prefix}.bed /broad/hptmp/mesbah/RefSeq/wes200k/

plink_files=/broad/hptmp/mesbah/RefSeq/wes200k/ukb23156_c${chr}_v1.genotype_variant_sample_QCed
###
outdir=${1}
cpus=${2} # 2
aaf_bin=${3} # 0.05,0.01,0.001,0.0001,0.00001
phenoFile=${4} # /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/mgbb53k/mgbb53k.imp_new.noRel_sk.Feb2024.tsv.gz
phenoColList=${5} # "hasCHvaf02,hasCHvaf10,hasDNMT3A,hasTET2,hasASXL1,hasSF,hasDDR"
covarColList=${6} # "PC{1:10},Age_Genotyping,sqrAge_Genotyping"
catCovarList=${7} # "Sex,ancestry_pred,Batch_CHIP_call,knn"
pred=${8} # /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/inputUKB/2024_ukbb/step1/MultiAnc/NULL_MODEL_pred.list 
# /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/MGBB53k/MultiANC/step1/NULL_MODEL_pred.modified.list
annot_prefix=${9} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/chr"
annot_suffix=${10} # ".MGB_53K_WES.vep.hc_LOF.annotation"
anno_file=${annot_prefix}${chr}${annot_suffix}
set_prefix=${11} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/chr"
set_suffix=${12} # ".MGB_53K_WES.vep.hc_LOF.setlist"
setlist=${set_prefix}${chr}${set_suffix}
mask_def=${13} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/lof.mask"
cohort=${14} #"UKB200k_WES_RVAS"
outprefix=${15} # UKB_200K_WES.RVAS_out_firth.chr
outFile=${outdir}/${outprefix}${chr}
######
#########################################################################
######### Clock time
echo -e "Job started at: $(date)"
Job_START=$(date +%s)
#########
echo -e "##########################\n"
echo -e "Job interval: chr${chr}\t\n"
echo -e "##########################\n"
########
## Run Regenie
regenie \
	--step 2 \
	--bed ${plink_files} \
	--covarFile ${phenoFile} \
	--phenoFile ${phenoFile} \
	--bt \
	--firth \
	--approx \
	--phenoColList ${phenoColList} \
	--covarColList ${covarColList} \
	--catCovarList ${catCovarList} \
	--pred ${pred} \
	--anno-file ${anno_file} \
	--set-list ${setlist} \
	--mask-def ${mask_def} \
	--aaf-bins ${aaf_bin} \
	--write-mask \
	--bsize 200 \
	--htp ${cohort} \
	--out ${outFile} \
	--vc-tests skato,acato-full \
	--rgc-gene-p \
	--threads ${cpus}


######### Clock time #########
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'
######### Clock time ########



