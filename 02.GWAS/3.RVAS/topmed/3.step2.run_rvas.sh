#!/bin/bash

# change psam file headers to #FID IID SEX from #IID SEX
# for chr in {1..22}; do /medpop/esp2/mesbah/tools/plink2_linux_x86_64_20200831 --pfile /broad/hptmp/mesbah/RefSeq/topmed_12/TOPMed_N72883.freeze.12c.chr$chr.pass_only --make-just-psam cols=fid,sex --out /broad/hptmp/mesbah/RefSeq/topmed_12/new_psam/TOPMed_N72883.freeze.12c.chr$chr.pass_only; done

## August 31, 2026
# AAF: [5%,1%,0.1%,0.01%,0.001%]
# qsub -t 1-22 -wd /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/tmpdir -R y -l h_vmem=20G -l h_rt=20:00:00 -pe smp 2 -binding linear:2 -N step2.topmed_rvas.multianc /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02.GWAS/3.RVAS/topmed/3.step2.run_rvas.sh /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/step2/p05 2 "0.05,0.01,0.001,0.0001,0.00001" /broad/hptmp/mesbah/RefSeq/topmed_12/TOPMed_N72883.freeze.12c /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/topmed_v10/pheno/TOPMed_GWAS_pheno.MultiANC.04_23_2024.v02.tsv.gz "hasCHvaf02,hasCHvaf10,hasDNMT3A,hasTET2,hasASXL1,hasSF,hasDDR" "PC{1:20},AgeAtBloodDraw,Sqrd_AgeAtBloodDraw" "Genetic_Sex,GenANC,STUDY,Sequencing_Center,TOPMed_Phase" /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/topmed_v10/gwas/MultiANC/step1/NULL_MODEL_pred.list "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/TOPMed_N72883.freeze.12c.chr" ".vep.hc_LOF.annotation" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/TOPMed_N72883.freeze.12c.chr" ".vep.hc_LOF.setlist" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/lof.mask" "TOPMed_WGS_RVAS_N72883" "TOPMed_N72883.RVAS_out_firth_aaf00001.chr" 0.05 5
# AAF: [5%,2%,1%,0.1%,0.01%,0.001%]
# qsub -t 1-22 -wd /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/tmpdir -R y -l h_vmem=20G -l h_rt=20:00:00 -pe smp 2 -binding linear:2 -N step2.topmed_rvas.multianc.p01 /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02.GWAS/3.RVAS/topmed/3.step2.run_rvas.sh /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/step2/p01 2 "0.05,0.02,0.01,0.001,0.0001,0.00001" /broad/hptmp/mesbah/RefSeq/topmed_12/TOPMed_N72883.freeze.12c /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/topmed_v10/pheno/TOPMed_GWAS_pheno.MultiANC.04_23_2024.v02.tsv.gz "hasCHvaf02,hasCHvaf10,hasDNMT3A,hasTET2,hasASXL1,hasSF,hasDDR" "PC{1:20},AgeAtBloodDraw,Sqrd_AgeAtBloodDraw" "Genetic_Sex,GenANC,STUDY,Sequencing_Center,TOPMed_Phase" /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/topmed_v10/gwas/MultiANC/step1/NULL_MODEL_pred.list "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/TOPMed_N72883.freeze.12c.chr" ".vep.hc_LOF.annotation" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/TOPMed_N72883.freeze.12c.chr" ".vep.hc_LOF.setlist" "/medpop/esp2/mesbah/projects/Meta_GWAS/rerun/topmed_N72k/rvas/mask_files/lof.mask" "TOPMed_WGS_RVAS_N72883" "TOPMed_N72883.RVAS_out_firth_aaf00001mac5p01.chr" 0.01 5

###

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
outdir=${1}
cpus=${2} # 2
aaf_bin=${3} # 0.05,0.01,0.001,0.0001
pgen_prefix=${4} # /broad/hptmp/mesbah/RefSeq/topmed_12/TOPMed_N72883.freeze.12c.chr22.pass_only.pgen 
pgen=${pgen_prefix}.chr${chr}.pass_only
phenoFile=${5} # /medpop/esp2/mesbah/projects/Meta_GWAS/rerun/mgbb53k/mgbb53k.imp_new.noRel_sk.Feb2024.tsv.gz
phenoColList=${6} # "hasCHvaf02,hasCHvaf10,hasDNMT3A,hasTET2,hasASXL1,hasSF,hasDDR"
covarColList=${7} # "PC{1:10},Age_Genotyping,sqrAge_Genotyping"
catCovarList=${8} # "Sex,ancestry_pred,Batch_CHIP_call"
pred=${9} # /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/MGBB53k/MultiANC/step1/NULL_MODEL_pred.modified.list
annot_prefix=${10} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/chr"
annot_suffix=${11} # ".MGB_53K_WES.vep.hc_LOF.annotation"
anno_file=${annot_prefix}${chr}${annot_suffix}
set_prefix=${12} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/chr"
set_suffix=${13} # ".MGB_53K_WES.vep.hc_LOF.setlist"
setlist=${set_prefix}${chr}${set_suffix}
mask_def=${14} # "/medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/02_2.RVAS/mask_files/lof.mask"
cohort=${15} #"MGB_WES_RVAS"
outprefix=${16} # MGB_53K_WES.RVAS_out_firth.chr
outFile=${outdir}/${outprefix}${chr}
pThresh=${17}
minMAC=${18}
##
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
	--pgen ${pgen} \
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
	--threads ${cpus} \
	--pThresh ${pThresh} \
	--minMAC ${minMAC}

## min mac 5
# p for correction < 0.01


######### Clock time #########
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'
######### Clock time ########



