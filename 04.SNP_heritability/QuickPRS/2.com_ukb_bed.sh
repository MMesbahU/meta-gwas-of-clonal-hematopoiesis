#!/bin/bash

# Revision: 2026 
# bed_path="/broad/hptmp/mesbah/dataset/ukbb/ukbb_v3/imp_v3"; rm /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_list_beds.2026.txt; for chr in {2..22}; do echo "${bed_path}/ukb_imp_chr${chr}_v3.bed ${bed_path}/ukb_imp_chr${chr}_v3.bim ${bed_path}/ukb_imp_chr${chr}_v3.fam" >> /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_list_beds.2026.txt; done

# qsub -R y -wd /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/tmpdir -N revision2026.comb_plink_beds -l h_vmem=60G -l h_rt=10:00:00 -pe smp 6 -binding linear:6 /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/04.SNP_heritability/QuickPRS/2.com_ukb_bed.sh 1 6 /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_list_beds.2026.txt /broad/hptmp/mesbah/dataset/ukbb/ukbb_v3/imp_v3 /broad/hptmp/mesbah/dataset/ukbb/ukbb_v3/imp_v3

########## END ###
## Nov 2024:
# qsub -R y -wd /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/tmpdir -N comb_plink_beds -l h_vmem=20G -l h_rt=5:00:00 -pe smp 6 -binding linear:6  /medpop/esp2/mesbah/tools/CHIP_metaAnalysis/04.SNP_heritability/QuickPRS/com_ukb_bed.sh 1 6 /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_list_beds.txt /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3
##
# for chr in {2..22}; do echo "/medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_imp_chr${chr}_v3.bed /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_imp_chr${chr}_v3.bim /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_imp_chr${chr}_v3.fam" >> /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_list_beds.txt; done

source /broad/software/scripts/useuse

use .plink-1.90b

# input
chr=${1} # 1

numThreads=${2}

ukb_list_beds=${3} # ukb_list_beds.txt

bed_dir=${4} # /broad/hptmp/mesbah/dataset/ukbb/ukbb_v3/imp_v3
# /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/
outDir=${5}

plinkBEDfile=${bed_dir}/ukb_imp_chr${chr}_v3.bed

plinkBIMfile=${bed_dir}/ukb_imp_chr${chr}_v3.bim

plinkFAMfile=${bed_dir}/ukb_imp_chr${chr}_v3.fam

outPlinkfile=${outDir}/ukb_imp_chr1_22_v3
# 
############################# Clock Time: Start
echo -e "Job started at: $(date)"

Job_START=$(date +%s)
############################

#plink2=/medpop/esp2/mesbah/tools/plink2
# ${plink2} 
plink \
	--bed ${plinkBEDfile} \
	--bim ${plinkBIMfile} \
	--fam ${plinkFAMfile} \
	--merge-list ${ukb_list_beds} \
	--threads ${numThreads} \
	--make-bed \
	--out ${outPlinkfile}
#########
# head /medpop/esp2/mesbah/datasets/ukbb/ukbb_v3/imp_v3/ukb_imp_chr1_22_v3.original.bim 
# 1	rs3094315	0	752566	G	A

mv ${outPlinkfile}.bim ${outPlinkfile}.original.bim

awk '{print $1"\t"$1":"$4"\t"$3"\t"$4"\t"$5"\t"$6}' ${outPlinkfile}.original.bim > ${outPlinkfile}.bim 
############################# Clock Time: END
echo "Job ended at: $(date)" 

Job_END=$(date +%s)


echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'

##############################


