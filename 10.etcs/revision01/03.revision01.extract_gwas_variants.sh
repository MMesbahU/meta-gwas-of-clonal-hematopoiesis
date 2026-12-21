#!/bin/bash

### Revision: Nov 2026
# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026
# ls -lhv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/output/*.out.gz | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026/gwama_file.20261123.list

# my_gwas_list="/medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026/gwama_file.20261123.list";qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tmpdir -N revision01.snv_extract -l h_rt=01:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l ${my_gwas_list} | awk '{print $1}') /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/10.etcs/revision01/03.revision01.extract_gwas_variants.sh ${my_gwas_list} /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026 /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/sorted.all_gwas_vars_p5e8_list.tsv

# ls /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/output/*.ukb_aou_topmed_mgbb_biovu.out.gz | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026/gwama_file.20261124.list
# my_gwas_list="/medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026/gwama_file.20261124.list";qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tmpdir -N revision01.snv_extract.biovu -l h_rt=01:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l ${my_gwas_list} | awk '{print $1}') /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/10.etcs/revision01/03.revision01.extract_gwas_variants.sh ${my_gwas_list} /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026 /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/sorted.all_gwas_vars_p5e8_list.tsv

########
### Feb 1, 2025 
# my_gwas_list="/medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/main_metagwas_files.20260323.list";qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tmpdir -N main_snv_extract -l h_rt=05:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l ${my_gwas_list} | awk '{print $1}') /medpop/esp2/mesbah/tools/CHIP_metaAnalysis/03.Meta-Analysis/03.Plots/extract_gwas_variants.sh ${my_gwas_list} /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tables/main /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/sorted.all_gwas_vars_p5e8_list.tsv

# Feb 2025

# GWAMA header 
# zcat /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/out/GWAMA.chr1_22.hasTET2.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k_BioVU54k_MCPS136k.out.gz | head -1 | sed 's:_-:negative_:g' | sed 's:-::g' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/GWAMA_out_file_header.tsv

#######
### This script will grep SNV list from a GWAMA output file
######
source /broad/software/scripts/useuse
#---
list_gwama_summary_file=${1}

outDir=${2}

query_snp_list=${3}
#--
gwas_file=$(awk -v var=${SGE_TASK_ID} 'NR==var{print $1}' ${list_gwama_summary_file} )

outFile=${outDir}/overlap_sr${SGE_TASK_ID}.$(basename ${gwas_file} ".gz").tsv

##
######### Clock time
echo -e "Job started at: $(date)"
Job_START=$(date +%s)

###########
# Run
zcat ${gwas_file} | head -1 | sed 's:_-:negative_:g' | sed 's:-::g' > ${outFile}

zgrep -f ${query_snp_list} ${gwas_file} >> ${outFile}

#########

######### Clock time #########
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'
######### Clock time ########
#---


