#!/bin/bash

### Revision: Nov 2026
# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/revision.overlap_2026

### Feb 1, 2025 
# my_gwas_list="/medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/main_metagwas_files.20260323.list";qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tmpdir -N main_snv_extract -l h_rt=05:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l ${my_gwas_list} | awk '{print $1}') /medpop/esp2/mesbah/tools/CHIP_metaAnalysis/03.Meta-Analysis/03.Plots/extract_gwas_variants.sh ${my_gwas_list} /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/tables/main /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/sorted.all_gwas_vars_p5e8_list.tsv

# Feb 2025

# GWAMA header 
# zcat /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/out/GWAMA.chr1_22.hasTET2.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k_BioVU54k_MCPS136k.out.gz | head -1 | sed 's:_-:negative_:g' | sed 's:-::g' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/overlap_2026/GWAMA_out_file_header.tsv

#######
### This script will grep SNV list from a GWAMA output file
######
source /broad/software/scripts/useuse
# MCPS 136k
# ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/out/*MCPS136k.out.gz | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwama.multi_afr_amr_vs_mcps136k.list
# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/mcps 
# qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/tmpdir -N mcps.extract_snps -l h_rt=10:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwama.multi_afr_amr_vs_mcps136k.list | awk '{print $1}') /medpop/esp2/mesbah/tools/CHIP_metaAnalysis/03.Meta-Analysis/03.Plots/extract_gwas_variants.sh /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwama.multi_afr_amr_vs_mcps136k.list /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/mcps /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/uniq.cojo.SNP_list.tsv

#------------
# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/tmpdir
# qsub -R y -wd /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap/tmpdir -N extract_snps -l h_rt=20:00:00 -l h_vmem=30G -pe smp 1 -binding linear:1 -t 1-$(wc -l /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/n110_gwas.plus_stratified.list | awk '{print $1}') /medpop/esp2/mesbah/tools/CHIP_metaAnalysis/03.Meta-Analysis/03.Plots/extract_gwas_variants.sh /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/n110_gwas.plus_stratified.list /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/uniq.cojo.SNP_list.tsv
#---
list_gwama_summary_file=${1} # /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/n110_gwas.plus_stratified.list
outDir=${2} # /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/gwas_overlap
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
zgrep -f ${query_snp_list} ${gwas_file} >> ${outFile}
#########

######### Clock time #########
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'
######### Clock time ########
#---


