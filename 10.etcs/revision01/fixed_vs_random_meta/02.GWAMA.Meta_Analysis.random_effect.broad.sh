#!/bin/bash

source /broad/software/scripts/useuse

use Tabix

# ls -lv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/*file_list.tsv | awk '{print $NF}'

############### Task: Worked
## 1. Run Meta-Analysis
## 2. sorted summary stats MAF 0.1 and N_studies>1
###########################

######### Clock time
echo -e "Job started at: $(date)"
Job_START=$(date +%s)
#########
## w/ BioVU
# while read inputfile; do qsub -R y -wd /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/tmpdir -pe smp 1 -binding linear:1 -l h_vmem=60G -l h_rt=10:00:00 -N random.w_biovu.$(basename ${inputfile} ".file_list.tsv") /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/10.etcs/revision01/02.GWAMA.Meta_Analysis.random_effect.broad.sh ${inputfile} /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/output/random_effect.$(basename ${inputfile} ".file_list.tsv"); done < <(ls -lv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/*.ukb_aou_topmed_mgbb_biovu.file_list.tsv | awk '{print $NF}')

## while read inputfile; do qsub -R y -wd /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/tmpdir -pe smp 1 -binding linear:1 -l h_vmem=60G -l h_rt=10:00:00 -N random.$(basename ${inputfile} ".file_list.tsv") /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/10.etcs/revision01/02.GWAMA.Meta_Analysis.random_effect.broad.sh ${inputfile} /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/output/random_effect.$(basename ${inputfile} ".file_list.tsv"); done < <(ls -lv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/*file_list.tsv | awk '{print $NF}')

# Failed jobs
## while read inputfile; do qsub -R y -wd /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/tmpdir -pe smp 1 -binding linear:1 -l h_vmem=60G -l h_rt=10:00:00 -N random.$(basename ${inputfile} ".file_list.tsv") /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/10.etcs/revision01/02.GWAMA.Meta_Analysis.random_effect.broad.sh ${inputfile} /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/output/random_effect.$(basename ${inputfile} ".file_list.tsv"); done < <(ls /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/{DNMT3A,TET2,ASXL1}.*_mcps.file_list.tsv | awk '{print $NF}') 

## 
gwas_list=${1}

output_prefix=${2}
#################
###
## Run GWAMA
## Random effect
GWAMA=/medpop/esp2/mesbah/tools/GWAMA_v2.2.2/GWAMA 
${GWAMA} \
	-i ${gwas_list} \
	-qt \
	--random \
	--name_marker SNPID \
	--name_n N \
	--name_ea ALT \
	--name_nea REF \
	--name_eaf AAF \
	--name_beta BETA \
	--name_se SE \
	--indel_alleles \
	-o ${output_prefix}

## compress
bgzip -f ${output_prefix}.out



###### Meta-Analysis Summary
# min MAF >=0.001 && MAF <= 0.999 && N_Studies>1
### Extart SNP present in >=2 studies, MAF>=0.1%
# zcat  metaGWAS.CHIP.TOPMed2019UKB200kMGBB53kBioVU54k.out.gz | awk '(NR==1){print "RSID\tREF\tALT\tAAF\tBETA\tSE\tP"}(NR>1 && $1~/^chr[0-9]+/ && $15>1 && $4>=0.001 && $4<=0.999){print $1"\t"$3"\t"$2"\t"$4"\t"$5"\t"$6"\t"$10}' | bgzip -c > chr1_22.n2maf001.CHIP.tsv.gz &
# zcat  metaGWAS.DNMT3A.TOPMed2019UKB200kMGBB53kBioVU54k.out.gz | awk '(NR==1){print "RSID\tREF\tALT\tAAF\tBETA\tSE\tP"}(NR>1 && $1~/^chr[0-9]+/ && $15>1 && $4>=0.001 && $4<=0.999){print $1"\t"$3"\t"$2"\t"$4"\t"$5"\t"$6"\t"$10}' | bgzip -c > chr1_22.n2maf001.DNMT3A.tsv.gz &
# zcat  metaGWAS.TET2.TOPMed2019UKB200kMGBB53kBioVU54k.out.gz | awk '(NR==1){print "RSID\tREF\tALT\tAAF\tBETA\tSE\tP"}(NR>1 && $1~/^chr[0-9]+/ && $15>1 && $4>=0.001 && $4<=0.999){print $1"\t"$3"\t"$2"\t"$4"\t"$5"\t"$6"\t"$10}' | bgzip -c > chr1_22.n2maf001.TET2.tsv.gz &
# zcat chr1_22.n2maf001.CHIP.tsv.gz | head -1 > sorted.chr1_22.n2maf001.CHIP.tsv && zcat chr1_22.n2maf001.CHIP.tsv.gz | awk 'NR>1' | sort -k1 -V >> sorted.chr1_22.n2maf001.CHIP.tsv && bgzip sorted.chr1_22.n2maf001.CHIP.tsv &
####### 

##### Uncomment to run following code
# echo -e "CHR\tPOS\tREF\tALT\tvarID\tAAF\tBETA\tSE\tP" > ${meta_sum}

# zcat ${output_prefix}.out.gz | awk '(NR>1 && $1~/^chr[0-9]+/ && $15>1 && $4>=0.001 && $4<=0.999){print $1"\t"$4"\t"$5"\t"$6"\t"$10}' | sort -k1 -V | sed 's:\::\t:g' | awk '{print $1"\t"$2"\t"$3"\t"$4"\t"$1":"$2":"$3":"$4"\t"$5"\t"$6"\t"$7"\t"$8}' >> ${meta_sum}

# bgzip -f ${meta_sum} 

# tabix -f -s 1 -b 2 -e 2 ${meta_sum}.gz

###########


######### Clock time #########
echo "Job ended at: $(date)" 

Job_END=$(date +%s)

echo $(( Job_END - Job_START)) | awk '{print "Total run time: " int($1/3600)"H:"int(($1%3600)/60)"M:"int($1%60)"S"}'
######### Clock time ########

