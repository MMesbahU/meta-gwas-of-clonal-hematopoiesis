### June 2026

# Plan: 
# 1. random-effect for fixed-effect signal
# 2. leave out analysis: w/o biobu
# 3. compare Heterogeneity P  

mkdir -p /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/{input,output}

# copy GWAMA input files
##
mcpadir="/broad/hptmp/mesbah/dataset/ch_gwas/mcps"
outDir="/broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input"
while read trait sample_N; do echo -e "SNPID\tREF\tALT\tAAF\tBETA\tSE\tP\tN" > ${outDir}/gwama.MCPS.has${trait}.N${sample_N}.tsv; zcat ${mcpadir}/${trait}.*.tsv.gz | awk -v samples_N=${sample_N} 'NR>1{print "chr"$1":"$2":"$4":"$3"\t"$4"\t"$3"\t"$7"\t"$5"\t"$6"\t"10^-$8"\t"samples_N}' | sort -V -k1 >> ${outDir}/gwama.MCPS.has${trait}.N${sample_N}.tsv; done < <(echo -e "CH\t136401\nDNMT3A\t134241\nTET2\t133441\nASXL1\t132546\nTP53\t132274\nPPM1D\t132389\nSF3B1_SRSF2\t132327\nSF3B1\t132249\nSRSF2\t132230") &
	# AoU
while read files; do zcat ${files} > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.$(basename ${files} ".gz"); done < <(ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/gwas/aou/MultiANC/chr1_22.MultiANC.AoU_v71.has{CH,CHvaf10,DNMT3A,TET2,ASXL1,SF,DDR}.regenie.tsv.gz | awk '{print $NF}') &

	# UKB gwas summary 200k + 250k combined
	# 
# while read files; do zcat ${files} > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.$(basename ${files} ".gz"); done < <(ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/gwas/ukbb/MultiANC/chr1_22.MultiANC.ukb*.has{CH,CHvaf10,DNMT3A,TET2,ASXL1,DDR,SF}.regenie.tsv.gz | awk '{print $NF}') &	
while read ukb_file; do zcat ${ukb_file} | awk 'BEGIN {print "SNPID\tREF\tALT\tAAF\tBETA\tSE\tP\tN\tHet_Q\tDirection"} (NR > 1 && $15 == 2) {print $1 "\t" $3 "\t" $2 "\t" $4 "\t" $5 "\t" $6 "\t" $10 "\t" $16 "\t" $13 "\t" $17}' > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.$(basename ${ukb_file} ".out.gz").tsv; done < <(ls /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/META_GWAS2026/out_gwama_N900k/GWAMA_files/GWAMA.chr1_22.has{CH,CHvaf10,DNMT3A,TET2,ASXL1,SF,DDR}.MultiANC.ukbb450k.ukb200k_N193342.ukb250k_N243350.out.gz | awk '{print $NF}') &

	# TOPMed: effect estimates are for "WGS REF allele"
while read topmed; do zcat ${topmed} > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.$(basename ${topmed} ".gz"); done < <( ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/topmed_v10/gwas/GWAMA.MultiANC.TOPMed74k.chr1_22.has{CH,CHvaf10,DNMT3A,TET2,ASXL1,DDR,SF}.regenie.tsv.gz | awk '{print $NF}') &

	# BioVU
while read biovu; do zcat ${biovu} | awk -v OFS='\t' '{print $3,$4,$5,$7,$10,$11,$13,$9,$8}' > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.$(basename ${biovu} ".gz"); done < <(ls /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/BioVU/BioVU.saige_has*_results_merged_subset.tsv.gz | awk '{print $NF}' ) &

	# MGBB
while read mgbb; do zcat ${mgbb} > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MGB53k.$(basename ${mgbb} ".gz"); done < <(ls /broad/hptmp/mesbah/dataset/mesbah_medpop_esp/GWAS_CHIP/MGBB53k/MultiANC/has*.chr1_22.MultiANC.regenie.tsv.gz | awk '{print $NF}' ) &


####### GWAMA input file list
# echo does not expand *
while read trait; do printf '%s\n' /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.chr1_22.has${trait}.MultiANC.ukbb450k.ukb200k_N193342.ukb250k_N243350.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.chr1_22.MultiANC.AoU_v71.has${trait}.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.MultiANC.TOPMed74k.chr1_22.has${trait}.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MGB53k.has${trait}.chr1_22.MultiANC.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.BioVU.saige_has${trait}_results_merged_subset.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MCPS.has${trait}.N*.tsv > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/${trait}.ukb_aou_topmed_mgbb_biovu_mcps.file_list.tsv; done < <(echo -e "CH\nDNMT3A\nTET2")

#
while read trait; do printf '%s\n' /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.chr1_22.has${trait}.MultiANC.ukbb450k.ukb200k_N193342.ukb250k_N243350.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.chr1_22.MultiANC.AoU_v71.has${trait}.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.MultiANC.TOPMed74k.chr1_22.has${trait}.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MGB53k.has${trait}.chr1_22.MultiANC.regenie.tsv /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MCPS.has${trait}.N*.tsv > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/${trait}.ukb_aou_topmed_mgbb_mcps.file_list.tsv; done < <(echo -e "CH\nDNMT3A\nTET2\nASXL1")

##
while read trait; do echo -e "/broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.chr1_22.has${trait}.MultiANC.ukbb450k.ukb200k_N193342.ukb250k_N243350.tsv\n/broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.chr1_22.MultiANC.AoU_v71.has${trait}.regenie.tsv\n/broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.GWAMA.MultiANC.TOPMed74k.chr1_22.has${trait}.regenie.tsv\n/broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/gwama.MGB53k.has${trait}.chr1_22.MultiANC.regenie.tsv" > /broad/hptmp/mesbah/dataset/ch_gwas/GWAMA/revision01/input/${trait}.ukb_aou_topmed_mgbb.file_list.tsv; done < <(echo -e "CH\nCHvaf10\nDNMT3A\nTET2\nASXL1\nSF\nDDR")

# Run fixed-effect meta

# Run Random effect meta


# Run w/o Bioview

# Run w/o Biovu + MCPS

# Compare significant loci and Heterogenety


