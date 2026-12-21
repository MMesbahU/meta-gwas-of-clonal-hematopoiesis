#!/bin/bash

# mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/{multi,EUR,AFR,AMR}_gwama_summary

## August 2025
## Filter variants by q_p-value>5e-3   n_studies==5
### $13>5e-4 && $15==5
# while read files; do while read CHR START END LEAD; do qsub -wd /broad/hptmp/mesbah/RefSeq/tmpdir -R y -l h_vmem=20G -l h_rt=02:00:00 -pe smp 1 -binding linear:1 -N prep_gwasZ.gwama /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/02.prep_gwasZ_file.GWAMA_Summary.v2.sh /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/out/$(basename ${files} ".tsv" | sed 's:finemap_loci_500kb.lead_snp_p5e8_eaf0.01.::g').out.gz /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/multi_gwama_summary $CHR $START $END $LEAD 0.01 0.99 5e-3 5; done < <(cut -f1-4 ${files} ); done </medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/multi.ukb_aou_topmed_mgbb.list

#
# 1. c == chr : Variant is on the desired chromosome
# 2. p >= start : Position is at or after the region start
# 3. p <= end : Position is at or before the region end
# do not filter by P# 4. P < 0.5 :  P-value is less than 0.5
# 5. MAF >= eaf_min : MAF is above the minimum allowed frequency
# 6. MAF <= eaf_max:         MAF is below the maximum allowed frequency


## ## ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.has* | grep -vE 'BioVU54k|MCPS136k' | grep -iE 'eur' | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/eur.ukb_aou_topmed_mgbb.list
# ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.has* | grep -vE 'BioVU54k|MCPS136k' | grep -iE 'afr' | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/afr.ukb_aou_topmed_mgbb.list
# ls /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.has* | grep -vE 'BioVU54k|MCPS136k' | grep -iE 'amr' | awk '{print $NF}' > /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/amr.ukb_aou_topmed_mgbb.list


# # mkdir -p /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/gwama_summary;
## running code
# while read files; do while read CHR START END LEAD; do qsub -wd /broad/hptmp/mesbah/RefSeq/tmpdir -R y -l h_vmem=20G -l h_rt=02:00:00 -pe smp 1 -binding linear:1 -N prep_gwasZ.gwama /medpop/esp2/mesbah/tools/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/02.prep_gwasZ_file.GWAMA_Summary.v2.sh /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/GWAMA/out/$(basename ${files} ".tsv" | sed 's:finemap_loci_500kb.lead_snp_p5e8_eaf0.01.::g').out.gz /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/gwama_summary $CHR $START $END $LEAD 0.01 0.99 5e-3 5; done < <(cut -f1-4 ${files} ); done </medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/multi.ukb_aou_topmed_mgbb.list


#############
# GWAS input is the same GWAMA summary file used by 01.get_lead_var.n_define_finemap_loci.sh
# rs_number	reference_allele	other_allele	eaf	beta	se	beta_95L	beta_95U	z	p-value	_-log10_p-value	q_statistic	q_p-value	i2	n_studies	n_samples	effects
# chr1:10612:A:C	C	A	0.000051	1.574385	0.756204	0.092224	3.056545	2.081957	0.037366	1.427523	0.523133	0.469508	0.000000	2	435506	++

# Z file The dataset.z file is a space-delimited text file and contains the GWAS summary statistics one SNP per line. It contains the mandatory column names in the following order.
# rsid column contains the SNP identifiers. The identifier can be a rsID number or a combination of chromosome name and genomic position (e.g. XXX:yyy)
# chromosome column contains the chromosome names. The chromosome names can be chosen freely with precomputed SNP correlations (e.g. 'X', '0X' or 'chrX')
# position column contains the base pair positions
# allele1 column contains the "first" allele of the SNPs. In SNPTEST this corresponds to 'allele_A', whereas BOLT-LMM uses 'ALLELE1'
# allele2 column contains the "second" allele of the SNPs. In SNPTEST this corresponds to 'allele_B', whereas BOLT-LMM uses 'ALLELE0'
# maf column contains the minor allele frequencies
# beta column contains the estimated effect sizes as given by GWAS software
# se column contains the standard errors of effect sizes as given by GWAS software
# flip optional column - see below
###############
GWAS=$1
OUTDir=$2
CHR=$3
START=$4
END=$5
LEAD=$6
EAF_min=${7}
EAF_max=${8}
het_p=${9} #5e-3
n_studies=${10} # 5

OUT=${OUTDir}/${CHR}_${START}_${END}_${LEAD}.$(basename ${GWAS} ".out.gz").${EAF_min}_${EAF_max}_hetP5e3_nStudy${n_studies}.z
# rsid chromosome position allele1 allele2 maf beta se

# Intermediate file: every original GWAMA column, values exactly as input
# (no chr-prefix stripped, no allele/MAF flip), for the same chr/pos/het_p/
# n_studies/MAF-filtered variant set as ${OUT}.
ORIG_OUT=${OUTDir}/${CHR}_${START}_${END}_${LEAD}.$(basename ${GWAS} ".out.gz").${EAF_min}_${EAF_max}_hetP5e3_nStudy${n_studies}.orig.tsv

zcat ${GWAS} | awk -v chr=$CHR -v start=$START -v end=$END -v eaf_min=$EAF_min -v eaf_max=$EAF_max -v het_p=${het_p} -v n_studies=${n_studies} -v orig_out=${ORIG_OUT} '
BEGIN{
    OFS=" "
    print "rsid","chromosome","position","allele1","allele2","maf","beta","se"
    maxN=0
}

NR==1{
    for(i=1;i<=NF;i++){
        if($i=="rs_number") id=i
        if($i=="reference_allele") ea=i
        if($i=="other_allele") oa=i
        if($i=="eaf") maf=i
        if($i=="beta") b=i
        if($i=="se") se=i
        if($i=="p-value") pval=i
	if($i=="q_p-value") hetp=i
	if($i=="n_studies") nstudies=i
        if($i=="n_samples") ns=i
    }
    print $0 > orig_out
}

NR>1 {

    split($id,a,":")
    c=a[1]
    p=a[2]
    P=$pval+0
    MAF=$maf+0

    # NOTE (fix): must dereference the column-index variables with $ to read
    # the actual field values (heterogeneity p-value, study count) -- the
    # original compared the raw column indices against the thresholds, which
    # are always true since indices are just small positive integers, so the
    # het_p / n_studies filters never actually excluded anything.
    if(c==chr && p>=start && p<=end && $hetp>=het_p && $nstudies>=n_studies && MAF>=eaf_min && MAF<=eaf_max){

        print $id,c,p,$ea,$oa,$maf,$b,$se

        print $0 > orig_out

        # track max N in locus
        if(ns!=""){
            n=$ns+0
            if(n > maxN)
                maxN = n
        }
    }
}

END{
    print "## MAX_N_LOCI:", chr, start, end, maxN > "/dev/stderr"
}
' | awk 'BEGIN{OFS=" "} NR==1{print; next} {sub(/^chr/,"", $2); $6=($6>0.5)?1-$6:$6; print }' > ${OUT}

##

# SNP list
awk 'NR>1{print $1}' ${OUT} > $(dirname ${OUT})/rsid.$(basename ${OUT}).txt
