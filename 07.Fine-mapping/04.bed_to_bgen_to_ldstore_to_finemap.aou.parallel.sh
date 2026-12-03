#!/bin/bash

# bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv CH_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output 1>>/home/jupyter/result/log_file.CH_MultiANC.txt 2>>/home/jupyter/result/err_file.CH_MultiANC.txt &

# DNMT3A
# bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasDNMT3A.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv DNMT3A_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasDNMT3A.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output 1>>/home/jupyter/result/log_file.DNMT3A_MultiANC.txt 2>>/home/jupyter/result/err_file.DNMT3A_MultiANC.txt &

# TET2
# bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasTET2.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv TET2_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasTET2.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output 1>>/home/jupyter/result/log_file.TET2_MultiANC.txt 2>>/home/jupyter/result/err_file.TET2_MultiANC.txt &

## ASXL1
# bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasASXL1.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv ASXL1_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasASXL1.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output 1>>/home/jupyter/result/log_file.ASXL1_MultiANC.txt 2>>/home/jupyter/result/err_file.ASXL1_MultiANC.txt &

## while read trait; do bash /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.run.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/meta-gwas-of-clonal-hematopoiesis/07.Fine-mapping/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.has${trait}.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv ${trait}_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.has${trait}.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99_hetP5e3_nStudy5 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output 1>>/home/jupyter/result/log_file.${trait}_MultiANC.txt 2>>/home/jupyter/result/err_file.${trait}_MultiANC.txt; done < <(echo -e "CHvaf10\nDDR\nSF")

### 
set -euo pipefail

PLINK2="/opt/workbench-tools/binaries/bin/plink2"

BGENix="/opt/workbench-tools/binaries/bin/bgenix"

LDstore2="/home/jupyter/ldstore_v2.0_x86_64/ldstore_v2.0_x86_64"

FINEMAP="/home/jupyter/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64"

# Fixed sample size of the AoU 50k LD reference panel (used for LDSTORE2 bcor/bdose).
# The per-locus GWAS max sample size (last column of LOCI) is used for FINEMAP instead.
LDSTORE_N_SAMPLES=50003

##
# Usage (plain VM, no job scheduler — loops over every locus in LOCI itself;
# parallel_jobs/threads_per_job are sized automatically from this VM's CPU/RAM):
#   04.bed_to_bgen_to_ldstore_to_finemap.aou.sh LOCI trait BFILE_DIR inputDir bgenOUTDIR gwas_suffix ldstore_outdir finemap_outdir_root

# bash /home/jupyter/04.bed_to_bgen_to_ldstore_to_finemap.aou.parallel.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/finemap_loci_500kb.lead_snp_p5e8_eaf0.01.GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.max_n.tsv CH_MultiANC /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/cojo/LD_REF/ld_ref_chr1_22 /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/multi_gwama_summary /home/jupyter/tmpBgenDir GWAMA.chr1_22.hasCH.MultiANC.ukbb200k_ukb250k_AoU250k_TOPMed72k_MGBB53k.0.01_0.99 /home/jupyter/ldstore_outdir /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/output

#
# LOCI columns used (1-4, 8): CHR START END LEAD ... GWAS_N (max sample size across overlapping lead SNPs)
##
LOCI=${1} # locus file, e.g. finemap_loci_500kb.*.max_n.tsv

trait=${2}   # e.g. CHIP_multianc UKB, AoU, MGBB

BFILE_DIR=${3} # dir containing the AoU 50k LD reference plink bed/bim/fam, one set per chromosome
               # files are named LD_REF_50kAoU.${CHR}.AFR_5043.AMR_3303.EAS_926.EUR_39704.MID_52.SAS_975

inputDir=${4} # /medpop/esp2/mesbah/projects/Meta_GWAS/MetaGWAS_N900k/Finemap/MMU/input/aou

bgenOUTDIR=${5}

gwas_suffix=${6} # hasCH.chr1_22.MultiANC

ldstore_outdir=${7}

finemap_outdir_root=${8}

mkdir -p ${finemap_outdir_root}/${trait} ${bgenOUTDIR} ${ldstore_outdir}

finemap_outdir=${finemap_outdir_root}/${trait}

#############################################
# Auto-size parallel_jobs / threads_per_job from this VM's actual CPU/RAM.
# LDSTORE2/FINEMAP are compute-bound (LD + SSS causal search), so parallelism
# is capped at physical cores, not hyperthreaded vCPUs, to avoid contention;
# any spare vCPUs per physical core are instead given to threads_per_job.
# Memory per job defaults to 4GB (override with MEM_PER_JOB_MB) — generous
# for these ~500kb/50k-sample loci — and also caps how many jobs can run at once.
#############################################
total_mem_mb=$(free -m | awk '/^Mem:/{print $2}')

total_cpus=$(nproc)

physical_cores=$(lscpu | awk -F: '/^Core\(s\) per socket/{cps=$2} /^Socket\(s\)/{s=$2} END{print cps*s}')

mem_per_job_mb=${MEM_PER_JOB_MB:-4000}

available_mem_mb=$(( total_mem_mb - 4000 )) # 4GB headroom for OS/Jupyter

mem_limited_jobs=$(( available_mem_mb / mem_per_job_mb ))
(( mem_limited_jobs < 1 )) && mem_limited_jobs=1

parallel_jobs=${physical_cores}
(( mem_limited_jobs < parallel_jobs )) && parallel_jobs=${mem_limited_jobs}
(( parallel_jobs < 1 )) && parallel_jobs=1

threads_per_job=$(( total_cpus / parallel_jobs ))
(( threads_per_job < 1 )) && threads_per_job=1

plink2_mem_mb=$(( available_mem_mb / parallel_jobs ))

echo "Detected ${total_cpus} logical CPUs (${physical_cores} physical cores), ${total_mem_mb}MB RAM."
echo "Auto-sized: ${parallel_jobs} parallel jobs x ${threads_per_job} threads/job, ${plink2_mem_mb}MB/job (mem_per_job budget ${mem_per_job_mb}MB)."

run_locus() {
    local CHR=${1} START=${2} END=${3} LEAD=${4} GWAS_N=${5}

    local LOCUS=${LEAD}_${CHR}_${START}_${END}

    local BFILE=${BFILE_DIR}/LD_REF_50kAoU.${CHR}.AFR_5043.AMR_3303.EAS_926.EUR_39704.MID_52.SAS_975

    local RSID_file=${inputDir}/rsid.${CHR}_${START}_${END}_${LEAD}.${gwas_suffix}.z.txt

    local gwas_Z=${inputDir}/${CHR}_${START}_${END}_${LEAD}.${gwas_suffix}.z

    local qcd_bgen_prefix=${bgenOUTDIR}/${CHR}_${START}_${END}.${LEAD}.${gwas_suffix}.AoU_N${LDSTORE_N_SAMPLES}

    local qcd_bgen=${qcd_bgen_prefix}.bgen

    echo -e "Running locus: ${LOCUS}"

    #############################################
    # STEP 1: Extract region + variants directly from the plink bed LD reference
    # in AoU: cojo_LD files, DO NOT USE "ref-first"
    #############################################
    ${PLINK2} \
        --bfile ${BFILE} \
        --extract ${RSID_file} \
        --export bgen-1.2 \
        --make-just-pvar \
        --threads ${threads_per_job} \
        --memory ${plink2_mem_mb} \
        --out ${qcd_bgen_prefix}

    ## Index bgen file
    ${BGENix} -g ${qcd_bgen} -clobber -index

    #############################################
    # STEP 1.5: Restrict the GWAS z file to variants plink2 actually kept
    # in the pvar (--extract can drop rsids absent from / mismatched in the
    # LD reference), so ldstore/finemap never see a variant missing from bcor.
    #############################################
    local pvar=${qcd_bgen_prefix}.pvar

    local matched_gwas_Z=${ldstore_outdir}/$(basename ${gwas_Z} ".z").matched.z

    # awk 'NR==FNR{if(FNR>1) keep[$3]=1; next} FNR==1{print; next} ($1 in keep)' \
      #  ${pvar} ${gwas_Z} > ${matched_gwas_Z}

    awk 'NR==FNR{if(FNR>1) keep[$3]=1; next} FNR==1{print; next} ($1 in keep)' \
        ${pvar} ${gwas_Z} | { read -r header; printf '%s\n' "$header"; sort -V -k1,1; } > ${matched_gwas_Z}
    

    #############################################
    # STEP 2: LDSTORE2 (recommended)
    #############################################
    # ldstore z file
    # rsid chromosome position allele1 allele2
    local bgen=${qcd_bgen}

    local bgi=${qcd_bgen}.bgi

    local ldstore_Z=${ldstore_outdir}/ldstoreZ.$(basename ${gwas_Z})

    local ldstore_master=${ldstore_outdir}/ldstore.$(basename ${gwas_Z} ".z").master

    local ldstore_bdose=${ldstore_outdir}/ldstore.$(basename ${gwas_Z} ".z").bdose

    local ldstore_bcor=${ldstore_outdir}/ldstore.$(basename ${gwas_Z} ".z").bcor

    cut -d ' ' -f1-5 ${matched_gwas_Z} > ${ldstore_Z}

    ## Master file LDstore
    cat > ${ldstore_master} << EOF
z;bgen;bgi;bcor;bdose;n_samples
${ldstore_Z};${bgen};${bgi};${ldstore_bcor};${ldstore_bdose};${LDSTORE_N_SAMPLES}
EOF
    ## Run ldstore
    ${LDstore2} \
        --in-files ${ldstore_master} \
        --write-bdose \
        --write-bcor \
        --n-threads ${threads_per_job}

    #############################################
    # STEP 3: Create FINEMAP master file (uses per-locus GWAS max N, not the LD panel N)
    #############################################
    local finemap_master=${finemap_outdir}/finemap.$(basename ${gwas_Z} ".z").master

    local finemap_snp=${finemap_outdir}/finemap.$(basename ${gwas_Z} ".z").snp

    local finemap_log=${finemap_outdir}/finemap.$(basename ${gwas_Z} ".z").log

    local finemap_config=${finemap_outdir}/finemap.$(basename ${gwas_Z} ".z").config

    local finemap_cred=${finemap_outdir}/finemap.$(basename ${gwas_Z} ".z").cred

    cat > ${finemap_master} <<EOF
z;bcor;snp;config;cred;log;n_samples
${matched_gwas_Z};${ldstore_bcor};${finemap_snp};${finemap_config};${finemap_cred};${finemap_log};${GWAS_N}
EOF

    #############################################
    # STEP 4: Run FINEMAP
    #############################################
    # --force-n-samples: bcor was computed on the LDSTORE_N_SAMPLES-sample LD panel,
    # which differs from the GWAS_N specified above, so skip FINEMAP's n_samples check.
    ${FINEMAP} \
        --sss \
        --in-files ${finemap_master} \
        --n-threads ${threads_per_job} \
        --n-causal-snps 10 \
        --corr-config 0.95 \
        --force-n-samples \
        --log \
        --dataset 1

    ##### Rename finemap files
    
    # remove intermediate bgen/LD files
    rm -f ${ldstore_Z} ${bgen} ${bgi} ${ldstore_bcor} ${ldstore_bdose}
    # rm -f ${qcd_bgen_prefix}.pvar ${qcd_bgen_prefix}.sample ${qcd_bgen_prefix}.log
    rm ${matched_gwas_Z} ${finemap_master} ${ldstore_master}
    #####

    echo -e "Finished locus: ${LOCUS}"
}

######
# Plain VM run: no job scheduler task array, so every locus in LOCI is processed
# here, up to ${parallel_jobs} loci at a time in the background.
######
export -f run_locus
export PLINK2 BGENix LDstore2 FINEMAP LDSTORE_N_SAMPLES BFILE_DIR inputDir gwas_suffix \
    bgenOUTDIR ldstore_outdir finemap_outdir threads_per_job plink2_mem_mb

while read -r CHR START END LEAD GWAS_N; do
    while (( $(jobs -r -p | wc -l) >= parallel_jobs )); do
        wait -n || true
    done
    run_locus "${CHR}" "${START}" "${END}" "${LEAD}" "${GWAS_N}" &
done < <(cut -f1-4,8 ${LOCI})

wait
