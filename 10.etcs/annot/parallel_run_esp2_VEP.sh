#!/bin/bash
## bash /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/parallel_run_esp2_VEP.sh 1>>para.log.txt 2>>para.err.txt &
for chr in {1..22}; do
    bash /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/run_esp2_VEP.sh \
            /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/TOPMed_N72883.freeze.12c.chr${chr}.exome_region.variant_only.vcf.gz \
	    /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr${chr}.exome_region.variant_only.tsv.gz &

     # Wait after every 4 jobs
    #if (( $(jobs -rp | wc -l) >= 4 )); then
     #   wait -n
    #fi
    # older HPC
    if (( chr % 4 == 0 )); then
        wait
    fi

done

wait

