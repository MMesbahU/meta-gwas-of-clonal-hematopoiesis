#!/bin/bash
# bash /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/run_esp2_VEP.sh /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/TOPMed_N72883.freeze.12c.chr19.chr19_55733284_58597099.exome_region.variant_only.vcf.gz /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr19.chr19_55733284_58597099.exome_region.variant_only.tsv.gz 1>>/broad/hptmp/mesbah/RefSeq/topmed_12/vcf/chr19.log.vep.txt 2>>/broad/hptmp/mesbah/RefSeq/topmed_12/vcf/chr19.err.vcf.txt &

# bash /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/run_esp2_VEP.sh /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/TOPMed_N72883.freeze.12c.chr17.chr17_81558839_83230042.exome_region.variant_only.vcf.gz /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr17.chr17_81558839_83230050.exome_region.variant_only.tsv.gz >> /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/chr17.log.vep.txt 2>> /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/chr17.err.vcf.txt & 

## run in bash
# bash /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/run_esp2_VEP.sh /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/TOPMed_N72883.freeze.12c.chr1_22.exome_region.variant_only.vcf.gz /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr1_22.exome_region.variant_only.tsv.gz 1>>/broad/hptmp/mesbah/RefSeq/topmed_12/vcf/log.vep.txt 2>>/broad/hptmp/mesbah/RefSeq/topmed_12/vcf/err.vcf.txt &


## didnot work
## qsub -wd /broad/hptmp/mesbah/RefSeq/topmed_12/tmpdir -R y -l h_vmem=20G -l h_rt=20:00:00 -pe smp 1 -binding linear:1 -N vep_4_topmed /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/run_esp2_VEP.sh /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/TOPMed_N72883.freeze.12c.chr1_22.variant_only.vcf /broad/hptmp/mesbah/RefSeq/topmed_12/vcf/vep_loftee.TOPMed_N72883.freeze.12c.chr1_22.variant_only.vcf.gz 

source /broad/software/scripts/useuse

use .perl-5.28.0

veppath=/medpop/esp2/projects/software/vep105/ensembl-vep-release-105

export PERL5LIB=$veppath/cpanm/lib/perl5:$veppath/loftee

#tabix should match with vep version
PATH=$veppath/htslib:$PATH

#loftee resource
loftee_resource=/medpop/esp2/projects/software/loftee_resource
gerp=$loftee_resource/gerp_conservation_scores.homo_sapiens.GRCh38.bw
anc=$loftee_resource/human_ancestor.fa.gz

invcf=${1}
outfile=${2}

perl $veppath/vep \
	-i $invcf  \
	-o $outfile \
	--assembly GRCh38 \
	--tab \
	--compress_output gzip \
	--force_overwrite \
	--offline \
	--pick \
	--dir_cache $veppath/cache \
	--dir_plugins $veppath/plugins \
	--plugin LoF,loftee_path:$veppath/loftee,gerp_bigwig:$gerp,human_ancestor_fa:$anc


