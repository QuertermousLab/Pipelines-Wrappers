#!/bin/bash
#####################################
# Usage: cisVar.sh <bam> <read depth> <individual file>
#####################################
set -Eeo pipefail

if [ "$#" -ne 3 ]; then
	echo "Usage: cisVar.sh <bam> <read depth> <individual file>" >&2
	exit 1
fi

#Check
command -v cisVar &>/dev/null || { echo "cisVar not found! Install: sudo pip3 install cisVar"; exit 1; }
command -v samtools &>/dev/null || { echo "samtools not found!"; exit 1; }
command -v plot_fun.R &>/dev/null || { echo "plot_fun.R not found!"; exit 1; }

#Setup
BAM=$1
DEP=$2
IND=$3
case "$DEP" in
	''|*[!0-9]*|0) echo "Read depth must be a positive integer: $DEP" >&2; exit 1 ;;
esac
[ -f "$BAM" ] || { echo "BAM not found: $BAM" >&2; exit 1; }
[ -f "$IND" ] || { echo "Individual file not found: $IND" >&2; exit 1; }
NUM=$(wc -l < "$IND")
vcf=/home/quanyi/data/genotypes/72vcf_snp_only/chr*_snps_only.vcf.gz
hg19=/home/quanyi/genome/hg19/GRCh37.p13.genome.fa
prefix=$(basename "$BAM" .bam)

#Main
cisVar prep -F "$prefix" -r "$DEP" -i "$IND" --chrom-format chr $vcf

cisVar mpileup -F "$prefix" -r "$DEP" -f "$hg19" -B "$BAM"

cisVar post -F "$prefix" -r "$DEP"

cisVar geno -F "$prefix" -r "$DEP" -i "$IND"

cisVar qtls -F "$prefix" -r "$DEP" -n "$NUM"

cisVar tidy -F "$prefix" -r "$DEP" -b "${prefix}.locations.bed.gz"

#Plot pre-post QTLs 
#Need gplots package
plot_fun.R "${prefix}.${DEP}.total.txt"

#Clean
rm -f -- "${prefix}.genotypes.txt.gz."*.gz.parse.log
################ END ################
#          Created by Aone          #
#     quanyi.zhao@stanford.edu      #
################ END ################
