#!/bin/bash
#####################################
# Usage: rRNA_dep.sh <reads1> <reads2> <prefix of output>
#####################################
set -Eeo pipefail

if [ "$#" -ne 3 ]; then
	echo "Usage: rRNA_dep.sh <reads1> <reads2> <prefix of output>" >&2
	exit 1
fi

#rRNA genes BWA index generation
hisat2_rRNA_idx(){
	local wd
	wd=$(pwd)
	cd "$hisat2_index_dir"
	grep rRNA "$gtf" > rRNA.gtf
	gtf_to_fasta rRNA.gtf "$genome" rRNA.fa
	hisat2-build -p "$threads" rRNA.fa rRNA
	cd "$wd"
}

bwa_rRNA_idx(){
	local wd
	wd=$(pwd)
	cd "$bwa_index_dir"
	grep rRNA "$gtf" > rRNA.gtf
	gtf_to_fasta rRNA.gtf "$genome" rRNA.fa
	bwa index -p rRNA rRNA.fa
	cd "$wd"
}

# set up
threads=24
genome=/genome/hg19/GRCh37.p13.genome.fa
gtf=/genome/hg19/gencode.v19.chr_patch_hapl_scaff.annotation.gtf
bwa_index_dir=/genome/hg19/BWAindex
hisat2_index_dir=/genome/hg19/HISAT2index
rRNA_idx="$bwa_index_dir/rRNA"

for program in bwa samtools; do
	command -v "$program" &>/dev/null || { echo "$program not found" >&2; exit 1; }
done
[ -f "$1" ] || { echo "FASTQ not found: $1" >&2; exit 1; }
[ -f "$2" ] || { echo "FASTQ not found: $2" >&2; exit 1; }

if [ ! -f "${rRNA_idx}.bwt" ]
then
	command -v gtf_to_fasta &>/dev/null || { echo "gtf_to_fasta not found" >&2; exit 1; }
	bwa_rRNA_idx
fi

# mapping to rRNA index
bwa mem -t "$threads" "$rRNA_idx" "$1" "$2" |
	samtools view -b -@ "$threads" -o "${3}_rRNA.bam"

samtools sort -@ "$threads" -o "${3}_rRNA_srt.bam" "${3}_rRNA.bam"

# count contamination
echo "$3 rRNA contamination(mapped):" > "${3}_rRNA.log"
samtools flagstat -@ "$threads" "${3}_rRNA_srt.bam" >> "${3}_rRNA.log"

# get unmapped
samtools view -@ "$threads" -b -f 12 -F 256 -o "${3}_unmapped.bam" "${3}_rRNA_srt.bam"
samtools sort -n -@ "$threads" -o "${3}_unmapped_namesort.bam" "${3}_unmapped.bam"

# get unmapped fastq
samtools fastq -c 6 -@ "$threads" -n \
	-1 "${3}_dep_R1_fq.gz" -2 "${3}_dep_R2_fq.gz" \
	-0 /dev/null -s /dev/null "${3}_unmapped_namesort.bam"

# clean
rm -- "${3}_rRNA.bam" "${3}_rRNA_srt.bam" \
	"${3}_unmapped.bam" "${3}_unmapped_namesort.bam"

################ END ################
#          Created by Aone          #
#     quanyi.zhao@stanford.edu      #
################ END ################
