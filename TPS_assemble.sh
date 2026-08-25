#!/bin/bash
#####################################
# Usage:	$READS1=reads1/file/to/path	#
#			$READS2=reads2/file/to/path	#
#			${NAME}=output_file_prefix	#
#			$4=fr|rf|un(null)		#
#####################################
set -Eeo pipefail

if [ "$#" -ne 4 ]; then
	echo "Usage: TPS_assemble.sh <reads1> <reads2> <output prefix> <fr|rf|un>" >&2
	exit 1
fi

# check programs
requires=("cutadapt" "python3" "hisat2" "fastqc" "stringtie" "samtools")
for i in "${requires[@]}"; do
	command -v "$i" &>/dev/null || { echo "$i not found" >&2; exit 1; }
done

# path to reads
READS1=$1
READS2=$2
NAME=$3
gtf=/genome/hg19/gencode.v19.chr_patch_hapl_scaff.annotation.gtf
#gtf=/home/quanyi/app/PLAR/hg19_ensembl.gtf
index=/genome/hg19/HISAT2index/genome_tran
#STAR_idx=/home/quanyi/genome/hg19/STARindex
threads=16

[ -f "$READS1" ] || { echo "FASTQ not found: $READS1" >&2; exit 1; }
[ -f "$READS2" ] || { echo "FASTQ not found: $READS2" >&2; exit 1; }

# deternmine the strand direction
if [ "$4" = 'fr' ];then
strand1=(--rna-strandness FR)
strand2=(--fr)
elif [ "$4" = 'rf' ];then
strand1=(--rna-strandness RF)
strand2=(--rf)
elif [ "$4" = 'un' ];then
strand1=()
strand2=()
else
	echo "Strand must be fr, rf, or un: $4" >&2
	exit 1
fi

mkdir -p logs

# fastqc control
fastqc -f fastq -t "$threads" -o logs "$READS1" "$READS2"

# cutadapt--trim adaptors Trueseq index
# python3 version required for -j
cutadapt -m 30 -j "$threads" -a AGATCGGAAGAGC -A AGATCGGAAGAGC -g GCTCTTCCGATCT -G GCTCTTCCGATCT -o "${NAME}_R1_trimmed.gz" -p "${NAME}_R2_trimmed.gz" "$READS1" "$READS2" > "./logs/${NAME}_cutadapt.log"

# HISAT2--mapping
hisat2 "${strand1[@]}" -p "$threads" --dta -x "$index" -1 "${NAME}_R1_trimmed.gz" -2 "${NAME}_R2_trimmed.gz" -S "${NAME}.sam"

samtools view -b -@ "$threads" "${NAME}.sam" -o "${NAME}.bam"
samtools sort -@ "$threads" -o "${NAME}_srt.bam" "${NAME}.bam"

# STAR--mapping
#STAR --genomeDir /home/quanyi/genome/hg19/STARindex --runThreadN $threads $strand3 --outFilterIntronMotifs RemoveNoncanonical --outSAMtype BAM SortedByCoordinate --outFileNamePrefix ./ --readFilesIn ${NAME}_R1_trimmed.gz ${NAME}_R2_trimmed.gz --readFilesCommand gunzip -c

#stringtie for transcripts assembly
stringtie -G "$gtf" -l "$NAME" -o "${NAME}.gtf" "${strand2[@]}" "${NAME}_srt.bam"
#Aligned.sortedByCoord.out.bam #-B

#clean
rm -- "${NAME}.bam" "${NAME}.sam"
mv -- "${NAME}_srt.bam" "${NAME}.bam"

################ END ################
#          Created by Aone          #
#     quanyi.zhao@stanford.edu      #
################ END ################
