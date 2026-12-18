#!/bin/bash
set -Eeo pipefail

#### DEFAULT CONFIGURATION ####
# default TruSeq adapters
aA='AGATCGGAAGAGC'
gG='GCTCTTCCGATCT'
# default 1 core to run
threads=1
# STAR index
STAR_idx_hg='/nfs/baldar/quanyiz/genome/hg38/STARindex'
STAR_idx_mm='/nfs/baldar/quanyiz/genome/mm10/STARindex'
# GTF ref
gtf_hg='/nfs/baldar/quanyiz/genome/hg38/gencode.v44.chr_patch_hapl_scaff.annotation.gtf'
gtf_mm='/nfs/baldar/quanyiz/genome/mm10/gencode.vM25.chr_patch_hapl_scaff.annotation.gtf'

# help message
help(){
	cat <<-EOF
  Usage: RNAseq.sh <options> -m meta.txt </PATH/to/fastq/>

  ### INPUT: Paired-end fastq files with _R1/2.fastq.gz or _1/2.fq.gz suffix, and a text file with meta information  ###
  This script will QC fastq files and align reads to the reference genome and transcriptome with STAR, depending on the species  passed by -s or the index and GTF passed by -i and -g, featureCounts and DESeq2 will be used for reads counting and differentially expressed genes test,
  All results will be store in current (./) directory.
  ### indice and GTF have to be the same assembly version ###
  ### python3/cutadapt/fastqc/STAR>=2.7.4a/R/featureCounts/DEseq2 required ###

  Options:
    -m [str] /PATH/to/meta.txt
    -s [str] species <hg|mm> hg=hg38, mm=mm10
    -i [str] Custom STAR index PATH
    -g [str] Custom Reference GTF transcripts PATH
    -t [int] Threads (1 default)
    -c [str] /PATH/to/comparisons.txt: DESeq2 comparisons, one per line, "<group A><TAB><group B>"
             (log2 fold change of A over B); default: every pair of groups
    -p prepare meta.txt
    -n Nextera adapters (Truseq default)
    -h Print this help message

  NOTE:
    1) ### Put fastq files and give the their parent directory (NOT fastq files themselves, script will scan the directory) to the script ###
    2) Sample names in meta.txt must be shown without _R1/2.fastq.gz or _1/2.fq.gz suffix, The order of samples has to the same as in command "ls -1" for the script to work,
    You may use this script to prepare the meta.txt:
      RNAseq.sh -p </PATH/to/fastq/directory/>
    Then edit meta.txt generated in current directory to add group/condition in the 2nd column,
    Provide this text to the script by <-m meta.txt>.
EOF
	exit "${1:-0}"
}

# Populate read1_files, read2_files and sample_prefixes from the four filename
# suffixes documented by this wrapper. Checking mates explicitly avoids pairing
# unrelated files merely because they are adjacent in glob order.
discover_fastq_pairs(){
	local fastq_dir=$1 read1 read2 filename prefix expected_read1
	local -a candidates mate_candidates
	local -A seen_prefixes
	read1_files=()
	read2_files=()
	sample_prefixes=()
	shopt -s nullglob
	candidates=(
		"$fastq_dir"/*_R1.fastq.gz "$fastq_dir"/*_R1.fq.gz
		"$fastq_dir"/*_1.fastq.gz "$fastq_dir"/*_1.fq.gz
	)
	shopt -u nullglob
	for read1 in "${candidates[@]}"; do
		filename=${read1##*/}
		case "$filename" in
			*_R1.fastq.gz) prefix=${filename%_R1.fastq.gz}; read2=${read1%_R1.fastq.gz}_R2.fastq.gz ;;
			*_R1.fq.gz)    prefix=${filename%_R1.fq.gz};    read2=${read1%_R1.fq.gz}_R2.fq.gz ;;
			*_1.fastq.gz)  prefix=${filename%_1.fastq.gz};  read2=${read1%_1.fastq.gz}_2.fastq.gz ;;
			*_1.fq.gz)     prefix=${filename%_1.fq.gz};     read2=${read1%_1.fq.gz}_2.fq.gz ;;
		esac
		[ -n "$prefix" ] || { echo "FASTQ filename has an empty sample prefix: $filename" >&2; return 1; }
		[ -f "$read2" ] || { echo "Missing mate FASTQ for $read1: expected $read2" >&2; return 1; }
		[ -z "${seen_prefixes[$prefix]:-}" ] || {
			echo "Multiple R1 files resolve to sample prefix '$prefix'" >&2
			return 1
		}
		seen_prefixes[$prefix]=1
		read1_files+=("$read1")
		read2_files+=("$read2")
		sample_prefixes+=("$prefix")
	done
	shopt -s nullglob
	mate_candidates=(
		"$fastq_dir"/*_R2.fastq.gz "$fastq_dir"/*_R2.fq.gz
		"$fastq_dir"/*_2.fastq.gz "$fastq_dir"/*_2.fq.gz
	)
	shopt -u nullglob
	for read2 in "${mate_candidates[@]}"; do
		case "${read2##*/}" in
			*_R2.fastq.gz) expected_read1=${read2%_R2.fastq.gz}_R1.fastq.gz ;;
			*_R2.fq.gz)    expected_read1=${read2%_R2.fq.gz}_R1.fq.gz ;;
			*_2.fastq.gz)  expected_read1=${read2%_2.fastq.gz}_1.fastq.gz ;;
			*_2.fq.gz)     expected_read1=${read2%_2.fq.gz}_1.fq.gz ;;
		esac
		[ -f "$expected_read1" ] || {
			echo "Missing mate FASTQ for $read2: expected $expected_read1" >&2
			return 1
		}
	done
	[ "${#read1_files[@]}" -gt 0 ] || {
		echo "No paired FASTQ files found in: $fastq_dir" >&2
		return 1
	}
}

STAR_map(){
	# fastqc control
	# fastqc -f fastq -t $threads -o logs $1 $2
	# cutadapt--trim adaptors Truseq index
	# python3 version required for -j
	cutadapt -m 30 -j "$threads" -a "$aA" -A "$aA" -o "${3}_R1_trimmed.gz" -p "${3}_R2_trimmed.gz" "$1" "$2" > "./logs/${3}_cutadapt.log"
	#cutadapt -m 30 -j $threads -a $aA -A $aA -g $gG -G $gG -o ${3}_R1_trimmed.gz -p ${3}_R2_trimmed.gz $1 $2 > ./logs/${3}_cutadapt.log
	# set open file limit for STAR BAM sorting
	ulimit -n 10000 2>/dev/null || echo "Warning: could not raise open-file limit to 10000" >&2
	# STAR--mapping
	STAR --genomeDir "$STAR_idx" --runThreadN "$threads" --outSAMstrandField intronMotif --outFilterIntronMotifs RemoveNoncanonical --outSAMtype BAM SortedByCoordinate --outFileNamePrefix "$3" --readFilesIn "${3}_R1_trimmed.gz" "${3}_R2_trimmed.gz" --readFilesCommand gunzip -c
	mv "${3}Log.out" "${3}Log.progress.out" "${3}Log.final.out" logs/
	mv "${3}Aligned.sortedByCoord.out.bam" "${3}.bam"
}

# no ARGs error
if [ $# -lt 1 ];then
	help 1
fi

prepare_meta=0

while getopts "m:t:s:g:nhi:pc:" arg
do
	case $arg in
		m) meta=$OPTARG;;
		t) threads=$OPTARG;;
		s) if [ $OPTARG = "hg" ]; then
			gtf=$gtf_hg
			STAR_idx=$STAR_idx_hg
		   elif [ $OPTARG = "mm" ]; then
			gtf=$gtf_mm
			STAR_idx=$STAR_idx_mm
		   else
			echo "Only support hg or mm, or pass your custom STAR index and GTF by -i and -g"
			exit 1
		   fi;;
		g) gtf=$OPTARG;;
		# Nextera adapters
		n) aA='CTGTCTCTTATACACATCT'
		   gG='AGATGTGTATAAGAGACAG';;
		i) STAR_idx=$OPTARG;;
		p) prepare_meta=1;;
		c) comparisons=$OPTARG;;
		h) help ;;
		?) help 1;;
	esac
done

# shift ARGs to reads
shift $((OPTIND - 1))

if [ "$prepare_meta" -eq 1 ]; then
	[ "$#" -eq 1 ] && [ -d "$1" ] || { echo "-p requires one FASTQ directory" >&2; help 1; }
	discover_fastq_pairs "$1"
	echo -e "Sample\tGroup" > meta.txt
	for prefix in "${sample_prefixes[@]}"; do
		printf '%s\t\n' "$prefix" >> meta.txt
	done
	vim meta.txt
	exit 0
fi

[ "$#" -eq 1 ] && [ -d "$1" ] || { echo "Exactly one FASTQ directory is required" >&2; help 1; }
[ -n "${meta:-}" ] || { echo "-m <meta.txt> is required" >&2; help 1; }
[ -f "$meta" ] || { echo "Meta file not found: $meta" >&2; exit 1; }
if [ -n "${comparisons:-}" ]; then
	[ -f "$comparisons" ] || { echo "Comparisons file not found: $comparisons" >&2; exit 1; }
	comparisons=$(readlink -f "$comparisons")
fi
[ -n "${STAR_idx:-}" ] || { echo "Select -s <hg|mm> or provide -i <STAR index>" >&2; exit 1; }
[ -d "$STAR_idx" ] || { echo "STAR index directory not found: $STAR_idx" >&2; exit 1; }
[ -n "${gtf:-}" ] || { echo "Select -s <hg|mm> or provide -g <GTF>" >&2; exit 1; }
[ -f "$gtf" ] || { echo "GTF not found: $gtf" >&2; exit 1; }
case "$threads" in
	''|*[!0-9]*|0) echo "-t must be a positive integer: $threads" >&2; exit 1 ;;
esac

requires=("cutadapt" "python3" "STAR" "fastqc" "featureCounts" "Rscript")
for i in "${requires[@]}"; do
	command -v "$i" &>/dev/null || { echo "$i not found" >&2; exit 1; }
done

main(){
	mkdir -p logs TRIMMED BAM
	discover_fastq_pairs "$1"
	local -a bam_files trimmed_files junction_files
	local i prefix
	for ((i=0; i<${#read1_files[@]}; i++)); do
		prefix=${sample_prefixes[i]}
		STAR_map "${read1_files[i]}" "${read2_files[i]}" "$prefix"
		rm -rf -- "${prefix}_STARtmp"
		bam_files+=("${prefix}.bam")
		trimmed_files+=("${prefix}_R1_trimmed.gz" "${prefix}_R2_trimmed.gz")
		junction_files+=("${prefix}SJ.out.tab")
	done

	mv -- "${trimmed_files[@]}" TRIMMED/

	featureCounts -a "$gtf" -g gene_name -T "$threads" -p --countReadPairs -t exon -o featureCounts.txt "${bam_files[@]}"

	mv -- "${bam_files[@]}" BAM/
	mv -- "${junction_files[@]}" BAM/

	cat >deseq.r<<-EOF
	#!/usr/bin/env Rscript
	library("DESeq2")
	options<-commandArgs(trailingOnly = T)

	data <- read.table(options[1], header=T, quote="\t", check.names=F, skip=1)
	meta <- read.table(options[2], header=T, quote="\t")
	
	counTpm <- function(counts, lengths) {
		rate <- sweep(counts, 1, lengths, "/")
		totals <- colSums(rate)
		if (any(totals == 0)) stop("Cannot calculate TPM for a sample with zero total rate")
		sweep(rate, 2, totals, "/") * 1e6 }
	
	names(data)[7:ncol(data)] ->sample
	sub(pattern="[.]bam$", replacement="", sample) ->sampleNames
	if (identical(as.character(meta\$Sample), sampleNames)){

		names(data)[7:ncol(data)] <- sampleNames
		countData <- as.matrix(data[7:ncol(data)])
		rownames(countData) <- data\$Geneid

		# export TPM values for all genes
		counTpm(countData,data\$Length)->tpm
		write.csv(tpm, "Allgene_TPM.csv", quote=F)

		database <- data.frame(name=sampleNames, group=meta\$Group)
		dds <- DESeqDataSetFromMatrix(countData, colData=database, design= ~ group)
		dds <- dds[ rowSums(counts(dds)) > 1, ]
		dds <- DESeq(dds)

		groups<-unique(as.data.frame(database)\$group)
		# comparisons: the -c file (group A, group B per line), else every pair of groups
		if (length(options) >= 3 && nzchar(options[3])) {
			pairs <- read.table(options[3], header=F, sep="\t", colClasses="character", comment.char="#", blank.lines.skip=T)
			missing <- setdiff(unique(c(pairs[[1]], pairs[[2]])), groups)
			if (length(missing) > 0) stop(paste("Comparison groups not in meta.txt:", paste(missing, collapse=", ")))
		} else {
			pairs <- do.call(rbind, lapply(1:(length(groups) - 1), function(i) data.frame(V1=groups[i], V2=groups[(i + 1):length(groups)])))
		}
		for (k in seq_len(nrow(pairs))) {
			contrast <- c("group", pairs[k, 1], pairs[k, 2])
			res <- results(dds, contrast = contrast)
			file_name <- paste0("DESeq2_", pairs[k, 1], "_vs_", pairs[k, 2], ".csv")
			resdata <- merge(as.data.frame(res), tpm, by="row.names",sort=FALSE)
			names(resdata)[names(resdata)=="Row.names"]="Genes"
			write.csv(as.data.frame(resdata), file = file_name,row.names=F,quote=F)
		}

	}else{
		stop("Sample names in meta.txt don't match featureCount output!")
	}
EOF
	chmod 755 deseq.r
	./deseq.r featureCounts.txt "$2" "${comparisons:-}"
	#rm deseq.r
}

main "$1" "$meta"
echo "Run succeed"

################ END ################
#          Created by Aone          #
#     quanyi.zhao@stanford.edu      #
################ END ################
