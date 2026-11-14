#!/bin/bash
# Abort on the first failing command, in functions and subshells too (-E), and
# on any failing stage of a pipeline. Without this the script used to run to
# completion and exit 0 even when bowtie2/Picard/samtools had died halfway.
set -Eeo pipefail
trap 'rc=$?; echo "ATACseq.sh FAILED at line $LINENO (exit $rc)" >&2; exit $rc' ERR
# NOTE: no `set -u` -- SE mode legitimately leaves read2 unset.

# Dependencies are checked after option parsing, so `-h` works in a bare
# environment and chromap runs do not require the unrelated Bowtie2 toolchain.
check_requires(){
	local program
	for program in "$@"; do
		command -v "$program" &>/dev/null || { echo "$program not found" >&2; exit 1; }
	done
}

#### DEFAULT CONFIGURATION ###
# default Paired-end mod
mod='pe'
aln='bowtie2'
# default Nextera adapters (3' only; there is deliberately no 5'/-g trimming)
aA='CTGTCTCTTATACACATCT'
# default 1 core to run
threads=1
# MACS2 callpeak options after -t/-g/-n/-f (-M replaces them)
macs2_opts='--keep-dup all --nomodel --shift -75 --extsize 150 -q 0.05'
# genome build url
bw2index_hg19='/nfs/baldar/quanyiz/genome/hg19/Bowtie2index/hg19.bowtie2'
bw2index_hg38='/nfs/baldar/quanyiz/genome/hg38/Bowtie2index/hg38bowtie2'
bw2index_mm10='/nfs/baldar/quanyiz/genome/mm10/Bowtie2index/mm10.bowtie2'
chromapindex_hg19='/nfs/baldar/quanyiz/genome/hg19/Chromapindex/hg19'
chromapindex_hg38='/nfs/baldar/quanyiz/genome/hg38/Chromapindex/hg38'
chromapindex_mm10='/nfs/baldar/quanyiz/genome/mm10/Chromapindex/mm10'
chromapref_hg19='/nfs/baldar/quanyiz/genome/hg19/GRCh37.p13.genome.fa'
chromapref_hg38='/nfs/baldar/quanyiz/genome/hg38/GRCh38.p14.genome.fa'
chromapref_mm10='/nfs/baldar/quanyiz/genome/mm10/GRCm38.p6.genome.fa'
chromszize_hg19='/nfs/baldar/quanyiz/genome/hg19/hg19.chrom.sizes'
chromszize_hg38='/nfs/baldar/quanyiz/genome/hg38/hg38.chrom.sizes'
chromszize_mm10='/nfs/baldar/quanyiz/genome/mm10/mm10.chrom.sizes'
bklt_url_hg19='https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg19-blacklist.v2.bed.gz'
bklt_url_hg38='https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz'
bklt_url_mm10='https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz'
# Picard
picard_url='https://github.com/broadinstitute/picard/releases/download/3.4.0/picard.jar'
picard_path='/nfs/baldar/quanyiz/app/bin/picard.jar'

# help message
help(){
	cat <<-EOF
  Usage: ATAC.sh <options> <reads1>|<reads2> 

  ### INPUT: Paired-end fastq files ###
  This script will QC fastq files and align reads to reference genome build with Bowtie2 or chromap, depending on the species passed by -g or the index and other required files passed by -i, -b and -c, convert alignments to filtered BAM/BED and bigwig, then call peaks with MACS2 in BED mode after Tn5 shifting.
  ### python3/cutadapt/fastqc/bowtie2/samtools/bedtools/deeptools/macs2 required ###

  Options:
    -g [str] Genome build selection <hg38|hg19|mm10>
    -x [str] Custom bowtie2 index PATH
    -b [str] Custom blacklist PATH
    -m [str] Genome size abbr supported by MACS2
    -p [str] Prefix of output
    -t [int] Threads (1 default)
    -s Single-end mod (DO NOT recommend, Paired-end default)
    -c Using chromap to process FASTQ instead of canonical bowtie2
    -i [str] Custom chromap genome index (only valid with -c option)
    -r [str] Custom chromap genome reference (only valid with -c option)
    -z [str] Custom chromosome size table
    -M [str] MACS2 callpeak options (default: '--keep-dup all --nomodel --shift -75 --extsize 150 -q 0.05')
    -h Print this help message
EOF
	# error paths call `help 1` so a bad invocation actually exits non-zero
	exit ${1:-0}
}

QC_mapping(){
	# Read group is required downstream: Picard MarkDuplicates (>=3.x) throws a
	# NullPointerException on alignments carrying no @RG record.
	# --rg-id is mandatory: bowtie2 only emits the @RG header line when it is set.
	rg_opts="--rg-id ${2} --rg SM:${2} --rg LB:${2} --rg PL:ILLUMINA"
	if [ $1 = 'se' ];then
		# single-end CMD
		# FastQC 
		fastqc -f fastq -t $threads -o fastqc $3 
		# Nextera adapter trimming
		cutadapt -m 30 -j $threads -a $aA -o ${2}_trimmed.fastq.gz $3 > ./logs/${2}_cutadapt.log
		# Bowtie2 align
		# bowtie2 writes its alignment-rate summary to stderr -- capture it directly.
		# This used to `tail nohup.out`, which silently logged nothing (or another
		# job's output) whenever the script was not run under nohup.
		echo 'Bowtie2 mapping summary:' > ./logs/${2}_align.log
		bowtie2 -X 2000 --local --mm -p $threads $rg_opts -x $bw2index -U ${2}_trimmed.fastq.gz -S ${2}.sam 2>> ./logs/${2}_align.log
	else
		# paired-end CMD
		# FastQC
		fastqc -f fastq -t $threads -o fastqc $3 $4
		# TruSeq adapter trimming
		cutadapt -m 30 -j $threads -a $aA -A $aA -o ${2}_trimmed_R1.fastq.gz -p ${2}_trimmed_R2.fastq.gz $3 $4 > ./logs/${2}_cutadapt.log
		# Bowtie2 align (see SE branch for why stderr is captured here)
		echo 'Bowtie2 mapping summary:' > ./logs/${2}_align.log
		bowtie2 -X 2000 --local --mm -p $threads $rg_opts -x $bw2index -1 ${2}_trimmed_R1.fastq.gz -2 ${2}_trimmed_R2.fastq.gz -S ${2}.sam 2>> ./logs/${2}_align.log
	fi
}

filter_non_mito_bam(){
	local input_bam=$1 output_bam=$2
	shift 2
	local -a contigs
	mapfile -t contigs < <(
		samtools idxstats "$input_bam" |
			awk '$1 != "*" && $1 != "chrM" && $1 != "MT" && $1 != "M" {print $1}'
	)
	[ "${#contigs[@]}" -gt 0 ] || {
		echo "ERROR: no non-mitochondrial contigs found in $input_bam" >&2
		return 1
	}
	samtools view -@ "$threads" "$@" -b -o "$output_bam" "$input_bam" "${contigs[@]}"
}

report_mito_fraction(){
	local input_bam=$1 log_prefix=$2 mito mapped fraction
	read -r mito mapped < <(
		samtools idxstats "$input_bam" |
			awk '$1 == "chrM" || $1 == "MT" || $1 == "M" {mito += $3} {mapped += $3} END {print mito+0, mapped+0}'
	)
	if [ "$mapped" -gt 0 ]; then
		fraction=$(awk -v mito="$mito" -v mapped="$mapped" 'BEGIN {print mito * 100 / mapped}')
	else
		fraction=0
	fi
	echo "chrM reads = ${mito},${fraction}%"
	echo "chrM reads = ${mito},${fraction}%" >> "./logs/${log_prefix}_align.log"
}

# SAM2BAM and filtering to BED
sam_bam_bed(){
	# sam2bam+sort
	samtools view -b -@ $threads -o ${1}.bam ${1}.sam 
	samtools sort -@ $threads -o ${1}_srt.bam ${1}.bam
	# single-end CMD
	if [ $2 = 'se' ];then
		# samtools rmdup module for SE duplicates removal
		samtools rmdup -s ${1}_srt.bam ${1}_rm.bam
		echo 'flagstat after rmdup:' >> ./logs/${1}_align.log
		samtools flagstat -@ $threads ${1}_rm.bam >> ./logs/${1}_align.log
		# remove chrM alignments
		samtools index -@ $threads ${1}_rm.bam 
		report_mito_fraction "${1}_rm.bam" "$1"
		# filter out mitochondrial/unmapped/failedQC/secondary/duplicate alignments
		filter_non_mito_bam "${1}_rm.bam" "${1}_filtered.bam" -F 1796
		samtools index -@ $threads ${1}_filtered.bam
		bamToBed -i ${1}_filtered.bam > ${1}_se.bed
		echo >> ./logs/${1}_align.log
		echo 'flagstat after filter:' >> ./logs/${1}_align.log
		samtools flagstat -@ $threads ${1}_filtered.bam >> ./logs/${1}_align.log
		# clean
		rm ${1}_rm.bam ${1}_rm.bam.bai 
	# paired-end CMD
	else
		# download picard.jar for PE duplicates removal
		if [ ! -e $picard_path ];then
			wget $picard_url
			picard_path=./picard.jar
		fi
		# mark duplicates
		## there is an issue of wirting permission on NFS through python and java, have to save at local drive (i.e.~) and move back after
		## $$ keeps two concurrent runs that share a prefix from clobbering each other's temp files
		java -jar $picard_path MarkDuplicates -I ${1}_srt.bam -O ~/${1}_$$_mkdup.bam -M ~/${1}_$$_dup.log --REMOVE_DUPLICATES false --VALIDATION_STRINGENCY SILENT
		mv ~/${1}_$$_mkdup.bam ./${1}_mkdup.bam
		mv ~/${1}_$$_dup.log ./logs/${1}_dup.log
		echo 'flagstat after mkdup:' >> ./logs/${1}_align.log
		samtools flagstat -@ $threads ${1}_mkdup.bam >> ./logs/${1}_align.log
		# remove chrM alignments
		samtools index -@ $threads ${1}_mkdup.bam 
		report_mito_fraction "${1}_mkdup.bam" "$1"
		# filter our unmapped/failedQC/unpaired/duplicates/secondary alignments
		filter_non_mito_bam "${1}_mkdup.bam" "${1}_filtered.bam" -f 2 -F 1804
		samtools index -@ $threads ${1}_filtered.bam
		echo >> ./logs/${1}_align.log
		echo 'flagstat after filter:' >> ./logs/${1}_align.log
		samtools flagstat -@ $threads ${1}_filtered.bam >> ./logs/${1}_align.log
		# sort bam by query name for bedpe 
		samtools sort -n -@ $threads -o ${1}.bam2 ${1}_filtered.bam
		# bam2bedpe
		bamToBed -bedpe -i ${1}.bam2 > ${1}.bedpe
		bamToBed -i ${1}_filtered.bam > ${1}.bed
		# clean
		rm ${1}_srt.bam ${1}.bam2 #picard.jar 
	fi
	rm ${1}.bam ${1}.sam
	# convert filtered BAM to CPM normalized bigWig with deeptools
	bamCoverage --binSize 10 -p $threads --normalizeUsing CPM -b ${1}_filtered.bam -o ${1}.bw
}

# Peak calling with MACS2 >v2.1.1
peak_calling(){
	if [ $1 = 'se' ];then
		# Tn5 shift in SE mode
		awk -F $'\t' 'BEGIN{OFS=FS}{if($6=="+"){$2=$2+4}else if($6=="-"){$3=$3-5} print $0}' ${2}_se.bed > ${2}_shift_se.bed
		mv ${2}_shift_se.bed  ${2}_se.bed
		# broad peak calling
		cd macs2
		echo "MACS2 version >= 2.1.1 required!"
		macs2 callpeak -t ../${2}_se.bed -g $sp -n ${2} -f BED $macs2_opts
		# Blacklist filter 
		intersectBed -v -a ${2}_peaks.narrowPeak -b $blkt_file > ${2}_filtered.bed
		cd ..
	else
		# Tn5 shift in PE mode
		awk -v OFS="\t" '{if($9=="+"){print $1,$2+4,$6+4}else if($9=="-"){if($2>=5){print $1,$2-5,$6-5}else if($6>5){print $1,0,$6-5}}}' ${2}.bedpe > ${2}_pe.bed
		awk -F $'\t' 'BEGIN{OFS=FS}{if($6=="+"){$2=$2+4}else if($6=="-"){$3=$3-5} print $0}' ${2}.bed > ${2}_se.bed
		# broad peak calling
		cd macs2
		echo "MACS2 version >= 2.1.1 required!"
		macs2 callpeak -t ../${2}_se.bed -g $sp -n ${2} -f BED $macs2_opts
		# Blacklist filter 
		intersectBed -v -a ${2}_peaks.narrowPeak -b $blkt_file > ${2}_filtered.bed
		cd ..
		rm ${2}.bedpe ${2}.bed 
	fi
}

chromap_total(){
	# chromap writes its mapping summary to stderr -- capture it directly.
	# This used to `tail nohup.out`, which silently logged nothing (or another
	# job's output) whenever the script was not run under nohup.
	echo 'chromap mapping summary:' > ./logs/${1}_align.log
	if [ $2 = 'se' ];then
		chromap --preset atac -r $chromapref -x $chromapindex -t $threads -1 $3 -o ${1}_se.bed 2>> ./logs/${1}_align.log
		awk 'substr($1,1,3)=="chr" && $1!="chrM"' ${1}_se.bed > ${1}_pri.bed
	else
		chromap --preset atac -r $chromapref -x $chromapindex -t $threads -1 $3 -2 $4 -o ${1}_pe.bed 2>> ./logs/${1}_align.log
		awk 'substr($1,1,3)=="chr" && $1!="chrM"' ${1}_pe.bed > ${1}_pri.bed
		# `head` closing the pipe early makes gunzip exit 141 (SIGPIPE), which
		# pipefail would turn into a spurious failure -- disable it just here
		set +o pipefail
		len=$(gunzip -c $3 |head -n2|tail -n1|awk '{print length($0)}')
		set -o pipefail
		awk -v l=$len -v OFS="\t" '{print $1,$2,$2+l,$4,$5,$6"\n"$1,$3-l,$3,$4,$5,$6}'  ${1}_pri.bed > ${1}_se.bed
	fi
	read_count=$(wc -l < "${1}_pri.bed")
	[ "$read_count" -gt 0 ] || { echo "ERROR: chromap produced no primary non-mitochondrial reads" >&2; return 1; }
	factor=$(awk -v count="$read_count" 'BEGIN {print 1000000/count}')
	genomeCoverageBed -scale $factor -i ${1}_pri.bed -g $chromsize -bg > ${1}.bdg
	bedSort ${1}.bdg ${1}.bdg1
	bedGraphToBigWig ${1}.bdg1 $chromsize ${1}.bw
	rm ${1}.bdg1

	cd macs2
	if [ $2 = 'se' ];then
		mv ../${1}_pri.bed ../${1}_se.bed
		echo "MACS2 version >= 2.1.1 required!"
		macs2 callpeak -t ../${1}_se.bed -g $sp -n ${1} -f BED $macs2_opts
		
	else
		mv ../${1}_pri.bed ../${1}_pe.bed 
		echo "MACS2 version >= 2.1.1 required!"
		macs2 callpeak -t ../${1}_se.bed -g $sp -n ${1} -f BED $macs2_opts
	fi
	# Blacklist filter (the -b was missing here, so this never actually filtered)
	intersectBed -v -a ${1}_peaks.narrowPeak -b $blkt_file > ${1}_filtered.bed
	cd ..
}

# no ARGs error
if [ $# -lt 1 ];then
	help 1
fi

# fetch the Boyle-Lab blacklist for a build into ./bklt, loudly on failure
get_blacklist(){
	curl -sfL "$1" | gunzip -c > bklt || { echo "ERROR: failed to download blacklist: $1" >&2; exit 1; }
	[ -s bklt ] || { echo "ERROR: downloaded blacklist is empty: $1" >&2; exit 1; }
}

while getopts "g:x:b:m:t:sp:z:i:r:chM:" arg
do
	case $arg in
		g) if [ $OPTARG = "hg19" ]; then
			bw2index=$bw2index_hg19
			chromapindex=$chromapindex_hg19
			chromapref=$chromapref_hg19
			chromsize=$chromszize_hg19
			default_bklt_url=$bklt_url_hg19
			sp='hs'
		   elif [ $OPTARG = "hg38" ]; then
			bw2index=$bw2index_hg38
			chromapindex=$chromapindex_hg38
			chromapref=$chromapref_hg38
			chromsize=$chromszize_hg38
			default_bklt_url=$bklt_url_hg38
			sp='hs'
		   elif [ $OPTARG = "mm10" ]; then
			bw2index=$bw2index_mm10
			chromapindex=$chromapindex_mm10
			chromapref=$chromapref_mm10
			chromsize=$chromszize_mm10
			default_bklt_url=$bklt_url_mm10
			sp='mm'
		   else
			echo "Only support hg38, hg19 or mm10, or pass your custom genome build"
			exit 1
		   fi;;
		# Bowtie2 index PATH
		x) bw2index=$OPTARG;;
		b) blkt_file=$OPTARG;;
		m) sp=$OPTARG;;
		t) threads=$OPTARG;;
		# single-end mod
		s) mod='se';;
		p) prefix=$OPTARG;;
		z) chromsize=$OPTARG;;
		r) chromapref=$OPTARG;;
		i) chromapindex=$OPTARG;;
		c) aln='chromap';;
		M) macs2_opts=$OPTARG;;
		h) help ;;
		?) help 1;;
	esac
done

# shift ARGs to reads
shift $((OPTIND - 1))

# Resolve the build's default only after all flags have been parsed. This makes
# `-b custom.bed -g hg38` and `-g hg38 -b custom.bed` equivalent and keeps
# `-h` side-effect free.
if [ -z "${blkt_file:-}" ] && [ -n "${default_bklt_url:-}" ]; then
	get_blacklist "$default_bklt_url"
	blkt_file=$(readlink -f bklt)
fi

case "$threads" in
	''|*[!0-9]*|0) echo "ERROR: -t needs a positive integer, got: $threads" >&2; help 1 ;;
esac
[ -n "${1:-}" ] || { echo "ERROR: no FASTQ file given" >&2; help 1; }
[ -f "$1" ] || { echo "ERROR: FASTQ not found: $1" >&2; help 1; }
if [ "$mod" = 'pe' ]; then
	[ -n "${2:-}" ] || { echo "ERROR: paired-end mode needs two FASTQ files (use -s for single-end)" >&2; help 1; }
	[ -f "$2" ] || { echo "ERROR: FASTQ not found: $2" >&2; help 1; }
fi
[ -n "${sp:-}" ] || { echo "ERROR: select -g <build> or provide -m <MACS2 genome size>" >&2; help 1; }
[ -n "${blkt_file:-}" ] || { echo "ERROR: select -g <build> or provide -b <blacklist>" >&2; help 1; }
[ -f "$blkt_file" ] || { echo "ERROR: blacklist not found: $blkt_file" >&2; help 1; }

if [ "$aln" = 'chromap' ]; then
	check_requires chromap genomeCoverageBed bedSort bedGraphToBigWig macs2 intersectBed gunzip awk
	[ -n "${chromapindex:-}" ] || { echo "ERROR: -c needs -g <build> or -i <chromap index>" >&2; help 1; }
	[ -n "${chromapref:-}" ] || { echo "ERROR: -c needs -g <build> or -r <genome fasta>" >&2; help 1; }
	[ -n "${chromsize:-}" ] || { echo "ERROR: -c needs -g <build> or -z <chrom.sizes>" >&2; help 1; }
	[ -e "$chromapindex" ] || { echo "ERROR: chromap index not found: $chromapindex" >&2; help 1; }
	[ -f "$chromapref" ] || { echo "ERROR: genome reference not found: $chromapref" >&2; help 1; }
	[ -f "$chromsize" ] || { echo "ERROR: chrom.sizes not found: $chromsize" >&2; help 1; }
else
	check_requires cutadapt python3 bowtie2 fastqc samtools macs2 bedtools bamToBed intersectBed bamCoverage
	[ -n "${bw2index:-}" ] || { echo "ERROR: select -g <build> or provide -x <Bowtie2 index>" >&2; help 1; }
	[ -f "${bw2index}.1.bt2" ] || [ -f "${bw2index}.1.bt2l" ] || {
		echo "ERROR: Bowtie2 index not found: ${bw2index}.1.bt2[l]" >&2
		help 1
	}
	if [ "$mod" = 'pe' ]; then
		check_requires java
		[ -f "$picard_path" ] || check_requires wget
	fi
fi
# get prefix of output
if [ -z "${prefix:-}" ];then
	echo "No -p <prefix> given, use file name as prefix"
	if [ $mod = 'se' ];then
		prefix=$(basename "${1%.*}")
	else
		prefix=$(basename "${1%_R1*}")
	fi
fi

# main
main(){
	if [ ! -d logs ];then 
		mkdir logs
	fi

	if [ ! -d fastqc ];then 
		mkdir fastqc
	fi 
	
	if [ ! -d macs2 ];then 
		mkdir macs2
	fi 
	
	if [ $aln = 'chromap' ];then
		chromap_total $prefix $mod $1 $2
	else
		QC_mapping $mod $prefix $1 $2

		sam_bam_bed $prefix $mod

		peak_calling $mod $prefix
	fi

}

main "$1" "${2:-}"

# `set -e` + the ERR trap above abort the run on any failure, so reaching this
# line genuinely means success. (The old `if [ $? -ne 0 ]` here only ever saw
# the status of main's last command, and printed "Run succeed" regardless.)
echo "Run succeed"

################ END ################
#          Created by Aone          #
#     quanyi.zhao@stanford.edu      #
################ END ################
