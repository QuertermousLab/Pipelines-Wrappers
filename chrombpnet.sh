#!/bin/bash
set -Eeo pipefail

# ================= Default Configuration =================
# Genome Paths
GENOME_ROOT="$HOME/baldar/genome"
[[ -d $GENOME_ROOT ]] || GENOME_ROOT="$HOME/genome"
DEFAULT_GENOME_FA="$GENOME_ROOT/hg38/hg38.fa"
DEFAULT_CHROM_SIZES="$GENOME_ROOT/hg38/hg38.chrom.sizes"
DEFAULT_BLACKLIST="$GENOME_ROOT/hg38/hg38-blacklist.v2.bed"

# Folds Paths
DEFAULT_FOLDS_JSON="$GENOME_ROOT/bias_models/folds/fold_0.json"
DEFAULT_FOLDS_DIR="$GENOME_ROOT/bias_models/folds"

# Initialize Variables
INPUT_FILE=""
GENOME_FA="$DEFAULT_GENOME_FA"
CHROM_SIZES="$DEFAULT_CHROM_SIZES"
BLACKLIST="$DEFAULT_BLACKLIST"
FOLDS_JSON="$DEFAULT_FOLDS_JSON"
FOLDS_DIR="$DEFAULT_FOLDS_DIR"
BIAS_FRAGMENTS="" # Defaults to empty, triggering auto-merge logic

# Downsample Configurations
ENABLE_DOWNSAMPLE=false
KEEP_INTERMEDIATES=false
TARGET_PEAKS=300000
CPUS=${CHROMBPNET_CPUS:-8}
ENGINE=${CHROMBPNET_ENGINE:-jax}
DEVICE=${CHROMBPNET_DEVICE:-cuda}
MOTIF_DB=${CHROMBPNET_MOTIF_DB:-human}

# ================= Helper Functions =================
usage() {
    echo "Usage: $0 -i <input_list.txt> [options]"
    echo ""
    echo "Required:"
    echo "  -i  Input file (2 columns: ClusterName FragmentPath)"
    echo ""
    echo "Options:"
    echo "  -j, --cpus N       CPU budget for the pipeline and motif reports [Default: 8]"
    echo "  --engine NAME      jax (default), tensorflow, tensorflow-old or pytorch"
    echo "  --device NAME      cuda (default) or cpu"
    echo "  --motif-db DB      human (default), mouse, chrombpnet or a MEME file"
    echo "  --keep-intermediates  Skip automatic cleanup and BigWig linking after all folds succeed"
    echo "  -s  Enable advanced downsampling (Robust Scaled Knee + Proportional Fallback)"
    echo "  -t  Target peak count for downsampling [Default: $TARGET_PEAKS]"
    echo "  -b  Bias Fragments File [Default: Auto-merge from input list]"
    echo "  -g  Genome Fasta        [Default: $DEFAULT_GENOME_FA]"
    echo "  -c  Chrom Sizes         [Default: $DEFAULT_CHROM_SIZES]"
    echo "  -l  Blacklist Bed       [Default: $DEFAULT_BLACKLIST]"
    echo "  -f  Fold 0 JSON         [Default: $DEFAULT_FOLDS_JSON]"
    echo "  -d  Folds Directory     [Default: $DEFAULT_FOLDS_DIR]"
    echo "  -h  Show this help message"
    exit "${1:-1}"
}

# ================= Argument Parsing =================
options=$(getopt -o i:g:c:l:f:d:b:st:j:h -l cpus:,engine:,device:,motif-db:,keep-intermediates,help -- "$@") || usage 2
eval "set -- $options"
while true; do
    case "$1" in
        -i) INPUT_FILE=$2 ;;
        -g) GENOME_FA=$2 ;;
        -c) CHROM_SIZES=$2 ;;
        -l) BLACKLIST=$2 ;;
        -f) FOLDS_JSON=$2 ;;
        -d) FOLDS_DIR=$2 ;;
        -b) BIAS_FRAGMENTS=$2 ;;
        -s) ENABLE_DOWNSAMPLE=true; shift; continue ;;
        -t) TARGET_PEAKS=$2 ;;
        -j|--cpus) CPUS=$2 ;;
        --engine) ENGINE=$2 ;;
        --device) DEVICE=$2 ;;
        --motif-db) MOTIF_DB=$2 ;;
        --keep-intermediates) KEEP_INTERMEDIATES=true; shift; continue ;;
        -h|--help) usage 0 ;;
        --) shift; break ;;
        *) usage 2 ;;
    esac
    shift 2
done
(( $# == 0 )) || usage 2
[[ $CPUS =~ ^[1-9][0-9]*$ ]] || { echo "Expected a positive CPU count" >&2; exit 2; }
case "$ENGINE" in
    jax|tensorflow) EXT=keras ;;
    pytorch) EXT=pt ;;
    tensorflow-old) EXT=h5 ;;
    *) echo "Unknown engine: $ENGINE" >&2; exit 2 ;;
esac
[[ $DEVICE == cuda || $DEVICE == cpu ]] || { echo "Expected --device cuda or cpu" >&2; exit 2; }

# Validation
if [[ -z "$INPUT_FILE" ]]; then
    echo "Error: Input file (-i) is required."
    usage 1
fi

if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: Input file '$INPUT_FILE' not found."
    exit 1
fi

case "$TARGET_PEAKS" in
    ''|*[!0-9]*|0) echo "Error: target peak count must be a positive integer: $TARGET_PEAKS" >&2; exit 1 ;;
esac
for required_file in "$GENOME_FA" "$CHROM_SIZES" "$BLACKLIST" "$FOLDS_JSON"; do
    [ -f "$required_file" ] || { echo "Error: Required file not found: $required_file" >&2; exit 1; }
done
[ -d "$FOLDS_DIR" ] || { echo "Error: Folds directory not found: $FOLDS_DIR" >&2; exit 1; }
for fold in {0..4}; do
    [ -f "$FOLDS_DIR/fold_${fold}.json" ] || {
        echo "Error: Fold definition not found: $FOLDS_DIR/fold_${fold}.json" >&2
        exit 1
    }
done
for program in macs2 bedtools intersectBed chrombpnet sort python taskset; do
    command -v "$program" >/dev/null 2>&1 || { echo "Error: $program not found" >&2; exit 1; }
done
if [ -z "$BIAS_FRAGMENTS" ]; then
    for program in bgzip tabix zcat; do
        command -v "$program" >/dev/null 2>&1 || { echo "Error: $program not found" >&2; exit 1; }
    done
elif [ ! -f "$BIAS_FRAGMENTS" ]; then
    echo "Error: Bias fragments file not found: $BIAS_FRAGMENTS" >&2
    exit 1
fi

# Bound native pools as well as JAX/XLA, which uses the process CPU affinity.
cpu_list=$(python -c 'import os, sys; print(",".join(map(str, sorted(os.sched_getaffinity(0))[:int(sys.argv[1])])))' "$CPUS")
taskset -pc "$cpu_list" "$$" >/dev/null
export OMP_NUM_THREADS="$CPUS" MKL_NUM_THREADS="$CPUS" OPENBLAS_NUM_THREADS="$CPUS"
export NUMBA_NUM_THREADS="$CPUS" NUMEXPR_NUM_THREADS="$CPUS" TF_NUM_INTRAOP_THREADS="$CPUS"
export TF_NUM_INTEROP_THREADS=1 XLA_PYTHON_CLIENT_PREALLOCATE=false MPLBACKEND=Agg
if [[ $DEVICE == cpu ]]; then
    export CUDA_VISIBLE_DEVICES="" JAX_PLATFORMS=cpu
else
    # Match numeric CUDA masks to the device indices reported by nvidia-smi.
    export CUDA_DEVICE_ORDER=PCI_BUS_ID
fi
if ! chrombpnet pipeline --help | grep -F -- '--tomtom-workers' >/dev/null; then
    echo "Activate chrombpnet-jax with the QuertermousLab fork of chrombpnet-refactor." >&2
    exit 1
fi
pipeline_options=(--engine "$ENGINE" --device "$DEVICE" --tomtom-workers "$CPUS" --motif-db "$MOTIF_DB")

clusters=()
declare -A seen_clusters
input_errors=0
while read -r cluster frag_file || [[ -n "$cluster" ]]; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    if [[ ! "$cluster" =~ ^[A-Za-z0-9_.-]+$ || $cluster == . || $cluster == .. ]]; then
        echo "Error: Invalid cluster name '$cluster'; use letters, digits, dot, underscore, or hyphen" >&2
        input_errors=$((input_errors + 1))
    elif [[ -n ${seen_clusters[$cluster]} ]]; then
        echo "Error: Duplicate cluster '$cluster' would share fold outputs" >&2
        input_errors=$((input_errors + 1))
    else
        seen_clusters[$cluster]=1
        clusters+=("$cluster")
    fi
    if [ ! -f "$frag_file" ]; then
        echo "Error: Fragment file not found for $cluster: $frag_file" >&2
        input_errors=$((input_errors + 1))
    fi
done < "$INPUT_FILE"
(( ${#clusters[@]} )) || { echo "Error: Input list has no data rows" >&2; exit 1; }
[ "$input_errors" -eq 0 ] || exit 1

# ================= GPU Detection & Management =================
FREE_MEM_THRESHOLD=${CHROMBPNET_GPU_MAX_USED_MB:-2000}
[[ $FREE_MEM_THRESHOLD =~ ^[0-9]+$ ]] || { echo "Invalid GPU memory threshold" >&2; exit 2; }
ALL_GPUS=()
if [[ $DEVICE == cpu ]]; then
    ALL_GPUS=(cpu)
else
    visible=",${CUDA_VISIBLE_DEVICES// /},"
    while IFS=, read -r gpu uuid; do
        uuid=${uuid// /}
        if [[ ! ${CUDA_VISIBLE_DEVICES+x} || $visible == *",$gpu,"* || $visible == *",$uuid,"* ]]; then
            ALL_GPUS+=("$gpu")
        fi
    done < <(nvidia-smi --query-gpu=index,uuid --format=csv,noheader)
    (( ${#ALL_GPUS[@]} )) || { echo "No permitted GPUs. Check CUDA_VISIBLE_DEVICES." >&2; exit 1; }
fi
NUM_GPUS=${#ALL_GPUS[@]}

get_hardware_free_gpus() {
    if [[ $DEVICE == cpu ]]; then
        echo cpu
        return
    fi
    local gpu used
    while IFS=, read -r gpu used; do
        used=${used// /}
        if [[ " ${ALL_GPUS[*]} " == *" $gpu "* && $used =~ ^[0-9]+$ ]] && (( used < FREE_MEM_THRESHOLD )); then
            echo "$gpu"
        fi
    done < <(nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits)
}

# ================= Configuration Summary =================
echo "================================================"
echo "Running ChromBPNet Pipeline"
echo "================================================"
echo "Input List:      $INPUT_FILE"
echo "Genome Fasta:    $GENOME_FA"
echo "Chrom Sizes:     $CHROM_SIZES"
echo "Blacklist:       $BLACKLIST"
echo "Bias Fragments:  ${BIAS_FRAGMENTS:-[Auto Merge]}"
echo "Downsample:      $ENABLE_DOWNSAMPLE (Target: $TARGET_PEAKS)"
echo "Engine:          $ENGINE ($DEVICE)"
echo "Devices:         ${ALL_GPUS[*]}"
echo "CPU limit:       $CPUS ($cpu_list)"
echo "Motif database:  $MOTIF_DB"
echo "================================================"

# Setup Directory Structure
BASE_DIR=$(pwd)
OUT_DIR="${BASE_DIR}"
MACS2_DIR="${OUT_DIR}/macs2"
BIAS_DIR="${OUT_DIR}/bias"
MODEL_DIR="${OUT_DIR}/models"
mkdir -p "$MACS2_DIR" "$BIAS_DIR" "$MODEL_DIR" "$OUT_DIR/tmp"
# Isolate this run's scratch files from user inputs and previous runs.
TMP_DIR=$(mktemp -d "$OUT_DIR/tmp/chrombpnet.XXXXXXXX")
export TMPDIR="$TMP_DIR" TEMP="$TMP_DIR" TMP="$TMP_DIR"

# ================= Step 1: MACS2 Callpeak =================
echo ">>> Step 1: Running MACS2 Callpeak (CPU Mode)"

peak_pids=()
peak_clusters=()
peak_failures=0

wait_for_peak() {
    local index=$1
    if ! wait "${peak_pids[index]}"; then
        echo "MACS2 failed for ${peak_clusters[index]}. See ${MACS2_DIR}/${peak_clusters[index]}.macs2.log" >&2
        peak_failures=$((peak_failures + 1))
    fi
}

while read -r cluster frag_file || [[ -n "$cluster" ]]; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    
    echo "  > Calling peaks for ${cluster}..."
    
    if [ -s "${MACS2_DIR}/${cluster}_peaks.narrowPeak" ]; then
        echo "    [Info] Output exists, skipping MACS2."
        continue
    fi

    if (( ${#peak_pids[@]} >= CPUS )); then
        wait_for_peak "$(( ${#peak_pids[@]} - CPUS ))"
    fi
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 macs2 callpeak \
        -t "$frag_file" \
        -f BED \
        -g hs \
        --keep-dup all \
        --pvalue 0.01 \
        --shift -75 \
        --extsize 150 \
        --nomodel \
        --outdir "$MACS2_DIR" \
        -n "${cluster}" > "${MACS2_DIR}/${cluster}.macs2.log" 2>&1 &
    peak_pids+=("$!")
    peak_clusters+=("$cluster")
done < "$INPUT_FILE"

for ((index=0; index<${#peak_pids[@]}; index++)); do
    if (( index + CPUS >= ${#peak_pids[@]} )); then
        wait_for_peak "$index"
    fi
done
[ "$peak_failures" -eq 0 ] || exit 1
while read -r cluster frag_file || [[ -n "$cluster" ]]; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    [ -s "${MACS2_DIR}/${cluster}_peaks.narrowPeak" ] || {
        echo "Error: MACS2 produced no usable peak file for $cluster" >&2
        exit 1
    }
done < "$INPUT_FILE"
echo "Step 1 Done."

# ================= Step 2: Preparing Non-Peaks =================
echo ">>> Step 2: Preparing Non-Peaks (Negatives)"

# 2.1 Slop Blacklist
bedtools slop -i "$BLACKLIST" -g "$CHROM_SIZES" -b 1057 > "${TMP_DIR}/blacklist_slop.bed"

# 2.2 Merge Peaks (Advanced Strategy)
if [ -s "${MACS2_DIR}/union_final.narrowPeak" ] && [ -s "${MACS2_DIR}/all_peaks.narrowPeak" ]; then
    echo "  > [Info] Union peaks already exist (${MACS2_DIR}/union_final.narrowPeak). Skipping merge and downsample."
else
    echo "  > Merging all peaks..."
    shopt -s nullglob
    discovered_peak_files=("${MACS2_DIR}"/*_peaks.narrowPeak)
    shopt -u nullglob
    peak_files=()
    for peak_file in "${discovered_peak_files[@]}"; do
        [ "${peak_file##*/}" = all_peaks.narrowPeak ] || peak_files+=("$peak_file")
    done
    count_peaks=${#peak_files[@]}
    if [ "$count_peaks" -eq 0 ]; then
        echo "Error: No peak files found in ${MACS2_DIR}. Step 1 might have failed."
        exit 1
    fi

    awk 'substr($1,1,3)=="chr" && ($8+0 > 2) && ($7+0 > 2)' "${peak_files[@]}" |
        sort -k1,1 -k2,2n > "${TMP_DIR}/all_peaks_sorted.narrowPeak"
    [ -s "${TMP_DIR}/all_peaks_sorted.narrowPeak" ] || {
        echo "Error: No peaks passed the fold-change and p-value filters" >&2
        exit 1
    }
    cp "${TMP_DIR}/all_peaks_sorted.narrowPeak" "${MACS2_DIR}/all_peaks.narrowPeak"

    if [ "$ENABLE_DOWNSAMPLE" = true ]; then
        echo "  > Advanced Downsampling Enabled. Target: $TARGET_PEAKS"
        
        bedtools cluster -i "${TMP_DIR}/all_peaks_sorted.narrowPeak" | sort -k11,11n -k8,8nr | awk '!seen[$11]++' | cut -f1-10 > "${TMP_DIR}/union_peaks_best.narrowPeak"
        intersectBed -a "${TMP_DIR}/union_peaks_best.narrowPeak" -b "${TMP_DIR}/blacklist_slop.bed" -v > "${MACS2_DIR}/union_baseline.narrowPeak"
        UNION_BASE=$(wc -l < "${MACS2_DIR}/union_baseline.narrowPeak")
        
        if [ "$UNION_BASE" -le "$TARGET_PEAKS" ]; then
            echo "  > Baseline union peaks ($UNION_BASE) is already <= $TARGET_PEAKS. Skipping downsampling."
            cp "${MACS2_DIR}/union_baseline.narrowPeak" "${MACS2_DIR}/union_final.narrowPeak"
        else
            echo "  > Baseline ($UNION_BASE) exceeds $TARGET_PEAKS. Calculating Robust Scaled Composite Score..."
            # Use only per-cluster peak files captured before all_peaks.narrowPeak
            # is created; including that union again double-counts every peak.
            for peak_file in "${peak_files[@]}"; do
                bname=$(basename "$peak_file")
                awk '($8+0 > 2) && ($7+0 > 2)' "$peak_file" > "${TMP_DIR}/$bname.filtered"
                N=$(wc -l < "${TMP_DIR}/$bname.filtered")
                if [ "$N" -eq 0 ]; then continue; fi

                FC_99=$(awk '{print $7}' "${TMP_DIR}/$bname.filtered" | sort -n | awk '{a[NR]=$1} END {idx=int(NR*0.99); if(idx==0) idx=1; print a[idx]}')
                PVAL_99=$(awk '{print $8}' "${TMP_DIR}/$bname.filtered" | sort -n | awk '{a[NR]=$1} END {idx=int(NR*0.99); if(idx==0) idx=1; print a[idx]}')
                FC_MIN=$(awk '{print $7}' "${TMP_DIR}/$bname.filtered" | sort -n | head -n 1)
                PVAL_MIN=$(awk '{print $8}' "${TMP_DIR}/$bname.filtered" | sort -n | head -n 1)

                awk -v fc99="$FC_99" -v pval99="$PVAL_99" -v fcmin="$FC_MIN" -v pvalmin="$PVAL_MIN" '
                {
                    fc = $7; pval = $8;
                    if (fc > fc99) fc = fc99;
                    if (pval > pval99) pval = pval99;
                    
                    fcrange = fc99 - fcmin; if(fcrange<=0) fcrange=1e-6;
                    pvalrange = pval99 - pvalmin; if(pvalrange<=0) pvalrange=1e-6;
                    
                    score = ((fc - fcmin) / fcrange) * ((pval - pvalmin) / pvalrange);
                    print $0 "\t" score;
                }' "${TMP_DIR}/$bname.filtered" | sort -k11,11nr > "${TMP_DIR}/$bname.scored_peaks"

                KNEE=$(awk '{scores[NR]=$11} END {
                    N=NR;
                    if(N<3000) { print N; exit; }
                    y1=scores[1]; yN=scores[N];
                    A = y1 - yN; B = N - 1; C = yN - N * y1;
                    max_dist = -1; knee = N;
                    for(i=1; i<=N; i++) {
                        dist = A * i + B * scores[i] + C;
                        if(dist < 0) dist = -dist;
                        if(dist > max_dist) { max_dist = dist; knee = i; }
                    }
                    minkeep = int(N * 0.2);
                    if(minkeep < 5000) minkeep = 5000;
                    if(minkeep > N) minkeep = N;
                    if(knee < minkeep) knee = minkeep;
                    print knee;
                }' "${TMP_DIR}/$bname.scored_peaks")

                echo "    - $bname | Total: $N | Knee cut: $KNEE"
                head -n "$KNEE" "${TMP_DIR}/$bname.scored_peaks" >> "${TMP_DIR}/all_knee_peaks.narrowPeak"
            done

            grep "^chr" "${TMP_DIR}/all_knee_peaks.narrowPeak" | sort -k1,1 -k2,2n > "${TMP_DIR}/all_knee_sorted.narrowPeak"

            bedtools cluster -i "${TMP_DIR}/all_knee_sorted.narrowPeak" | \
                sort -k12,12n -k11,11nr | \
                awk '!seen[$12]++' | \
                cut -f1-10 > "${TMP_DIR}/union_knee_best.narrowPeak"

            intersectBed -a "${TMP_DIR}/union_knee_best.narrowPeak" -b "${TMP_DIR}/blacklist_slop.bed" -v > "${MACS2_DIR}/union_knee_final.narrowPeak"

            KNEE_UNION=$(wc -l < "${MACS2_DIR}/union_knee_final.narrowPeak")
            
            if [ "$KNEE_UNION" -ge "$TARGET_PEAKS" ]; then
                echo "  > Knee method yielded >= $TARGET_PEAKS peaks ($KNEE_UNION). Using Knee cutoffs directly!"
                cp "${MACS2_DIR}/union_knee_final.narrowPeak" "${MACS2_DIR}/union_final.narrowPeak"
            else
                echo "  > Knee method yielded $KNEE_UNION < $TARGET_PEAKS. Falling back to Proportional Scaled Score Quota..."
                RATIO=$(awk -v t="$TARGET_PEAKS" -v b="$UNION_BASE" 'BEGIN {print t/b}')
                for scored_file in "${TMP_DIR}"/*.scored_peaks; do
                    N=$(wc -l < "$scored_file")
                    QUOTA=$(awk -v n="$N" -v r="$RATIO" 'BEGIN {printf "%.0f", n * r}')
                    head -n "$QUOTA" "$scored_file" >> "${TMP_DIR}/all_quota_peaks.narrowPeak"
                done

                grep "^chr" "${TMP_DIR}/all_quota_peaks.narrowPeak" | sort -k1,1 -k2,2n > "${TMP_DIR}/all_quota_sorted.narrowPeak"
                
                bedtools cluster -i "${TMP_DIR}/all_quota_sorted.narrowPeak" | \
                    sort -k12,12n -k11,11nr | \
                    awk '!seen[$12]++' | \
                    cut -f1-10 > "${TMP_DIR}/union_quota_best.narrowPeak"
                    
                intersectBed -a "${TMP_DIR}/union_quota_best.narrowPeak" -b "${TMP_DIR}/blacklist_slop.bed" -v > "${MACS2_DIR}/union_final.narrowPeak"
                FINAL=$(wc -l < "${MACS2_DIR}/union_final.narrowPeak")
                echo "  > Proportional fallback successful! Final union peaks: $FINAL"
            fi
        fi
    else
        echo "  > Downsampling Disabled. Using baseline Cluster & Pick Max strategy."
        bedtools cluster -i "${TMP_DIR}/all_peaks_sorted.narrowPeak" | \
            sort -k11,11n -k8,8nr | \
            awk '!seen[$11]++' | \
            cut -f1-10 > "${TMP_DIR}/union_peaks_best.narrowPeak"
            
        intersectBed -a "${TMP_DIR}/union_peaks_best.narrowPeak" -b "${TMP_DIR}/blacklist_slop.bed" -v > "${MACS2_DIR}/union_final.narrowPeak"
        FINAL=$(wc -l < "${MACS2_DIR}/union_final.narrowPeak")
        echo "  > Final union peaks: $FINAL"
    fi
fi

if [ ! -s "${MACS2_DIR}/union_filter_negatives.bed" ]; then
    echo "  > Running chrombpnet prep nonpeaks..."
    chrombpnet prep nonpeaks \
        -g "$GENOME_FA" \
        -c "$CHROM_SIZES" \
        -p "${MACS2_DIR}/union_final.narrowPeak" \
        -o "${MACS2_DIR}/union_filter" \
        -fl "$FOLDS_JSON" \
        -br "$BLACKLIST" 
    [ -s "${MACS2_DIR}/union_filter_negatives.bed" ] || {
        echo "Error: chrombpnet prep nonpeaks did not create union_filter_negatives.bed" >&2
        exit 1
    }
else
    echo "  > [Info] Nonpeaks already prepared (${MACS2_DIR}/union_filter_negatives.bed). Skipping."
fi
echo "Step 2 Done."

# ================= Step 3: Training Bias Model =================
echo ">>> Step 3: Training Bias Model (Dynamic Device Allocation)"

BIAS_MODEL_PATH="$BIAS_DIR/global/models/bias.$EXT"
bias_marker="$BIAS_DIR/global/.training_failed"
if [[ -e $bias_marker || ! -s $BIAS_MODEL_PATH || ! -s $BIAS_DIR/global/evaluation/overall_report.pdf ]]; then
    if [[ -d $BIAS_DIR/global/models ]]; then
        echo "Incomplete bias run or different checkpoint format in $BIAS_DIR/global. Use a fresh output directory." >&2
        exit 1
    fi
    if [[ -z $BIAS_FRAGMENTS ]]; then
        echo "  > Merging, sorting and indexing fragments for the shared bias model..."
        BIAS_FRAGMENTS="$TMP_DIR/merged_all_fragments.tsv.gz"
        while read -r cluster frag_file || [[ -n "$cluster" ]]; do
            [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
            zcat -- "$frag_file" || exit 1
        done < "$INPUT_FILE" | \
            sort --parallel="$CPUS" -T "$TMP_DIR" -k1,1V -k2,2n | \
            bgzip -@ "$CPUS" > "$BIAS_FRAGMENTS"
        tabix -f -p bed "$BIAS_FRAGMENTS"
    fi
    BIAS_GPU=""
    while [ -z "$BIAS_GPU" ]; do
        mapfile -t free_gpus < <(get_hardware_free_gpus)
        if [ ${#free_gpus[@]} -gt 0 ]; then
            BIAS_GPU="${free_gpus[0]}"
        else
            echo "  > [Waiting] No free GPU found for Bias training. Retrying in 30s..."
            sleep 30
        fi
    done

    echo "  > Training global bias model using device: ${BIAS_GPU}"
    mkdir -p "$BIAS_DIR/global"
    rm -f "$bias_marker"
    touch "$bias_marker"
    
    CUDA_VISIBLE_DEVICES="${BIAS_GPU%cpu}" chrombpnet bias pipeline "${pipeline_options[@]}" \
        -ifrag "$BIAS_FRAGMENTS" \
        -d "ATAC" \
        -g "$GENOME_FA" \
        -c "$CHROM_SIZES" \
        -p "${MACS2_DIR}/all_peaks.narrowPeak" \
        -n "${MACS2_DIR}/union_filter_negatives.bed" \
        -fl "$FOLDS_JSON" \
        -b 0.5 \
        -o "$BIAS_DIR/global" \
        --tmpdir "$TMP_DIR"
    
    if [[ ! -s $BIAS_MODEL_PATH || ! -s $BIAS_DIR/global/evaluation/overall_report.pdf ]]; then
        echo "Bias pipeline did not create its model and report." >&2
        exit 1
    fi
    rm -f "$bias_marker"
else
    echo "  > Bias model found at $BIAS_MODEL_PATH. Skipping training."
fi

echo "Step 3 Done. Using Bias Model: $BIAS_MODEL_PATH"

# ================= Step 4: Training Cluster Models =================
echo ">>> Step 4: Training Cluster Models ($NUM_GPUS eligible devices)"

model_complete() {
    [[ -s $1/models/chrombpnet_nobias.$EXT && -s $1/evaluation/overall_report.pdf &&
       -s $1/auxiliary/filtered.peaks.bed ]]
}

declare -A gpu_pids
model_failure_markers=()
for gpu in "${ALL_GPUS[@]}"; do
    gpu_pids[$gpu]=""
done

while read -r cluster frag_file || [[ -n "$cluster" ]]; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    
    echo "Queuing Cluster: ${cluster}"
    peak_file="${MACS2_DIR}/${cluster}_peaks.narrowPeak"
    
    for fold in {0..4}; do
        current_out_dir="${MODEL_DIR}/${cluster}/fold_${fold}"
        current_tmp_dir="${TMP_DIR}/${cluster}_fold${fold}"
        mkdir -p "$current_out_dir" "$current_tmp_dir"
        
        failure_marker="${current_out_dir}/.training_failed"
        if [[ ! -e $failure_marker ]] && model_complete "$current_out_dir"; then
            echo "    Fold ${fold} for ${cluster} already finished. Skipping."
            continue
        fi
        if [[ -d $current_out_dir/models ]]; then
            echo "Incomplete run or different checkpoint format in $current_out_dir. Use a fresh output directory." >&2
            exit 1
        fi
        rm -f "$failure_marker"
        # A killed worker must also block cleanup, even if its report exists.
        touch "$failure_marker"
        model_failure_markers+=("$failure_marker")
        
        assigned_gpu=""
        while [ -z "$assigned_gpu" ]; do
            mapfile -t hardware_free_gpus < <(get_hardware_free_gpus)
        
            for gpu in "${hardware_free_gpus[@]}"; do
                pid=${gpu_pids[$gpu]}
                if [ -z "$pid" ] || ! kill -0 "$pid" 2>/dev/null; then
                    assigned_gpu=$gpu
                    break
                fi
            done
            
            if [ -z "$assigned_gpu" ]; then
                wait -n 2>/dev/null || sleep 10
            fi
        done
        
        echo "  > Assigned [${cluster} - Fold ${fold}] to device ${assigned_gpu}"
        
        (
            if CUDA_VISIBLE_DEVICES="${assigned_gpu%cpu}" chrombpnet pipeline "${pipeline_options[@]}" \
                    -ifrag "$frag_file" \
                    -d "ATAC" \
                    -g "$GENOME_FA" \
                    -c "$CHROM_SIZES" \
                    -p "$peak_file" \
                    -n "${MACS2_DIR}/union_filter_negatives.bed" \
                    -fl "${FOLDS_DIR}/fold_${fold}.json" \
                    -b "$BIAS_MODEL_PATH" \
                    -o "$current_out_dir" \
                    --tmpdir "$current_tmp_dir" \
                    > "${current_out_dir}/train.log" 2>&1; then
                if model_complete "$current_out_dir"; then
                    rm -f "$failure_marker"
                    echo "    [Done] ${cluster} - Fold ${fold} finished on device ${assigned_gpu}"
                else
                    printf '3\n' > "$failure_marker"
                    echo "    [Failed] ${cluster} - Fold ${fold} has incomplete output" >&2
                    exit 3
                fi
            else
                status=$?
                printf '%s\n' "$status" > "$failure_marker"
                echo "    [Failed] ${cluster} - Fold ${fold} failed on GPU ${assigned_gpu}; see ${current_out_dir}/train.log" >&2
                exit "$status"
            fi
        ) &
        
        gpu_pids[$assigned_gpu]=$!
        
    done
done < "$INPUT_FILE"

echo "  > All folds queued. Waiting for remaining background jobs to finish..."
wait || true

model_failures=0
for failure_marker in "${model_failure_markers[@]}"; do
    if [ -f "$failure_marker" ]; then
        model_failures=$((model_failures + 1))
    fi
done
if [ "$model_failures" -gt 0 ]; then
    echo "Error: $model_failures cluster model training job(s) failed." >&2
    exit 1
fi

if [[ $KEEP_INTERMEDIATES == false ]]; then
    echo ">>> Step 5: Checking all outputs before cleanup"
    python - "$EXT" "${clusters[@]}" <<'PY'
import hashlib
import os
from pathlib import Path
import sys
import uuid

ext, *clusters = sys.argv[1:]
root = Path.cwd()
removable = []


def local_file(path):
    return path.is_file() and path.resolve() == path


def check_run(run, bias=False):
    """Preflight every run, including previously completed folds, before deleting anything."""
    scores = run / "auxiliary/interpret_subsample"
    evaluation = run / "evaluation"
    required = [evaluation / "overall_report.pdf", scores / "modisco_results_profile_scores.h5"]
    if bias:
        required.append(run / f"models/bias.{ext}")
        if (scores / "bias.counts_scores.h5").exists():
            required.append(scores / "modisco_results_counts_scores.h5")
    else:
        required.extend([run / f"models/chrombpnet.{ext}", run / f"models/chrombpnet_nobias.{ext}",
                         run / "auxiliary/filtered.peaks.bed"])
    if (run / ".training_failed").exists():
        sys.exit(f"Cleanup cancelled: unsuccessful run in {run}")
    for path in required:
        if not local_file(path) or not path.stat().st_size:
            sys.exit(f"Cleanup cancelled: missing, empty or linked output: {path}")

    prefix = "bias" if bias else "chrombpnet_nobias"
    removable.extend(scores / f"{prefix}.{head}_scores.h5" for head in ("profile", "counts"))
    removable.append(evaluation / "bias_predictions.h5")
    if not bias:
        removable.append(evaluation / "chrombpnet_predictions.h5")


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            sha.update(block)
    return sha.digest()


def metadata(st):
    return st.st_size, st.st_mode, st.st_uid, st.st_gid


def unchanged(path, original):
    current = path.lstat()
    return (os.path.samestat(current, original) and current.st_mtime_ns == original.st_mtime_ns
            and metadata(current) == metadata(original))


def share_tracks(paths):
    if not all(local_file(p) for p in paths):
        return "skipped (missing or symlinked track)"
    before = [p.lstat() for p in paths]
    if not before[0].st_size or len({metadata(s) for s in before}) != 1:
        return "skipped (empty or mismatched metadata)"
    unique = {(s.st_dev, s.st_ino): p for s, p in zip(before, paths)}
    if len(unique) == 1:
        return "already shared"
    if len({digest(p) for p in unique.values()}) != 1:
        return "skipped (different SHA-256 digests)"
    source = paths[0]
    linked = 0
    for path, original in zip(paths[1:], before[1:]):
        if os.path.samestat(original, before[0]):
            continue
        if not unchanged(source, before[0]) or not unchanged(path, original):
            raise OSError("track changed during verification")
        temp = path.with_name(f".bigwig-{uuid.uuid4().hex}")
        os.link(source, temp, follow_symlinks=False)
        try:
            os.replace(temp, path)
        finally:
            temp.unlink(missing_ok=True)
        linked += 1
    return f"hard-linked {linked} identical copies"


check_run(root / "bias/global", bias=True)
groups = {}
for cluster in clusters:
    folds = [root / "models" / cluster / f"fold_{i}" for i in range(5)]
    for fold in folds:
        check_run(fold)
    groups[cluster] = [fold / "auxiliary/data_unstranded.bw" for fold in folds]

removed = 0
for path in removable:
    if local_file(path):
        path.unlink()
        removed += 1
print(f"Removed {removed} evaluation predictions and attribution inputs.")
for cluster, tracks in groups.items():
    try:
        print(f"BigWig [{cluster}]: {share_tracks(tracks)}")
    except OSError as error:
        print(f"Warning: BigWig linking incomplete for {cluster}: {error}", file=sys.stderr)
PY
    rm -rf -- "$TMP_DIR"
else
    echo "Skipping cleanup. Scratch directory: $TMP_DIR"
fi

echo "=================================================="
echo "All Pipeline Steps Finished Successfully!"
echo "=================================================="
