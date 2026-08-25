#!/bin/bash
set -Eeo pipefail

# ================= Default Configuration =================
# Genome Paths
DEFAULT_GENOME_FA="/home/quanyiz/genome/hg38/hg38.fa"
DEFAULT_CHROM_SIZES="/home/quanyiz/genome/hg38/hg38.chrom.sizes"
DEFAULT_BLACKLIST="/home/quanyiz/genome/hg38/hg38-blacklist.v2.bed"

# Folds Paths
DEFAULT_FOLDS_JSON="/home/quanyiz/genome/bias_models/folds/fold_0.json"
DEFAULT_FOLDS_DIR="/home/quanyiz/genome/bias_models/folds"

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
TARGET_PEAKS=300000

# ================= Helper Functions =================
usage() {
    echo "Usage: $0 -i <input_list.txt> [options]"
    echo ""
    echo "Required:"
    echo "  -i  Input file (2 columns: ClusterName FragmentPath)"
    echo ""
    echo "Options:"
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
while getopts "i:g:c:l:f:d:b:st:h" opt; do
    case "$opt" in
        i) INPUT_FILE="$OPTARG" ;;
        g) GENOME_FA="$OPTARG" ;;
        c) CHROM_SIZES="$OPTARG" ;;
        l) BLACKLIST="$OPTARG" ;;
        f) FOLDS_JSON="$OPTARG" ;;
        d) FOLDS_DIR="$OPTARG" ;;
        b) BIAS_FRAGMENTS="$OPTARG" ;;
        s) ENABLE_DOWNSAMPLE=true ;;
        t) TARGET_PEAKS="$OPTARG" ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done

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
for program in macs2 bedtools intersectBed chrombpnet sort; do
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

input_rows=0
input_errors=0
while read -r cluster frag_file; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    input_rows=$((input_rows + 1))
    if [[ ! "$cluster" =~ ^[A-Za-z0-9_.-]+$ ]]; then
        echo "Error: Invalid cluster name '$cluster'; use letters, digits, dot, underscore, or hyphen" >&2
        input_errors=$((input_errors + 1))
    fi
    if [ ! -f "$frag_file" ]; then
        echo "Error: Fragment file not found for $cluster: $frag_file" >&2
        input_errors=$((input_errors + 1))
    fi
done < "$INPUT_FILE"
[ "$input_rows" -gt 0 ] || { echo "Error: Input list has no data rows" >&2; exit 1; }
[ "$input_errors" -eq 0 ] || exit 1

# ================= GPU Detection & Management =================
echo "================================================"
echo ">>> Detecting Available GPUs"
if ! command -v nvidia-smi &> /dev/null; then
    echo "Error: nvidia-smi not found. Cannot detect GPUs."
    exit 1
fi

FREE_MEM_THRESHOLD=2000 

get_hardware_free_gpus() {
    nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits | \
    awk -v thresh="$FREE_MEM_THRESHOLD" -F', ' '$2 < thresh {print $1}'
}

mapfile -t ALL_GPUS < <(nvidia-smi --query-gpu=index --format=csv,noheader)
NUM_GPUS=${#ALL_GPUS[@]}

if [ "$NUM_GPUS" -eq 0 ]; then
    echo "Error: No GPUs available on this system."
    exit 1
fi
echo "Detected $NUM_GPUS total GPU(s) on the system."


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
echo "Available GPUs:  $NUM_GPUS"
echo "================================================"

# Setup Directory Structure
BASE_DIR=$(pwd)
OUT_DIR="${BASE_DIR}"
MACS2_DIR="${OUT_DIR}/macs2"
BIAS_DIR="${OUT_DIR}/bias"
MODEL_DIR="${OUT_DIR}/models"
TMP_DIR="${OUT_DIR}/tmp"

mkdir -p "$MACS2_DIR" "$BIAS_DIR" "$MODEL_DIR" "$TMP_DIR"
export TMPDIR="${OUT_DIR}/tmp"
export TEMP="${OUT_DIR}/tmp"
export TMP="${OUT_DIR}/tmp"

# ================= Step 1: MACS2 Callpeak =================
echo ">>> Step 1: Running MACS2 Callpeak (CPU Mode)"

peak_pids=()
peak_clusters=()

while read -r cluster frag_file || [[ -n "$cluster" ]]; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    
    echo "  > Calling peaks for ${cluster}..."
    
    if [ -s "${MACS2_DIR}/${cluster}_peaks.narrowPeak" ]; then
        echo "    [Info] Output exists, skipping MACS2."
        continue
    fi

    macs2 callpeak \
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

peak_failures=0
for index in "${!peak_pids[@]}"; do
    if ! wait "${peak_pids[index]}"; then
        echo "Error: MACS2 failed for ${peak_clusters[index]}; see ${MACS2_DIR}/${peak_clusters[index]}.macs2.log" >&2
        peak_failures=$((peak_failures + 1))
    fi
done
[ "$peak_failures" -eq 0 ] || exit 1
while read -r cluster frag_file; do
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
            rm -f "${TMP_DIR}"/*.scored_peaks
            rm -f "${TMP_DIR}/all_knee_peaks.narrowPeak"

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
                rm -f "${TMP_DIR}/all_quota_peaks.narrowPeak"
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
echo ">>> Step 3: Training Bias Model (Dynamic GPU Allocation)"

if [[ -z "$BIAS_FRAGMENTS" ]]; then
    echo "  [Info] No bias fragments file provided (-b). Automatically merging from input list..."
    MERGED_FRAG="${TMP_DIR}/merged_all_fragments.tsv.gz"
    awk 'NF >= 2 && $1 !~ /^#/ {print $2}' "$INPUT_FILE" > "${TMP_DIR}/frag_list.txt"
    
    echo "  > Merging, Sorting, and Compressing fragments (This may take a while)..."
    xargs zcat < "${TMP_DIR}/frag_list.txt" | \
    sort -T "$TMP_DIR" -k1,1V -k2,2n | \
    bgzip > "$MERGED_FRAG"
    
    echo "  > Indexing merged fragments..."
    tabix -p bed "$MERGED_FRAG"
    
    BIAS_FRAGMENTS="$MERGED_FRAG"
    echo "  > Merged file created at: $BIAS_FRAGMENTS"
fi

if [ ! -f "$BIAS_FRAGMENTS" ]; then
    echo "  [Error] Bias fragments file not found: $BIAS_FRAGMENTS"
    exit 1
fi

BIAS_MODEL_PATH=""
if [ -s "${BIAS_DIR}/global/models/bias.h5" ]; then
    BIAS_MODEL_PATH="${BIAS_DIR}/global/models/bias.h5"
elif [ -s "${BIAS_DIR}/global_bias_models_bias.h5" ]; then
    BIAS_MODEL_PATH="${BIAS_DIR}/global_bias_models_bias.h5"
fi

if [ -z "$BIAS_MODEL_PATH" ]; then
    BIAS_GPU=""
    while [ -z "$BIAS_GPU" ]; do
        free_gpus=($(get_hardware_free_gpus))
        if [ ${#free_gpus[@]} -gt 0 ]; then
            BIAS_GPU="${free_gpus[0]}"
        else
            echo "  > [Waiting] No free GPU found for Bias training. Retrying in 30s..."
            sleep 30
        fi
    done

    echo "  > Training global bias model using actual free GPU: ${BIAS_GPU}"
    
    CUDA_VISIBLE_DEVICES=$BIAS_GPU chrombpnet bias pipeline \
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
    
    if [ -s "${BIAS_DIR}/global/models/bias.h5" ]; then
        BIAS_MODEL_PATH="${BIAS_DIR}/global/models/bias.h5"
    elif [ -s "${BIAS_DIR}/global_bias_models_bias.h5" ]; then
        BIAS_MODEL_PATH="${BIAS_DIR}/global_bias_models_bias.h5"
    else
        echo "Error: Bias model training failed."
        exit 1
    fi
else
    echo "  > Bias model found at $BIAS_MODEL_PATH. Skipping training."
fi

echo "Step 3 Done. Using Bias Model: $BIAS_MODEL_PATH"

# ================= Step 4: Training Cluster Models =================
echo ">>> Step 4: Training Cluster Models (Parallel on $NUM_GPUS GPUs)"

declare -A gpu_pids
model_failure_markers=()
for gpu in "${ALL_GPUS[@]}"; do
    gpu_pids[$gpu]=""
done

while read -r cluster frag_file; do
    [[ -z "$cluster" || "$cluster" =~ ^# ]] && continue
    
    echo "Queuing Cluster: ${cluster}"
    peak_file="${MACS2_DIR}/${cluster}_peaks.narrowPeak"
    
    for fold in {0..4}; do
        current_out_dir="${MODEL_DIR}/${cluster}/fold_${fold}"
        current_tmp_dir="${TMP_DIR}/${cluster}_fold${fold}"
        mkdir -p "$current_out_dir" "$current_tmp_dir"
        
        if [ -s "${current_out_dir}/models/chrombpnet_nobias.h5" ]; then
            echo "    Fold ${fold} for ${cluster} already finished. Skipping."
            continue
        fi
        failure_marker="${current_out_dir}/.training_failed"
        rm -f "$failure_marker"
        model_failure_markers+=("$failure_marker")
        
        assigned_gpu=""
        while [ -z "$assigned_gpu" ]; do
            hardware_free_gpus=($(get_hardware_free_gpus))
        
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
        
        echo "  > Assigned [${cluster} - Fold ${fold}] to currently available GPU ${assigned_gpu}"
        
        (
            if CUDA_VISIBLE_DEVICES="$assigned_gpu" chrombpnet pipeline \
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
                if [ -s "${current_out_dir}/models/chrombpnet_nobias.h5" ]; then
                    echo "    [Done] ${cluster} - Fold ${fold} finished on GPU ${assigned_gpu}"
                else
                    printf '3\n' > "$failure_marker"
                    echo "    [Failed] ${cluster} - Fold ${fold} returned success but its model is missing" >&2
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

echo "=================================================="
echo "All Pipeline Steps Finished Successfully!"
echo "=================================================="
