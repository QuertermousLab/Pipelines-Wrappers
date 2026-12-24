#!/usr/bin/env bash
# Exercise the real scheduler and cleanup with tiny stand-ins for analysis tools.
set -euo pipefail
wrapper=$(cd "$(dirname "$0")/.." && pwd)/chrombpnet.sh
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
mkdir bin folds
export PATH="$work/bin:$PATH"
for fold in {0..4}; do echo '{}' > "folds/fold_$fold.json"; done
printf 'chr1\t10\t20\n' | gzip > fragments.gz
printf 'A %s/fragments.gz\nB %s/fragments.gz\n' "$work" "$work" > inputs
for cmd in macs2 bedtools intersectBed sleep; do
    printf '#!/bin/bash\nexit 0\n' > "bin/$cmd"
done
printf '#!/bin/bash\ngzip\n' > bin/bgzip
printf '#!/bin/bash\ntouch "$4.tbi"\n' > bin/tabix
cat > bin/chrombpnet <<'MOCK'
#!/bin/bash
set -eu
if [[ $2 == --help ]]; then echo --tomtom-workers; exit; fi
while (( $# )); do
    case $1 in
        -o) out=$2 ;;
        -ifrag) [[ -s $2 ]] ;;
        --tmpdir) echo scratch > "$2/test.tmp" ;;
        --engine) case $2 in pytorch) ext=pt ;; tensorflow-old) ext=h5 ;; *) ext=keras ;; esac ;;
    esac
    shift
done
echo "$out" >> calls
mkdir -p "$out"/{models,evaluation/modisco_profile,auxiliary/interpret_subsample}
cd "$out"
scores=auxiliary/interpret_subsample
echo pdf > evaluation/overall_report.pdf
echo html > evaluation/modisco_profile/motifs.html
echo bias > evaluation/bias_predictions.h5
echo motif > "$scores/modisco_results_profile_scores.h5"
echo track > auxiliary/data_unstranded.bw
if [[ $out == */bias/global ]]; then
    prefix=bias
    echo motif > "$scores/modisco_results_counts_scores.h5"
else
    prefix=chrombpnet_nobias
    echo model > "models/chrombpnet.$ext"
    echo peaks > auxiliary/filtered.peaks.bed
    echo signal > evaluation/chrombpnet_predictions.h5
    echo cad > evaluation/CAD.variant_predictions.h5
fi
echo model > "models/$prefix.$ext"
for head in profile counts; do echo raw > "$scores/$prefix.${head}_scores.h5"; done
if [[ $out == */bias/global && $MODE == bias_failure ]]; then exit 5; fi
if [[ $out == */B/fold_4 ]]; then
    case ${MODE:-} in
        failure) exit 4 ;;
        incomplete) rm evaluation/overall_report.pdf ;;
        missing_motif) rm "$scores/modisco_results_profile_scores.h5" ;;
        different) echo other > auxiliary/data_unstranded.bw ;;
        linked) ln -sf ../evaluation/overall_report.pdf auxiliary/data_unstranded.bw ;;
    esac
fi
MOCK
chmod +x bin/*

run() {
    bash "$wrapper" --device cpu --engine "${ENGINE:-jax}" -j 1 -i ../inputs \
        -g ../inputs -c ../inputs -l ../inputs -f ../folds/fold_0.json -d ../folds "$@"
}
fixture() {
    export MODE=$1
    echo "Testing $MODE"
    cd "$work"
    mkdir "$MODE"
    cd "$MODE"
    mkdir macs2 tmp
    for peak in A_peaks B_peaks all_peaks union_final; do echo peak > "macs2/$peak.narrowPeak"; done
    echo neg > macs2/union_filter_negatives.bed
    cp ../fragments.gz tmp/merged_all_fragments.tsv.gz
}
first=models/A/fold_0
bw=auxiliary/data_unstranded.bw
scores=auxiliary/interpret_subsample
assert_untouched() {
    [[ -s bias/global/evaluation/bias_predictions.h5 && -s $first/evaluation/chrombpnet_predictions.h5 ]]
    [[ -s $first/$scores/chrombpnet_nobias.profile_scores.h5 ]]
    [[ ! $first/$bw -ef models/A/fold_1/$bw ]]
    compgen -G 'tmp/chrombpnet.*/merged_all_fragments.tsv.gz' >/dev/null
}

fixture success
run
[[ $(wc -l < calls) == 11 && $(ls -A tmp) == merged_all_fragments.tsv.gz ]]
cmp tmp/merged_all_fragments.tsv.gz ../fragments.gz
[[ -s bias/global/models/bias.keras && -s bias/global/evaluation/overall_report.pdf ]]
[[ -s bias/global/$scores/modisco_results_counts_scores.h5 && -s bias/global/$bw ]]
[[ ! -e bias/global/evaluation/bias_predictions.h5 ]]
for head in profile counts; do [[ ! -e bias/global/$scores/bias.${head}_scores.h5 ]]; done
for dir in models/{A,B}/fold_{0..4}; do
    [[ -s $dir/models/chrombpnet.keras && -s $dir/models/chrombpnet_nobias.keras ]]
    [[ -s $dir/auxiliary/filtered.peaks.bed && -s $dir/evaluation/overall_report.pdf ]]
    [[ -s $dir/$scores/modisco_results_profile_scores.h5 && -s $dir/evaluation/modisco_profile/motifs.html ]]
    [[ -s $dir/evaluation/CAD.variant_predictions.h5 && $dir/$bw -ef ${dir%/*}/fold_0/$bw ]]
    [[ ! -e $dir/evaluation/bias_predictions.h5 && ! -e $dir/evaluation/chrombpnet_predictions.h5 ]]
    for head in profile counts; do [[ ! -e $dir/$scores/chrombpnet_nobias.${head}_scores.h5 ]]; done
done
[[ ! $first/$bw -ef models/B/fold_0/$bw && ! $first/$bw -ef bias/global/$bw ]]
run
[[ $(wc -l < calls) == 11 ]]

fixture bias_failure
if run || run; then echo "Unexpected success after bias failure"; exit 1; fi
[[ $(wc -l < calls) == 1 && -s bias/global/evaluation/bias_predictions.h5 ]]
[[ -s bias/global/$scores/bias.counts_scores.h5 && -e bias/global/.training_failed ]]

for scenario in failure incomplete missing_motif; do
    fixture "$scenario"
    if run; then echo "Unexpected success: $scenario"; exit 1; fi
    assert_untouched
    if run; then echo "Unexpected resume: $scenario"; exit 1; fi
    assert_untouched
done
fixture keep
ENGINE=pytorch run --keep-intermediates
assert_untouched
ENGINE=pytorch run
[[ -s $first/models/chrombpnet.pt && ! -e $first/evaluation/bias_predictions.h5 ]]
for scenario in different linked; do
    fixture "$scenario"
    ENGINE=tensorflow-old run -b tmp/merged_all_fragments.tsv.gz
    cmp tmp/merged_all_fragments.tsv.gz ../fragments.gz
    [[ -s $first/models/chrombpnet_nobias.h5 && $first/$bw -ef models/A/fold_4/$bw ]]
    [[ ! models/B/fold_0/$bw -ef models/B/fold_1/$bw ]]
done
[[ -L models/B/fold_4/$bw ]]

fixture unsupported
cat > sitecustomize.py <<'PY'
import os

def unsupported(*args, **kwargs):
    raise OSError("hard links unsupported")

os.link = unsupported
PY
PYTHONPATH="$PWD" ENGINE=tensorflow run > run.log 2>&1
grep -q 'hard links unsupported' run.log
for dir in models/{A,B}/fold_{0..4}; do
    [[ $(cat "$dir/$bw") == track && ! -e $dir/evaluation/bias_predictions.h5 ]]
done
[[ ! $first/$bw -ef models/A/fold_1/$bw ]]
echo "ChromBPNet cleanup tests passed."
