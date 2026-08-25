#!/usr/bin/env bash
set -Eeuo pipefail

guide_file=""
adapter=""
prefix=""
threads=12

usage() {
    cat <<'EOF'
Usage: CRISPRlib.sh -s GUIDES.tsv|csv [options] READS.fastq[.gz]

Build a Bowtie1 index from a guide table, extract guide-length reads, align
with zero mismatches, and report per-guide abundance and library distribution.

Required:
  -s FILE   Guide library in TSV or CSV format. The guide sequence column is
            detected automatically from names such as protospacer, guide,
            sgRNA, spacer, sequence, or from DNA-like column contents.

Options:
  -a SEQ    5' adapter immediately before the guide. When supplied, reads
            without the adapter are discarded. When omitted, guides are
            extracted from the beginning of each read.
  -p STR    Output prefix. A trailing underscore is recommended.
  -n INT    Threads (default: 12).
  -h        Show this help message.

Guide sequences must contain only A/C/G/T (U is converted to T), be 15-30 nt,
have one common length, and be unique. Alignment is forward-strand, end-to-end,
and exact (Bowtie1 -v 0).
EOF
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

prepare_guides() {
    local input_file=$1 normalized_file=$2 fasta_file=$3 info_file=$4
    python3 - "$input_file" "$normalized_file" "$fasta_file" "$info_file" <<'PY'
import csv
import os
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

input_arg, normalized_arg, fasta_arg, info_arg = sys.argv[1:]
input_path = Path(input_arg)
normalized_path = Path(normalized_arg)
fasta_path = Path(fasta_arg)
info_path = Path(info_arg)


def fail(message):
    raise SystemExit(f"Guide table error: {message}")


def normalized_header(value):
    return re.sub(r"[^a-z0-9]+", "", value.strip().lower())


def sequence_header_rank(value):
    name = normalized_header(value)
    exact = {
        "guidesequence": 0,
        "sgrnasequence": 1,
        "protospacersequence": 2,
        "protospacer": 3,
        "proposersequence": 4,
        "proposer": 5,
        "spacersequence": 6,
        "spacer": 7,
        "targetsequence": 8,
        "oligosequence": 9,
        "sequence": 10,
        "seq": 11,
        "guide": 12,
        "sgrna": 13,
    }
    if name in exact:
        return exact[name]
    if "protospacer" in name:
        return 20
    if "proposer" in name:
        return 21
    if any(token in name for token in ("guide", "sgrna", "spacer", "target", "oligo")) \
            and any(token in name for token in ("sequence", "seq", "20nt")):
        return 22
    return None


def id_header_rank(value):
    name = normalized_header(value)
    exact = {
        "guideid": 0,
        "sgrnaid": 1,
        "guidename": 2,
        "sgrnaname": 3,
        "oligoid": 4,
        "name": 5,
        "id": 6,
        "guide": 7,
        "sgrna": 8,
    }
    if name in exact:
        return exact[name]
    if any(token in name for token in ("guide", "sgrna", "oligo")) \
            and any(token in name for token in ("id", "name", "label")):
        return 20
    return None


def clean_sequence(value):
    return re.sub(r"[\s-]+", "", value).upper().replace("U", "T")


def is_guide_sequence(value):
    sequence = clean_sequence(value)
    return 15 <= len(sequence) <= 30 and re.fullmatch(r"[ACGT]+", sequence) is not None


def column_profile(rows, column):
    values = [row[column].strip() for _, row in rows if row[column].strip()]
    if not values:
        return (0.0, 0.0, 0, -100.0)
    valid = [clean_sequence(value) for value in values if is_guide_sequence(value)]
    if not valid:
        return (0.0, 0.0, 0, -100.0)
    lengths = Counter(map(len, valid))
    consistency = max(lengths.values()) / len(valid)
    median_length = statistics.median(map(len, valid))
    return (len(valid) / len(values), consistency, len(valid), -abs(median_length - 20))


with input_path.open("r", encoding="utf-8-sig", newline="") as handle:
    sample = handle.read(65536)
    handle.seek(0)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        delimiter = dialect.delimiter
    except csv.Error:
        if input_path.suffix.lower() in {".tsv", ".tab"}:
            delimiter = "\t"
        elif input_path.suffix.lower() == ".csv":
            delimiter = ","
        else:
            fail("could not detect a comma or tab delimiter")

    reader = csv.reader(handle, delimiter=delimiter)
    raw_rows = []
    for record in reader:
        cells = [cell.strip() for cell in record]
        if not any(cells):
            continue
        first_value = next((cell for cell in cells if cell), "")
        if first_value.startswith("#"):
            continue
        raw_rows.append((reader.line_num, cells))

if not raw_rows:
    fail("the file has no data rows")

column_count = max(len(row) for _, row in raw_rows)
raw_rows = [(line, row + [""] * (column_count - len(row))) for line, row in raw_rows]
first_row = raw_rows[0][1]
named_sequence_header = any(sequence_header_rank(value) is not None for value in first_row)
has_header = named_sequence_header

if not has_header and len(raw_rows) > 1:
    tail = raw_rows[1:]
    tail_profiles = [column_profile(tail, column) for column in range(column_count)]
    best_tail_column = max(range(column_count), key=lambda column: tail_profiles[column])
    best_tail_profile = tail_profiles[best_tail_column]
    if best_tail_profile[0] >= 0.8 and not is_guide_sequence(first_row[best_tail_column]):
        has_header = True

if has_header:
    headers = first_row
    data_rows = raw_rows[1:]
else:
    headers = [f"column_{column + 1}" for column in range(column_count)]
    data_rows = raw_rows

if not data_rows:
    fail("the file contains a header but no guide rows")

named_sequence_columns = []
for column, header in enumerate(headers):
    rank = sequence_header_rank(header)
    profile = column_profile(data_rows, column)
    if rank is not None and profile[2] > 0:
        named_sequence_columns.append((rank, -profile[0], column))

if named_sequence_columns:
    sequence_column = min(named_sequence_columns)[2]
else:
    profiles = [column_profile(data_rows, column) for column in range(column_count)]
    sequence_column = max(range(column_count), key=lambda column: profiles[column])
    if profiles[sequence_column][0] < 0.8:
        fail("no column contains guide-like DNA sequences in at least 80% of its non-empty rows")

named_id_columns = []
for column, header in enumerate(headers):
    rank = id_header_rank(header)
    if column != sequence_column and rank is not None:
        named_id_columns.append((rank, column))

id_column = min(named_id_columns)[1] if named_id_columns else None
if id_column is None:
    for column in range(column_count):
        if column == sequence_column or column_profile(data_rows, column)[0] >= 0.8:
            continue
        values = [row[column].strip() for _, row in data_rows]
        nonempty = [value for value in values if value]
        if nonempty and len(nonempty) == len(set(nonempty)):
            id_column = column
            break

guides = []
seen_sequences = {}
used_ids = set()
for input_order, (source_line, row) in enumerate(data_rows, start=1):
    if not any(cell.strip() for cell in row):
        continue
    sequence = clean_sequence(row[sequence_column])
    if not re.fullmatch(r"[ACGT]+", sequence):
        fail(f"line {source_line}: invalid guide sequence {row[sequence_column]!r}; only A/C/G/T/U are allowed")
    if not 15 <= len(sequence) <= 30:
        fail(f"line {source_line}: guide length {len(sequence)} is outside 15-30 nt")
    if sequence in seen_sequences:
        fail(
            f"line {source_line}: duplicate guide sequence also present on line "
            f"{seen_sequences[sequence]}; exact-match reads cannot be assigned uniquely"
        )
    seen_sequences[sequence] = source_line

    original_id = row[id_column].strip() if id_column is not None else ""
    original_id = re.sub(r"\s+", " ", original_id).strip()
    if not original_id:
        original_id = f"guide_{input_order}"
    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", original_id).strip("._-")
    safe_id = safe_id or f"guide_{input_order}"
    safe_id = safe_id[:180]
    base_id = safe_id
    suffix_number = 2
    while safe_id in used_ids:
        suffix = f"_{suffix_number}"
        safe_id = base_id[: 180 - len(suffix)] + suffix
        suffix_number += 1
    used_ids.add(safe_id)
    guides.append(
        {
            "guide_id": safe_id,
            "original_id": original_id,
            "sequence": sequence,
            "source_row": source_line,
            "input_order": input_order,
        }
    )

guide_lengths = sorted({len(guide["sequence"]) for guide in guides})
if len(guide_lengths) != 1:
    fail(
        "guide sequences do not have one common length: "
        + ", ".join(map(str, guide_lengths))
        + "; a single FASTQ extraction length would be ambiguous"
    )


def atomic_text_writer(path, write_function):
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    with temporary.open("w", encoding="utf-8", newline="") as output:
        write_function(output)
    os.replace(temporary, path)


def write_normalized(output):
    writer = csv.DictWriter(
        output,
        fieldnames=["guide_id", "original_id", "sequence", "source_row", "input_order"],
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(guides)


def write_fasta(output):
    for guide in guides:
        output.write(f">{guide['guide_id']}\n{guide['sequence']}\n")


information = [
    ("guide_file", str(input_path.resolve())),
    ("delimiter", "tab" if delimiter == "\t" else "comma"),
    ("header_detected", str(has_header).lower()),
    ("guide_sequence_column", headers[sequence_column] if has_header else f"column_{sequence_column + 1}"),
    ("guide_id_column", headers[id_column] if has_header and id_column is not None else (f"column_{id_column + 1}" if id_column is not None else "generated")),
    ("guide_count", str(len(guides))),
    ("guide_length", str(guide_lengths[0])),
]


def write_information(output):
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(["key", "value"])
    writer.writerows(information)


atomic_text_writer(normalized_path, write_normalized)
atomic_text_writer(fasta_path, write_fasta)
atomic_text_writer(info_path, write_information)

print(
    f"Detected guides: count={len(guides)} length={guide_lengths[0]} "
    f"sequence_column={information[3][1]!r} id_column={information[4][1]!r} "
    f"delimiter={information[1][1]} header={information[2][1]}"
)
PY
}

summarize_counts() {
    local normalized_file=$1 idxstats_file=$2 counts_file=$3 table_file=$4 detailed_file=$5 summary_file=$6
    python3 - "$normalized_file" "$idxstats_file" "$counts_file" "$table_file" "$detailed_file" "$summary_file" <<'PY'
import csv
import math
import os
import statistics
import sys
from pathlib import Path

normalized_arg, idxstats_arg, counts_arg, table_arg, detailed_arg, summary_arg = sys.argv[1:]

with Path(normalized_arg).open(newline="") as handle:
    guides = list(csv.DictReader(handle, delimiter="\t"))

counts = {guide["guide_id"]: 0 for guide in guides}
with Path(idxstats_arg).open() as handle:
    for line in handle:
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 4 and fields[0] in counts:
            counts[fields[0]] = int(fields[2])

ranked = sorted(guides, key=lambda guide: (-counts[guide["guide_id"]], int(guide["input_order"])))
guide_total = len(ranked)
matched_reads = sum(counts.values())
group_size = max(1, math.ceil(guide_total * 0.10))


def atomic_writer(path, fieldnames, rows):
    destination = Path(path)
    temporary = destination.with_name(destination.name + f".tmp.{os.getpid()}")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, destination)


def atomic_plain_writer(path, rows):
    destination = Path(path)
    temporary = destination.with_name(destination.name + f".tmp.{os.getpid()}")
    with temporary.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)
    os.replace(temporary, destination)


count_rows = []
for rank, guide in enumerate(ranked, start=1):
    count = counts[guide["guide_id"]]
    fraction = count / matched_reads if matched_reads else 0.0
    abundance_percentile = 100.0 if guide_total == 1 else 100.0 * (guide_total - rank) / (guide_total - 1)
    if rank <= group_size:
        abundance_group = "top_10_percent"
    elif rank > guide_total - group_size:
        abundance_group = "bottom_10_percent"
    else:
        abundance_group = "middle_80_percent"
    count_rows.append(
        {
            "guide_id": guide["guide_id"],
            "count": count,
            "original_id": guide["original_id"],
            "sequence": guide["sequence"],
            "fraction": f"{fraction:.10g}",
            "reads_per_million": f"{fraction * 1_000_000:.10g}",
            "rank": rank,
            "abundance_percentile": f"{abundance_percentile:.6g}",
            "abundance_group": abundance_group,
            "input_order": guide["input_order"],
        }
    )

count_fields = [
    "guide_id", "count", "original_id", "sequence", "fraction",
    "reads_per_million", "rank", "abundance_percentile",
    "abundance_group", "input_order",
]
atomic_writer(detailed_arg, count_fields, count_rows)

compatibility_counts = [
    (guide["guide_id"], counts[guide["guide_id"]])
    for guide in guides if counts[guide["guide_id"]] > 0
]
atomic_plain_writer(counts_arg, compatibility_counts)

compatibility_table = [
    (guide["guide_id"], guide["sequence"], counts[guide["guide_id"]])
    for guide in sorted(guides, key=lambda item: item["guide_id"])
    if counts[guide["guide_id"]] > 0
]
atomic_plain_writer(table_arg, compatibility_table)

abundances = sorted(counts.values())


def quantile(values, probability):
    if len(values) == 1:
        return float(values[0])
    position = (len(values) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return float(values[lower])
    return values[lower] + (values[upper] - values[lower]) * (position - lower)


top_sum = sum(row["count"] for row in count_rows[:group_size])
bottom_sum = sum(row["count"] for row in count_rows[-group_size:])
if bottom_sum:
    top_bottom_ratio = f"{top_sum / bottom_sum:.10g}"
elif top_sum:
    top_bottom_ratio = "Inf"
else:
    top_bottom_ratio = "NA"

if matched_reads:
    gini_numerator = sum((2 * index - guide_total - 1) * value for index, value in enumerate(abundances, start=1))
    gini = gini_numerator / (guide_total * matched_reads)
else:
    gini = 0.0

guides_with_reads = sum(value > 0 for value in abundances)
summary_rows = [
    {"metric": "guide_count", "value": guide_total},
    {"metric": "matched_reads", "value": matched_reads},
    {"metric": "guides_with_reads", "value": guides_with_reads},
    {"metric": "zero_count_guides", "value": guide_total - guides_with_reads},
    {"metric": "library_coverage_fraction", "value": f"{guides_with_reads / guide_total:.10g}"},
    {"metric": "minimum_guide_count", "value": min(abundances)},
    {"metric": "p10_guide_count", "value": f"{quantile(abundances, 0.10):.10g}"},
    {"metric": "median_guide_count", "value": f"{statistics.median(abundances):.10g}"},
    {"metric": "p90_guide_count", "value": f"{quantile(abundances, 0.90):.10g}"},
    {"metric": "maximum_guide_count", "value": max(abundances)},
    {"metric": "gini_coefficient", "value": f"{gini:.10g}"},
    {"metric": "top_10_percent_guide_count", "value": group_size},
    {"metric": "top_10_percent_reads", "value": top_sum},
    {"metric": "bottom_10_percent_guide_count", "value": group_size},
    {"metric": "bottom_10_percent_reads", "value": bottom_sum},
    {"metric": "top10_bottom10_read_ratio", "value": top_bottom_ratio},
]
atomic_writer(summary_arg, ["metric", "value"], summary_rows)

print(
    f"Guide distribution: matched_reads={matched_reads} guides_with_reads="
    f"{guides_with_reads}/{guide_total} top10_reads={top_sum} "
    f"bottom10_reads={bottom_sum} top10/bottom10={top_bottom_ratio}"
)
PY
}

while getopts ":s:a:n:p:h" option; do
    case "$option" in
        s) guide_file=$OPTARG ;;
        a) adapter=$OPTARG ;;
        n) threads=$OPTARG ;;
        p) prefix=$OPTARG ;;
        h) usage; exit 0 ;;
        :) die "Option -$OPTARG requires a value" ;;
        \?) die "Unknown option: -$OPTARG" ;;
    esac
done
shift $((OPTIND - 1))

[ -n "$guide_file" ] || die "-s <guide TSV/CSV> is required"
[ "$#" -eq 1 ] || die "Exactly one FASTQ file is required"
fastq_input=$1
[ -f "$guide_file" ] || die "Guide file not found: $guide_file"
[ -f "$fastq_input" ] || die "FASTQ file not found: $fastq_input"
case "$threads" in
    ''|*[!0-9]*|0) die "-n must be a positive integer: $threads" ;;
esac

for program in python3 cutadapt bowtie bowtie-build samtools; do
    command -v "$program" >/dev/null 2>&1 || die "$program not found in PATH"
done

if [ -z "$prefix" ]; then
    filename=${fastq_input##*/}
    filename=${filename%.gz}
    filename=${filename%.fastq}
    filename=${filename%.fq}
    prefix="${filename}_"
    echo "No -p prefix given; using: $prefix"
fi
[ -d "$(dirname -- "$prefix")" ] || die "Output directory does not exist: $(dirname -- "$prefix")"

normalized_file="${prefix}guides.normalized.tsv"
info_file="${prefix}library_info.tsv"
reference_fasta="${prefix}ref.fa"
index_prefix="${prefix}ref_index"
trimmed_fastq="${prefix}tr.fq.gz"
sam_file="${prefix}sam"
bam_file="${prefix}bam"
sorted_bam="${prefix}srt.bam"
idxstats_file="${prefix}idxstats.tsv"
counts_file="${prefix}counts.tsv"
table_file="${prefix}table.tsv"
detailed_file="${prefix}guide_counts.tsv"
distribution_file="${prefix}distribution.tsv"
log_file="${prefix}log"

: > "$log_file"
prepare_guides "$guide_file" "$normalized_file" "$reference_fasta" "$info_file" | tee -a "$log_file"
guide_length=$(awk -F '\t' '$1 == "guide_length" {print $2}' "$info_file")
[ -n "$guide_length" ] || die "Could not determine guide length"

echo "Building Bowtie1 index..." | tee -a "$log_file"
bowtie-build --quiet "$reference_fasta" "$index_prefix" >> "$log_file" 2>&1

cutadapt_args=(-j "$threads" -l "$guide_length" -m "$guide_length" -M "$guide_length" --max-n 0)
if [ -n "$adapter" ]; then
    cutadapt_args+=(-g "$adapter" --discard-untrimmed)
    echo "Extracting ${guide_length}-nt guides following adapter: $adapter" | tee -a "$log_file"
else
    echo "No adapter supplied; extracting the first ${guide_length} nt from each read" | tee -a "$log_file"
fi
cutadapt "${cutadapt_args[@]}" -o "$trimmed_fastq" "$fastq_input" 2>&1 | tee -a "$log_file"

echo "Aligning guides with Bowtie1 (forward strand, zero mismatches)..." | tee -a "$log_file"
bowtie -q -v 0 -m 1 --best --strata --norc -p "$threads" --no-unal -S \
    "$index_prefix" "$trimmed_fastq" "$sam_file" 2>&1 | tee -a "$log_file"

samtools view -@ "$threads" -b -o "$bam_file" "$sam_file"
samtools sort -@ "$threads" -o "$sorted_bam" "$bam_file"
samtools index -@ "$threads" "$sorted_bam"
samtools idxstats "$sorted_bam" > "$idxstats_file"

summarize_counts "$normalized_file" "$idxstats_file" "$counts_file" \
    "$table_file" "$detailed_file" "$distribution_file" | tee -a "$log_file"

echo "Run succeeded. Per-guide statistics: $detailed_file; distribution summary: $distribution_file"
