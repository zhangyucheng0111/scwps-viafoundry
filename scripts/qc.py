#!/usr/bin/env python3
"""Per-sample and pooled read counts by pipeline step."""
import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

TAGS = [
    '00_raw_R2', '01_barcode_UMI_attached', '02_trimmed_passing_length',
    '03_STAR_input', '04_STAR_uniquely_mapped', '05_samtools_q{mapq}_mapped',
    '06_rmdup_exact_UMI', '07_rmdup_UMI_mismatch', '08_cells_after_barcode_cutoff',
    'final total counts',
]
COLUMNS = ['tag', 'reads', 'previous reads', 'diff', 'Ratio by step', 'ratio to raw']


def count_fastq(path):
    with gzip.open(path, 'rt') as f:
        lines = sum(1 for _ in f)
    if lines == 0 or lines % 4:
        raise ValueError(f'Empty or incomplete FASTQ file: {path}')
    return lines // 4


def count_sam(path):
    with path.open() as f:
        return sum(1 for line in f if not line.startswith('@'))


def trim_counts(path):
    text = path.read_text()

    def number(pattern):
        match = re.search(pattern, text)
        if match is None:
            raise ValueError(f'Missing field in {path}: {pattern}')
        return int(match.group(1).replace(',', ''))

    processed = number(r'Total reads processed:\s+([\d,]+)')
    written = number(r'Reads written \(passing filters\):\s+([\d,]+)')
    short = number(r'Sequences removed because they became shorter than the length cutoff of \d+ bp:\s+([\d,]+)')
    # Trim Galore 0.4.1 applies its length filter after Cutadapt.
    return processed, written - short


def star_counts(path):
    values = {}
    for line in path.read_text().splitlines():
        if '|' in line:
            key, value = line.split('|', 1)
            values[key.strip()] = value.strip().replace(',', '')
    return int(values['Number of input reads']), int(values['Uniquely mapped reads number'])


def step_rows(counts, mapq):
    rows = [[TAGS[0], counts[0], '', '', '', '']]
    for i in range(1, len(TAGS)):
        reads, previous = counts[i], counts[i - 1]
        by_step = f'{100 * reads / previous:.2f}%' if previous else ''
        to_raw = f'{100 * reads / counts[0]:.2f}%' if counts[0] else ''
        rows.append([TAGS[i].format(mapq=mapq), reads, previous, previous - reads, by_step, to_raw])
    return rows


def write_table(path, columns, rows):
    with path.open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(columns)
        writer.writerows(rows)


def write_step_tables(output, samples, sample_counts, mapq):
    rows = [[sample] + row for sample in samples for row in step_rows(sample_counts[sample], mapq)]
    write_table(output / 'step_read_summary.tsv', ['sample'] + COLUMNS, rows)
    totals = [sum(sample_counts[sample][i] for sample in samples) for i in range(len(TAGS))]
    write_table(output / 'step_read_summary_total.tsv', COLUMNS, step_rows(totals, mapq))


def run(cutoff, mapq, stats=None):
    project = Path.cwd()
    input_dir = project / 'input'
    samples = [line.strip() for line in (input_dir / 'sample_ID.txt').read_text().splitlines() if line.strip()]
    if not samples or len(set(samples)) != len(samples):
        raise ValueError('Expected a nonempty list of distinct PCR samples')
    out = project / 'output'
    raw_dir = out / 'link_fastq'
    count_dir = out / 'report/celegans_count'
    output = out / 'report/QC_pipeline_steps_readable'
    output.mkdir(parents=True, exist_ok=True)

    # 1. Sum count.MM per PCR sample for final counts.
    with (count_dir / 'cell_annotate.txt').open() as f:
        cell_to_sample = {int(index): cell.rsplit('.', 1)[0] for cell, index in csv.reader(f)}
    if not set(cell_to_sample.values()).issubset(samples):
        raise ValueError('Unknown PCR sample in cell_annotate.txt')
    final_counts = Counter()
    with (count_dir / 'count.MM').open() as f:
        for gene_index, cell_index, count in csv.reader(f):
            final_counts[cell_to_sample[int(cell_index)]] += int(count)

    # 2. Count reads through each processing stage.
    sample_counts = {}
    cell_rows = []
    for sample in samples:
        print(f'QC: {sample}', flush=True)
        attached, trimmed = trim_counts(out / 'trimmed_fastq' / f'{sample}.R2.fastq.gz_trimming_report.txt')
        star_input, unique = star_counts(out / 'STAR_alignment' / f'{sample}Log.final.out')
        if trimmed != star_input:
            raise ValueError(f'{sample}: Trim Galore output {trimmed} differs from STAR input {star_input}')
        if stats is None:
            raw = count_fastq(raw_dir / f'{sample}.R2.fastq.gz')
            filtered = count_sam(out / 'filtered_sam' / f'{sample}.sam')
            exact = count_sam(out / 'rmdup_sam' / f'{sample}.sam')
            mismatch = count_sam(out / 'rmdup_sam_2' / f'{sample}.sam')
        else:
            path = stats / f'{sample}.json'
            counts = json.loads(path.read_text())
            for field in ('raw', 'attached', 'filtered', 'exact', 'mismatch'):
                if not isinstance(counts, dict) or type(counts.get(field)) is not int or counts[field] < 0:
                    raise ValueError(f'{path}: expected a nonnegative integer for {field}')
            if counts['attached'] != attached:
                raise ValueError(f'{sample}: attached reads differ from Trim Galore input {attached}')
            raw, filtered = counts['raw'], counts['filtered']
            exact, mismatch = counts['exact'], counts['mismatch']
        if not (raw >= attached >= trimmed >= 0 and filtered >= exact >= mismatch):
            raise ValueError(f'{sample}: inconsistent read counts before trimming or during deduplication')
        with (out / 'report/barcode_read_distribution' / f'{sample}.txt').open() as f:
            distribution = {barcode: int(count) for barcode, count in csv.reader(f)}
        if mismatch != sum(distribution.values()):
            raise ValueError(f'{sample}: deduplicated reads {mismatch} differ from barcode distribution')
        kept = sum(count for count in distribution.values() if count >= cutoff)
        for barcode, count in sorted(distribution.items(), key=lambda item: item[1], reverse=True):
            cell_rows.append([sample, barcode, count, 'yes' if count >= cutoff else 'no'])
        sample_counts[sample] = [raw, attached, trimmed, star_input, unique, filtered,
                                 exact, mismatch, kept, final_counts[sample]]

    # 3. Write per-sample and pooled step tables.
    write_step_tables(output, samples, sample_counts, mapq)

    # 4. Keep cell and gene-count category summaries.
    write_table(output / 'cell_read_summary.tsv',
                ['sample', 'barcode', 'unique_reads_after_rmdup2', 'kept_by_cutoff'], cell_rows)
    with (count_dir / 'report_annotate.txt').open() as f:
        category_names = {int(index): name.strip() for index, name in csv.reader(f)}
    category_reads, category_cells = Counter(), Counter()
    with (count_dir / 'report.MM').open() as f:
        for category, cell_index, count in csv.reader(f):
            category_reads[int(category)] += int(count)
            category_cells[int(category)] += 1
    total = sum(category_reads.values())
    category_rows = [[index, category_names[index], category_cells[index], category_reads[index],
                      round(100 * category_reads[index] / total, 2) if total else '']
                     for index in sorted(category_reads)]
    write_table(output / 'gene_count_category_summary.tsv',
                ['category', 'annotation', 'n_cells', 'reads', 'read_pct'], category_rows)
    print(f'QC output: {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cutoff', type=int, required=True, help='Minimum deduplicated reads per cell')
    parser.add_argument('--mapq', type=int, required=True, help='Minimum samtools mapping quality')
    parser.add_argument('--stats', type=Path, help='Read per-sample JSON counts instead of scanning FASTQ and SAM')
    args = parser.parse_args()
    if args.cutoff < 1 or not 0 <= args.mapq <= 255:
        parser.error('Expected cutoff >= 1 and 0 <= mapq <= 255')
    run(args.cutoff, args.mapq, args.stats)
