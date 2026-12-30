process RSEQC_BED {
    tag 'Prepare gene models for RSeQC'
    cache 'deep'
    input:
    path gtf, stageAs:'genes.gtf.gz'
    path converter, stageAs:'gtf_to_bed.py'

    output:
    path 'genes.bed'

    script:
    '''
    "$PY3" gtf_to_bed.py genes.gtf.gz genes.bed
    '''
}

process RSEQC {
    tag "RSeQC read distribution · $sid"
    maxForks 3
    memory '4 GB'
    publishDir "${params.outdir}/output/report/rseqc", mode:'copy', overwrite:true, failOnError:true

    input:
    tuple val(sid), path(filtered_sam)
    path bed

    output:
    path "${sid}.rseqc"

    script:
    """
    mkdir '${sid}.rseqc'
    prefix='${sid}.rseqc/${sid}'
    has_reads=\$(awk '!/^@/ && NF {print 1; exit}' '${filtered_sam}')
    if [[ -z "\$has_reads" ]]; then
        echo 'Skipped RSeQC: no alignments after MAPQ filtering.' > "\$prefix.skipped.txt"
        exit 0
    fi
    # RSeQC otherwise labels noncoding exons as UTRs when thickStart == thickEnd.
    awk '\$7 < \$8' '${bed}' > coding.bed
    test -s coding.bed || { echo 'RSeQC needs transcript CDS coordinates in the GTF' >&2; exit 1; }
    "\$QC_BIN/read_distribution.py" -i '${filtered_sam}' -r coding.bed > "\$prefix.read_distribution.txt"
    grep -q '^Total Reads' "\$prefix.read_distribution.txt"

    # Use all transcript loci for strand inference. Input is already MAPQ-filtered.
    # A prefix of a coordinate-sorted SAM would sample just the first genomic loci.
    "\$QC_BIN/infer_experiment.py" -q 0 -s 2147483647 -i '${filtered_sam}' -r '${bed}' > inference.txt
    if grep -q '^Unknown Data type' inference.txt; then
        echo 'No usable single-end reads overlapping annotated transcripts' > "\$prefix.infer_skipped.txt"
    else
        grep -q '^This is SingleEnd Data' inference.txt
        mv inference.txt "\$prefix.infer_experiment.txt"
    fi
    """
}
