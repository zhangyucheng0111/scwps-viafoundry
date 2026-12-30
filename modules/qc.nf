// QC reads the same channels as the analysis. No intermediate is rewritten.
process STEP_TABLE {
    tag 'Render the stepwise QC report'
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, failOnError:true
    input:
    path steps, stageAs:'steps'
    path reporter
    output:
    path 'qc_steps.html'
    script:
    '''
    "$PY3" reporting.py
    '''
}

process READ_QC {
    tag "FastQC · ${stage.replace('R', ' R')} · $sid"
    maxForks 4
    memory '2 GB'
    publishDir "${params.outdir}/output/report/fastqc", mode:'copy', overwrite:true, failOnError:true

    input:
    tuple val(sid), val(stage), path('reads.input')

    output:
    path "${sid}.${stage}_fastqc.zip", emit: zip
    path "${sid}.${stage}_fastqc.html", emit: html

    script:
    """
    export PATH="\$FASTQC_BIN:\$PATH"
    export JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1"
    fq='${sid}.${stage}.fastq'
    if [[ \$(od -An -N2 -tx1 reads.input | tr -d ' ') == 1f8b ]]; then fq="\$fq.gz"; fi
    ln -s reads.input "\$fq"
    fastqc --quiet --noextract --format fastq --outdir . "\$fq"
    test -s '${sid}.${stage}_fastqc.html'
    test -s '${sid}.${stage}_fastqc.zip'
    """
}

process PICARD_QC {
    tag "Picard alignment metrics · $sid"
    cpus 2
    maxForks 2
    memory '5 GB'
    publishDir "${params.outdir}/output/report/picard", mode:'copy', overwrite:true, failOnError:true

    input:
    tuple val(sid), path(sam)

    output:
    path "${sid}.picard"

    script:
    """
    mkdir '${sid}.picard'
    if ! awk '!/^@/ {n=1; exit} END {exit !n}' '${sam}'; then
        echo 'No alignments after MAPQ filtering' > '${sid}.picard/${sid}.skipped.txt'
        exit 0
    fi
    /usr/bin/java -Xmx3g -XX:ActiveProcessorCount=2 -Djava.io.tmpdir="\$PWD" -jar "\$PICARD_JAR" \\
        CollectMultipleMetrics -VALIDATION_STRINGENCY LENIENT \\
        -INPUT '${sam}' -OUTPUT '${sid}.picard/${sid}' -PROGRAM null \\
        -PROGRAM CollectAlignmentSummaryMetrics -PROGRAM MeanQualityByCycle \\
        -PROGRAM QualityScoreDistribution -PROGRAM CollectBaseDistributionByCycle
    test -s '${sid}.picard/${sid}.alignment_summary_metrics'
    """
}

process MULTIQC {
    tag 'Summarize sequencing QC with MultiQC'
    cpus 2
    memory '12 GB'
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, failOnError:true

    input:
    path samples, stageAs:'sample_ID.txt'
    path fastqc, stageAs:'fastqc/*'
    path star, stageAs:'star/*'
    path trim, stageAs:'trim/*'
    path picard, stageAs:'picard/*'
    path rseqc, stageAs:'rseqc/*'
    val mode
    path runner

    output:
    path 'multiqc'

    script:
    """
    "\$PY3" run_multiqc.py '${mode}'
    """
}

process EXTENDED_QC {
    tag 'Generate the scWPS QC report'
    memory '12 GB'
    cpus 2
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, failOnError:true

    input:
    path matrices
    path legacy, stageAs:'steps'
    path samples, stageAs:'sample_ID.txt'
    path gtf, stageAs:'genes.gtf.gz'
    path barcodes
    path dist, stageAs:'dist/*'
    path diagnostics, stageAs:'diagnostics/*'
    path star, stageAs:'star/*'
    path trim, stageAs:'trim/*'
    val cutoff
    val mapq
    path scripts

    output:
    path 'extended_qc'

    script:
    """
    "\$SCANPY_PYTHON" extended_qc.py --cutoff ${cutoff} --mapq ${mapq}
    """
}
