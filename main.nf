nextflow.enable.dsl = 2
include { READ_QC; PICARD_QC; MULTIQC; EXTENDED_QC; STEP_TABLE } from './modules/qc'
include { RSEQC_BED; RSEQC } from './modules/rseqc'
include { CHECK_MATRIX; DOWNSTREAM } from './modules/downstream'

// Only validated scalars enter shell commands. Stage all user-selected files.
def settings() {
    // ViaFoundry derives field labels from the parameter keys, ignoring property titles.
    // Preserve the original CLI spellings and keys in the per-run parameters.json.
    def requested = new LinkedHashMap(params)
    def formKeys = [read1:'R1', read2:'R2', rt_barcode:'RT_barcode', qc_mode:'QC_mode',
                    umi_cutoffs:'UMI_cutoffs', umi_min:'UMI_min', mapq:'MAPQ', gtf:'GTF',
                    star_index:'STAR_index', star_threads:'STAR_threads', star_order:'STAR_order',
                    star_max_mismatches:'STAR_max_mismatches', star_multimap:'STAR_multimap']
    formKeys.each { original, current ->
        if (!requested.containsKey(original)) requested[original] = requested[current]
    }
    def result = [launch_dir: launchDir.toString()]
    def home = System.getenv('SCWPS_HOME') ?: '/data/resource/files/scwps-v1.3.0'
    result.runtime_dir = file(home, glob:false).toString()
    def limits = [clip3:[0,100], trim_quality:[0,40], min_length:[1,1000],
                  star_threads:[1,128], star_max_mismatches:[0,100], star_multimap:[1,100],
                  sort_threads:[1,16], mapq:[0,255], max_ribo_pct:[0,100],
                  umi_min:[0,999999999], analysis_workers:[1,16],
                  mismatch:[0,2], cutoff:[1,1000000000], count_workers:[1,128]]
    limits.each { name, bounds ->
        def text = requested[name].toString()
        if (!text.isInteger() || !(text.toInteger() in bounds[0]..bounds[1]))
            error "Invalid --${formKeys[name] ?: name}, expected an integer in ${bounds}"
        result[name] = text.toInteger()
    }
    if (!(requested.adapter.toString() ==~ /[ACGTN]+/)) error 'Expected a DNA adapter (ACGTN)'
    result.adapter = requested.adapter.toString()
    if (!(requested.star_order in ['Paired', 'PairedKeepInputOrder'])) error 'Unsupported STAR output order'
    result.star_order = requested.star_order
    if (!(requested.qc_mode in ['legacy','standard','full'])) error 'Invalid --QC_mode'
    result.qc_mode = requested.qc_mode
    if (!(requested.check_only.toString() in ['true', 'false'])) error 'Invalid --check_only'
    result.check_only = requested.check_only.toString() == 'true'
    ['reads', 'read1', 'read2', 'rt_barcode', 'ligation_barcode','matrix_input'].each { key ->
        result[key] = requested[key]?.toString()?.trim() ?: null
    }
    if (requested.downstream == 'SingleR') requested.downstream = 'singler'
    if (!(requested.downstream in ['metrics','filter','doublets','cluster','singler'])) error 'Invalid --downstream'
    result.downstream = requested.downstream
    def thresholds = requested.umi_cutoffs.toString().replace('\uFF0C',',').split(',', -1).collect { it.trim() }
    if (!thresholds.every { it ==~ /[0-9]{1,9}/ }) error 'Use nonnegative --UMI_cutoffs like 0,250,500'
    result.umi_cutoffs = thresholds.collect { it.toInteger() }.unique().sort().join(',')
    def rate = requested.doublet_rate.toString().trim()
    if (!(rate ==~ /0?\.[0-9]+/) || rate.toDouble() <= 0 || rate.toDouble() >= 1)
        error 'Expected 0 < --doublet_rate < 1, e.g. 0.10'
    result.doublet_rate = rate
    if (result.qc_mode == 'legacy' && (result.downstream != 'metrics' || result.matrix_input))
        error 'Set QC Mode to standard or full for UMI and downstream analysis'
    if (result.qc_mode != 'legacy')
        result.ribosomal_genes = file('/data/resource/files/ribosomalGenes.txt',checkIfExists:true).toString()
    if (result.downstream == 'singler') {
        result.day1 = file("${result.runtime_dir}/qc/day1.rds",glob:false,checkIfExists:true).toString()
        result.wormbase = file('/data/resource/files/WormBase_ID_list.csv',checkIfExists:true).toString()
    }
    if (result.matrix_input) {
        if (['reads','read1','read2','rt_barcode','ligation_barcode'].any { result[it] })
            error 'Provide either a raw scWPS matrix or FASTQs with optional barcodes'
        def matrix = file(result.matrix_input, glob:false, checkIfExists:true)
        result.matrix_input = matrix.toString()
        if (!result.check_only && matrix.name == 'sci_summary.h5ad' && matrix.parent.name == 'matrices') {
            def steps = matrix.parent.parent.resolve('output/report/QC_pipeline_steps_readable')
            def tables = ['step_read_summary_total.tsv','step_read_summary.tsv'].collect { steps.resolve(it) }
            if (tables.every { it.isFile() }) result.saved_tables = tables.collect { it.toString() }
        }
        return result
    }
    if (result.reads ? (result.read1 || result.read2) : !(result.read1 && result.read2))
        error 'Provide a FASTQ directory or pattern, a paired R1 and R2, or an existing scWPS matrix.'
    result.star_index = file(requested.star_index, glob:false, checkIfExists:true).toString()
    result.gtf = file(requested.gtf, glob:false, checkIfExists:true).toString()
    if (!result.gtf.endsWith('.gtf.gz')) error 'Expected a .gtf.gz file'
    return result
}

process CHECK_INPUTS {
    tag 'Validate paired FASTQ files'
    cache false
    publishDir "${params.outdir}/input", mode:'copy', overwrite:true, failOnError:true

    input:
    val encoded
    val mode
    path checker
    path reader
    path barcodes
    path source_files, stageAs:'sources/?????/*'
    path previous, stageAs:'previous.tsv'

    output:
    path 'fastqs.tsv', emit: reads
    path 'sample_ID.txt', emit: samples
    path 'parameters.json'
    path 'tools.txt'

    script:
    """
    echo '${encoded}' | base64 -d > parameters.json
    {
        for script in rm_dup_barcode_UMI_no_mismatch.py rm_dup_barcode_UMI.py sam_split.py sciRNAseq_count_celegans.py matrix.R; do
            test -r "/opt/scwps/legacy/\$script" || { echo "Missing image script: \$script" >&2; exit 1; }
        done
        for exe in python2 Rscript STAR cutadapt trim_galore samtools; do
            command -v "\$exe"
        done
        python2 -c 'import sys, HTSeq, pandas, matplotlib, Levenshtein; print(sys.version); print(HTSeq.__version__)'
        Rscript --vanilla -e 'suppressMessages({library(Matrix);library(dplyr)}); print(R.version.string)'
        "\$PY3" -c 'import sys, anndata, scipy; print(sys.version); print(anndata.__version__)'
        STAR --version
        cutadapt --version
        samtools --version
        if [[ '${mode}' != legacy ]]; then
            PATH="\$FASTQC_BIN:\$PATH" fastqc --version
            "\$SCANPY_PYTHON" -c 'import scanpy, h5py, matplotlib, importlib.metadata as m; print("Scanpy", m.version("scanpy"))'
            test -x "\$QC_BIN/multiqc"
            "\$QC_BIN/python" -c 'import multiqc, importlib.metadata as m; print("MultiQC", m.version("multiqc"))'
        fi
        if [[ '${mode}' == full ]]; then
            test -x "\$QC_BIN/read_distribution.py" && test -x "\$QC_BIN/infer_experiment.py" || exit 1
            "\$QC_BIN/python" -c 'import pysam, importlib.metadata as m; print("RSeQC", m.version("RSeQC"))'
            echo "58819a7660646b74b34e282f5d4d21c8dbaea22ddeff96e3258755dafa0f86dc  \$PICARD_JAR" | sha256sum -c -
            /usr/bin/java -version 2>&1
        fi
    } > tools.txt
    "\$PY3" preflight.py
    """
}

process BARCODES {
    tag 'Prepare RT and ligation barcode lookups'
    cache 'deep'
    publishDir "${params.outdir}/input", mode:'copy', overwrite:true, failOnError:true

    input:
    path rt, stageAs:'rt.txt'
    path ligation, stageAs:'ligation.txt'
    path builder
    path full, stageAs:'full'

    output:
    path 'barcodes'

    script:
    '''
    "$PY3" barcodes.py --full full --rt rt.txt --ligation ligation.txt --out barcodes
    '''
}

process ATTACH {
    tag "Attach barcodes and UMIs to R2 · $sid"
    input:
    tuple val(sid), path('raw.R1'), path('raw.R2')
    path barcodes
    path reader

    output:
    tuple val(sid), path("${sid}.R2.fastq.gz"), emit: tagged
    path "${sid}.attach.json", emit: stats
    path "${sid}.barcode_qc.tsv", emit: diagnostics

    script:
    """
    "\$PY3" attach.py '${sid}' raw.R1 raw.R2 barcodes
    """
}

process TRIM {
    tag "Trim Galore · $sid"
    publishDir "${params.outdir}/output/trimmed_fastq", mode:'copy', overwrite:true, pattern:'*report.txt'
    input:
    tuple val(sid), path(tagged)
    val adapter
    val clip
    val qual
    val lengthMin

    output:
    tuple val(sid), path("${sid}.R2_trimmed.fq.gz"), emit: trimmed
    path "${sid}.R2.fastq.gz_trimming_report.txt", emit: report

    script:
    def threePrime = clip ? "--three_prime_clip_R1 ${clip}" : ''
    """
    trim_galore '${tagged}' -a '${adapter}' ${threePrime} -q ${qual} --length ${lengthMin} -o .
    gzip -t '${sid}.R2_trimmed.fq.gz'
    """
}

process MAP_STAR {
    tag "STAR alignment · $sid"
    cpus { threads }
    maxForks 2
    memory '12 GB'
    publishDir "${params.outdir}/output/STAR_alignment", mode:'copy', overwrite:true, pattern:'*Log.final.out'
    input:
    tuple val(sid), path(trimmed)
    path index, stageAs:'index'
    val threads
    val maxMismatches
    val maxLoci
    val order

    output:
    tuple val(sid), path("${sid}Aligned.out.sam"), emit: sam
    path "${sid}Log.final.out", emit: report

    script:
    """
    STAR --runThreadN ${threads} --outSAMstrandField intronMotif --genomeDir index \\
        --readFilesCommand zcat --readFilesIn '${trimmed}' --outFileNamePrefix '${sid}' \\
        --outFilterMismatchNmax ${maxMismatches} --outFilterMultimapNmax ${maxLoci} \\
        --outSAMorder ${order} --genomeLoad NoSharedMemory
    """
}

process FILTER_SORT {
    tag "SAMtools filtering and sorting · $sid"
    cpus { threads + 2 }
    memory { (threads + 4).GB }
    maxForks 3
    input:
    tuple val(sid), path(sam)
    val mapq
    val threads

    output:
    tuple val(sid), path("${sid}.filtered.sam")

    script:
    """
    samtools view -bh -q ${mapq} -F 4 '${sam}' | samtools sort -@ ${threads} - | samtools view -h - > '${sid}.filtered.sam'
    """
}

process DEDUP {
    tag "UMI deduplication · $sid"
    input:
    tuple val(sid), path(filtered)
    val mismatch

    output:
    tuple val(sid), path("${sid}.sam"), emit: sam
    path "${sid}.exact.sam.stats", emit: exact
    path "${sid}.sam.stats", emit: edit

    script:
    """
    python2 /opt/scwps/legacy/rm_dup_barcode_UMI_no_mismatch.py '${filtered}' '${sid}.exact.sam' 0
    python2 /opt/scwps/legacy/rm_dup_barcode_UMI.py '${sid}.exact.sam' '${sid}.sam' ${mismatch}
    """
}

process SPLIT_CELLS {
    tag "Apply the read cutoff by cell · $sid"
    publishDir "${params.outdir}/output/report/barcode_read_distribution", mode:'copy', overwrite:true, pattern:'*.{txt,png}'
    input:
    tuple val(sid), path(sam)
    path barcodes
    val cutoff

    output:
    path "${sid}.cells", emit: cells
    path "${sid}.sample_list.txt", emit: lists
    path "${sid}.txt", emit: dist
    path "${sid}.png"

    script:
    """
    mkdir '${sid}.cells'
    python2 /opt/scwps/legacy/sam_split.py '${sam}' barcodes/combined_2_bc.txt '${sid}.cells' ${cutoff}
    mv '${sid}.cells/'*.txt '${sid}.cells/'*.png .
    """
}

process HTSEQ_COUNT {
    tag 'Count reads per gene with HTSeq'
    cpus { workers }
    memory '24 GB'
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, pattern:'celegans_count', failOnError:true
    publishDir "${params.outdir}/output", mode:'copy', overwrite:true, pattern:'barcode_samples.txt'
    publishDir "${params.outdir}/output/report/barcode_read_distribution", mode:'copy', overwrite:true, pattern:'All_samples.txt'

    input:
    path cells
    path lists
    path gtf, stageAs:'genes.gtf.gz'
    val workers
    path aggregate

    output:
    path 'celegans_count', emit: counts
    path 'barcode_samples.txt'
    path 'All_samples.txt'

    script:
    """
    mkdir per_cell
    "\$PY3" aggregate.py collect
    cp barcode_samples.txt All_samples.txt
    python2 /opt/scwps/legacy/sciRNAseq_count_celegans.py genes.gtf.gz per_cell barcode_samples.txt ${workers} > count.log
    "\$PY3" aggregate.py combine
    """
}

process MATRICES_QC {
    tag 'Build raw matrices and QC tables'
    memory '48 GB'
    publishDir params.outdir, mode:'copy', overwrite:true, pattern:'matrices', failOnError:true
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, pattern:'QC_pipeline_steps_readable', failOnError:true
    publishDir "${params.outdir}/output", mode:'copy', overwrite:true, pattern:'stats'

    input:
    path counts, stageAs:'output/report/celegans_count'
    path samples, stageAs:'input/sample_ID.txt'
    path trim, stageAs:'output/trimmed_fastq/*'
    path star, stageAs:'output/STAR_alignment/*'
    path dist, stageAs:'output/report/barcode_read_distribution/*'
    path counters
    val cutoff
    val mapq
    path scripts

    output:
    path 'matrices', emit: matrices
    path 'QC_pipeline_steps_readable', emit: steps
    path 'stats'

    script:
    """
    "\$PY3" stats.py
    Rscript --vanilla /opt/scwps/legacy/matrix.R
    "\$PY3" matrix.py
    "\$PY3" qc.py --cutoff ${cutoff} --mapq ${mapq} --stats stats
    mv output/report/QC_pipeline_steps_readable .
    """
}

workflow {
    opt = settings()
    code = file("${projectDir}/scripts")
    outputRoot = file(params.outdir, glob:false)
    if (!workflow.resume && ['input/parameters.json','input/barcodes','output/report','matrices','downstream'].any { outputRoot.resolve(it).exists() })
        error 'Existing scWPS results. Use a fresh output directory or -resume for this run.'

    if (workflow.resume && outputRoot.resolve('input/parameters.json').exists()) {
        prior = new groovy.json.JsonSlurper().parseText(outputRoot.resolve('input/parameters.json').text)
        if (['reads','read1','read2','rt_barcode','ligation_barcode','matrix_input'].any { prior[it] != opt[it] })
            error 'Input selection changed. Use a new output directory for this batch.'
        if (opt.check_only && !prior.check_only)
            error 'Use a fresh output directory for an input-only check.'
        if (!prior.check_only && (['downstream','qc_mode','umi_cutoffs','umi_min','max_ribo_pct','doublet_rate'].any { prior[it] != opt[it] }))
            error 'QC settings changed. Resume into a fresh output directory to avoid stale reports.'
    }
    encoded = groovy.json.JsonOutput.toJson(opt).bytes.encodeBase64().toString()
    if (opt.matrix_input) {
        CHECK_MATRIX(file(opt.matrix_input, glob:false), encoded, file(opt.ribosomal_genes, glob:false),
                     (opt.saved_tables ?: []).collect { file(it, glob:false) },
                     ['umi.py','qc_report.py','reporting.py'].collect { code.resolve(it) })
    } else {
        full = file("${opt.runtime_dir}/full", glob:false, checkIfExists:true)
        rt = opt.rt_barcode ? file(opt.rt_barcode, glob:false, checkIfExists:true) : full.resolve('RT_2_bc.txt')
        lig = opt.ligation_barcode ? file(opt.ligation_barcode, glob:false, checkIfExists:true) : full.resolve('ligation_1_bc.txt')
        whitelist = BARCODES(rt, lig, code.resolve('barcodes.py'), full)
        // Register the reads and references as inputs so the runtime can inspect
        // original paths during preflight. Nextflow stages links, never raw copies.
        def targets = [file(opt.star_index, glob:false), file(opt.gtf, glob:false)]
        if (opt.reads) {
            def literal = file(opt.reads, glob:false)
            if (literal.isDirectory()) {
                targets.add(literal)
                literal.eachFile { f -> if (java.nio.file.Files.isSymbolicLink(f)) targets.add(f.toRealPath()) }
            } else {
                targets.addAll(files(opt.reads, checkIfExists:true))
            }
        } else {
            targets.addAll([file(opt.read1, glob:false), file(opt.read2, glob:false)])
        }
        def inspectFiles = targets.collectMany { f -> [f,f.toRealPath()] }.unique()
        oldList = outputRoot.resolve('input/fastqs.tsv')
        CHECK_INPUTS(encoded, opt.qc_mode, code.resolve('preflight.py'), code.resolve('attach.py'), whitelist,
                     inspectFiles, workflow.resume && oldList.exists() ? oldList : [])
    }
    if (!opt.check_only && !opt.matrix_input) {
        pairs = CHECK_INPUTS.out.reads.splitCsv(header:true, sep:'\t')
            .map { row -> tuple(row.sample, file(row.read1, glob:false, checkIfExists:true),
                                            file(row.read2, glob:false, checkIfExists:true)) }
            .ifEmpty { error 'No paired FASTQ input' }
        ATTACH(pairs, whitelist, code.resolve('attach.py'))
        TRIM(ATTACH.out.tagged, opt.adapter, opt.clip3, opt.trim_quality, opt.min_length)
        MAP_STAR(TRIM.out.trimmed, file(opt.star_index, glob:false), opt.star_threads,
                 opt.star_max_mismatches, opt.star_multimap, opt.star_order)
        filtered = FILTER_SORT(MAP_STAR.out.sam, opt.mapq, opt.sort_threads)
        DEDUP(filtered, opt.mismatch)
        SPLIT_CELLS(DEDUP.out.sam, whitelist, opt.cutoff)
        HTSEQ_COUNT(SPLIT_CELLS.out.cells.collect(sort:true), SPLIT_CELLS.out.lists.collect(sort:true),
                    file(opt.gtf, glob:false), opt.count_workers,
                    code.resolve('aggregate.py'))
        metrics = ATTACH.out.stats.mix(DEDUP.out.exact, DEDUP.out.edit).collect(sort:true)
        MATRICES_QC(HTSEQ_COUNT.out.counts, CHECK_INPUTS.out.samples,
                    TRIM.out.report.collect(sort:true), MAP_STAR.out.report.collect(sort:true),
                    SPLIT_CELLS.out.dist.collect(sort:true), metrics, opt.cutoff, opt.mapq,
                    [code.resolve('matrix.py'),
                     code.resolve('stats.py'), code.resolve('qc.py')])
        STEP_TABLE(MATRICES_QC.out.steps, code.resolve('reporting.py'))
        if (opt.qc_mode != 'legacy') {
            qcReads = ATTACH.out.tagged.map { sid, fq -> tuple(sid, 'taggedR2', fq) }
            picard = []
            rseqc = []
            if (opt.qc_mode == 'full') {
                raw = pairs.flatMap { sid, r1, r2 -> [tuple(sid, 'rawR1', r1), tuple(sid, 'rawR2', r2)] }
                trimmed = TRIM.out.trimmed.map { sid, fq -> tuple(sid, 'trimmedR2', fq) }
                qcReads = qcReads.mix(raw, trimmed)
                PICARD_QC(filtered)
                RSEQC_BED(file(opt.gtf, glob:false), code.resolve('gtf_to_bed.py'))
                RSEQC(filtered, RSEQC_BED.out)
                picard = PICARD_QC.out.collect(sort:true)
                rseqc = RSEQC.out.collect(sort:true)
            }
            READ_QC(qcReads)
            MULTIQC(CHECK_INPUTS.out.samples, READ_QC.out.zip.collect(sort:true),
                    MAP_STAR.out.report.collect(sort:true), TRIM.out.report.collect(sort:true),
                    picard, rseqc, opt.qc_mode, code.resolve('run_multiqc.py'))
            EXTENDED_QC(MATRICES_QC.out.matrices, MATRICES_QC.out.steps,
                        CHECK_INPUTS.out.samples, file(opt.gtf, glob:false), whitelist,
                        SPLIT_CELLS.out.dist.collect(sort:true), ATTACH.out.diagnostics.collect(sort:true),
                        MAP_STAR.out.report.collect(sort:true), TRIM.out.report.collect(sort:true),
                        opt.cutoff, opt.mapq,
                        ['extended_qc.py','barcode_metrics.py','cell_metrics.py','qc_report.py','reporting.py'].collect { code.resolve(it) })
        }
    }
    if (!opt.check_only && opt.qc_mode != 'legacy') {
        rawCounts = opt.matrix_input ? CHECK_MATRIX.out.checked : MATRICES_QC.out.matrices.map { it.resolve('sci_summary.h5ad') }
        DOWNSTREAM(rawCounts, opt, code)
    }
}
