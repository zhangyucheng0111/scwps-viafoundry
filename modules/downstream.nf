// Optional stages read an existing scWPS matrix or the new raw matrix.
process CHECK_MATRIX {
    tag 'Validate the raw scWPS matrix'
    label 'singlecell'
    cache false
    publishDir "${params.outdir}/input", mode:'copy', pattern:'parameters.json', overwrite:true, failOnError:true
    publishDir "${params.outdir}/output/report", mode:'copy', pattern:'qc_steps.html', overwrite:true, failOnError:true
    input:
    path matrix, stageAs:'raw.h5ad'
    val encoded
    path ribosomal, stageAs:'ribosomalGenes.txt'
    path tables, stageAs:'prior_steps/*'
    path scripts

    output:
    path 'parameters.json'
    path 'qc_steps.html', optional:true
    path 'validated.h5ad', emit: checked

    script:
    """
    echo '${encoded}' | base64 -d > parameters.json
    python - <<'PY'
    from pathlib import Path
    from umi import check_matrix
    check_matrix('raw.h5ad', 'ribosomalGenes.txt', Path('prior_steps'))
    PY
    ln -s raw.h5ad validated.h5ad
    """
}

process UMI_METRICS {
    tag 'Compare UMI cutoffs and gene distributions'
    label 'singlecell'
    memory '24 GB'
    cpus 2
    publishDir "${params.outdir}/output/report", mode:'copy', pattern:'umi_qc', overwrite:true, failOnError:true
    publishDir "${params.outdir}/downstream", mode:'copy', pattern:'filtered.h5ad', overwrite:true, failOnError:true

    input:
    path matrix, stageAs:'raw.h5ad'
    path ribosomal, stageAs:'ribosomalGenes.txt'
    val thresholds
    val ribo
    val keep
    path scripts

    output:
    path 'umi_qc', emit: reports
    path 'filtered.h5ad', optional:true, emit: filtered

    script:
    """
    python umi.py --matrix raw.h5ad --ribosomal ribosomalGenes.txt \\
        --cutoffs '${thresholds}' --max-ribo-pct ${ribo} --keep ${keep}
    """
}

process DOUBLETS {
    tag 'Remove doublets with scDblFinder'
    label 'singlecell'
    cpus { workers }
    memory { (16 + workers * 4).GB }
    publishDir "${params.outdir}/downstream", mode:'copy', overwrite:true, failOnError:true
    input:
    path matrix, stageAs:'filtered.h5ad'
    val rate
    val workers
    path runner

    output:
    path 'doublets'

    script:
    """
    python doublets.py --matrix filtered.h5ad --dbr ${rate} --workers ${workers} --out doublets
    """
}

process CLUSTER {
    tag 'Run Scanpy and Leiden clustering'
    label 'singlecell'
    cpus { workers }
    memory '32 GB'
    publishDir "${params.outdir}/downstream", mode:'copy', overwrite:true, failOnError:true
    input:
    path singlets, stageAs:'adata_singlets.h5ad'
    val workers
    path runner

    output:
    path 'cluster'

    script:
    """
    python cluster.py --matrix adata_singlets.h5ad --workers ${workers} --out cluster
    """
}

process SINGLER {
    tag 'Annotate cells with SingleR'
    label 'singlecell'
    cpus { workers }
    memory { (32 + workers * 3).GB }
    publishDir "${params.outdir}/downstream", mode:'copy', overwrite:true, failOnError:true
    input:
    path matrix, stageAs:'adata_clustered.h5ad'
    path ref, stageAs:'day1.rds'
    path wormbase, stageAs:'wormbase.csv'
    val workers
    path scripts

    output:
    path 'singler'

    script:
    """
    python singler.py --matrix adata_clustered.h5ad --day1 day1.rds --wormbase wormbase.csv \\
        --workers ${workers} --out singler
    """
}

process UMAP_PLOT {
    tag "UMAP · ${key == 'tissue' ? 'SingleR tissue labels' : 'Leiden clusters'}"
    label 'singlecell'
    memory '6 GB'
    publishDir "${params.outdir}/output/report", mode:'copy', overwrite:true, failOnError:true
    input:
    tuple val(key), path('embedding.h5ad')
    path plotter
    output:
    path "${key}_umap.pdf"
    script:
    """
    python umap_plot.py --matrix embedding.h5ad --key '${key}' --out '${key}_umap.pdf'
    """
}

workflow DOWNSTREAM {
    take:
    matrix
    opt
    code

    main:
    keep = opt.downstream == 'metrics' ? -1 : opt.umi_min
    UMI_METRICS(matrix, file(opt.ribosomal_genes, glob:false), opt.umi_cutoffs, opt.max_ribo_pct, keep,
                ['umi.py','qc_report.py','reporting.py'].collect { code.resolve(it) })
    if (opt.downstream in ['doublets','cluster','singler']) {
        DOUBLETS(UMI_METRICS.out.filtered, opt.doublet_rate, opt.analysis_workers, code.resolve('doublets.py'))
    }
    if (opt.downstream in ['cluster','singler']) {
        CLUSTER(DOUBLETS.out.map { it.resolve('adata_singlets.h5ad') }, opt.analysis_workers, code.resolve('cluster.py'))
        plots = CLUSTER.out.map { tuple('leiden_r1_0', it.resolve('adata_clustered.h5ad')) }
    }
    if (opt.downstream == 'singler') {
        SINGLER(CLUSTER.out.map { it.resolve('adata_clustered.h5ad') },
                file(opt.day1, glob:false), file(opt.wormbase, glob:false), opt.analysis_workers,
                ['singler.py','singler.R'].collect { code.resolve(it) })
        plots = plots.mix(SINGLER.out.map { tuple('tissue', it.resolve('adata_singleR_annotated.h5ad')) })
    }
    if (opt.downstream in ['cluster','singler']) {
        UMAP_PLOT(plots, code.resolve('umap_plot.py'))
    }
}
