process FILTER_CONTIGS {

    tag "$meta.id"

    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.10' :
        'quay.io/biocontainers/python:3.10' }"

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${prefix}.fa.gz"), emit: contigs
    tuple val(meta), path("${prefix}.log")  , emit: log
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Trim terminal Ns, drop short contigs and contigs with non-IUPAC characters
    def min_length = meta.library_strategy == "metatranscriptomic" ? params.final_contig_min_length_metat : params.final_contig_min_length
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    """
    filter_contigs.py \\
        --input ${contigs} \\
        --output ${prefix}.fa.gz \\
        --min-length ${min_length} \\
        > ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    """
    cp ${contigs} ${prefix}.fa.gz 2>/dev/null || echo "" | gzip > ${prefix}.fa.gz
    touch ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}
