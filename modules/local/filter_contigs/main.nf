process FILTER_CONTIGS {

    tag "$meta.id"

    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pigz_python:077d152c59dfb00a' :
        'community.wave.seqera.io/library/pigz_python:5f0c0a4575e8ec2d' }"

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${prefix}.fa.gz")     , emit: contigs
    tuple val(meta), path("${prefix}_stats.json"), emit: stats
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Trim terminal Ns, drop short contigs and contigs with non-IUPAC characters
    def min_length = meta.library_strategy == "metatranscriptomic" ? params.final_contig_min_length_metat : params.final_contig_min_length
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    """
    filter_contigs.py \\
        --input "${contigs}" \\
        --output - \\
        --min-length ${min_length} \\
        --stats "${prefix}_stats.json" \\
        | pigz -n -6 -p ${task.cpus} > "${prefix}.fa.gz"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d' ' -f2)
        pigz: \$(pigz --version | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    def min_length = meta.library_strategy == "metatranscriptomic" ? params.final_contig_min_length_metat : params.final_contig_min_length
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    """
    pigz -dcf -p 1 < "${contigs}" | pigz -n -p 1 > "${prefix}.fa.gz"

    # Keep all contigs, so that the contig count check downstream works in stub runs
    contigs_count=\$(pigz -dcf -p 1 < "${contigs}" | grep -c '^>' || true)
    cat <<-END_STATS > "${prefix}_stats.json"
    {
      "min_length": ${min_length},
      "input": \${contigs_count},
      "kept": \${contigs_count},
      "trimmed": 0,
      "too_short": 0,
      "invalid_characters": 0
    }
    END_STATS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d' ' -f2)
        pigz: \$(pigz --version | cut -d' ' -f2)
    END_VERSIONS
    """
}
