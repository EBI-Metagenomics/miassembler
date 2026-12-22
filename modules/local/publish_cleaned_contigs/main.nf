process PUBLISH_CLEANED_CONTIGS {
    tag "$meta.id"

    input:
    tuple val(meta), path(cleaned_contigs)

    output:
    tuple val(meta), path("${meta.id}_cleaned.contigs.fa.gz"), emit: contigs

    script:
    // The final long-read contigs can be uncompressed (e.g. proovframe output), short-read ones are gzipped
    if ( cleaned_contigs.name.endsWith(".gz") ) {
        """
        cp ${cleaned_contigs} ${meta.id}_cleaned.contigs.fa.gz
        """
    } else {
        """
        gzip -c ${cleaned_contigs} > ${meta.id}_cleaned.contigs.fa.gz
        """
    }

    stub:
    """
    echo "" | gzip > ${meta.id}_cleaned.contigs.fa.gz
    """
}
