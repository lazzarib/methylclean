process MAKE_BAM_LIST {
    tag "make_bam_list"
    label 'low'

    conda "${moduleDir}/environment.yml"

    input:
        path crams

    output:
        path "bam_list.txt", emit: bam_list
        path "versions.yml", emit: versions

    script:
    """
    # Scrivi percorsi assoluti dei CRAM
    for f in ${crams}; do
        readlink -f "\$f" >> bam_list.txt
    done

    # Versions
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(ls --version 2>&1 | head -n 1)
    END_VERSIONS
    """
}
