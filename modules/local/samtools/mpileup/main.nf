process SAMTOOLS_MPILEUP {
    tag "$meta.id"
    label 'process_medium'

    conda "${projectDir}/modules/local/samtools/mpileup/environment.yml"
    container "https://depot.galaxyproject.org/singularity/samtools:1.18--h50ea8bc_1"

    input:
    tuple val(meta), path(genome), path(positions), path(cram)
    output:
    tuple val(meta), path("*.pileup"), emit: pileup
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

script:
def args = task.ext.args ?: ''
"""
set -euo pipefail

sample=\$(basename "${cram}" .cram)
samtools mpileup \\
    $args \\
    -f ${genome} \\
    --positions ${positions} \\
    "${cram}" \\
    > "\${sample}.pileup"

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//' )
END_VERSIONS
"""
}
