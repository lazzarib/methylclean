process RUN_R_ANALYSIS {
    tag "${pileup_file}"
    label 'process_medium'
    container "rocker/tidyverse:4.5.2"
    publishDir "${params.outdir}/pileup_R", mode: params.publish_dir_mode

    // Allow directory and script file input
    input:
        path pileup_file
        path rscript

    output:
        path "*", emit: results
        path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail

    # Execute the R script with an *absolute* output path
    Rscript ${rscript} ${pileup_file} "\$PWD"

    # Capture version safely
    R_VER="\$(R --version | head -n 1)"
    printf "RUN_R_ANALYSIS:\\n    rscript: %s\\n" "\$R_VER" > versions.yml
    """
}
