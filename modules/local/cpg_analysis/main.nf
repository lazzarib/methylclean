process CPG_ANALYSIS {
    tag "cpg_strict_1pct"
    label 'process_medium'
    container "rocker/tidyverse:4.5.2"

    publishDir {
        def out_base = params.outdir ?: (params.results_dir ?: 'results')
        "${out_base}/r_analysis/OUTPUT_CpG_STRICT_1PERCENT"
    }, mode: params.publish_dir_mode ?: 'copy'

    input:
    path summary_files
    val  target_chr
    val  max_snp

    output:
    path "0_Visual_Control_Chr_${target_chr}_Raw.txt", emit: visual_control
    path "1_Summary_Counts_CpG_1percent.txt",              emit: counts
    path "3_FILTERED_CpG_Average_tot_WIDE_1percent.txt",   emit: wide_matrix
    path "4_Common_CpG_Probes_List_1percent.txt",          emit: common_probes
    path "ordered_output_chr_start.txt",                  emit: sorted_coords
    path "versions.yml",                                   emit: versions

    script:
    """
    mkdir -p input_summaries work_tmp
    mv *_Summary.txt input_summaries/

    Rscript ${projectDir}/scripts/cpg_analysis.R \\
        input_summaries \\
        . \\
        work_tmp \\
        "${target_chr}" \\
        "${max_snp}"

    rm -rf work_tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
        r-data.table: \$(Rscript -e 'cat(as.character(packageVersion("data.table")))')
        r-dplyr: \$(Rscript -e 'cat(as.character(packageVersion("dplyr")))')
    END_VERSIONS
    """
}

