//
// Check input samplesheet and get read channels
//

include { SAMPLESHEET_CHECK } from '../../modules/local/samplesheet_check'

workflow INPUT_CHECK {
    take:
    samplesheet // file: /path/to/samplesheet.csv

    main:
    def base_dir = projectDir
    SAMPLESHEET_CHECK ( samplesheet )
        .csv
        .splitCsv ( header:true, sep:',' )
        .map { create_fastq_channel(it, base_dir) }
        .set { reads }

    emit:
    reads                                     // channel: [ val(meta), [ reads ] ]
    versions = SAMPLESHEET_CHECK.out.versions // channel: [ versions.yml ]
}

// Function to get list of [ meta, [ fastq_1, fastq_2 ] ]
def create_fastq_channel(LinkedHashMap row, def base_dir) {
    // create meta map
    def meta = [:]
    meta.id         = row.sample
    meta.single_end = row.single_end.toBoolean()

    def resolve_fq = { String p ->
        def f = file(p)
        if (!f.exists() && !p.startsWith('/')) {
            f = file("${base_dir}/${p}")
        }
        return f
    }

    // add path(s) of the fastq file(s) to the meta map
    def fastq_1 = resolve_fq(row.fastq_1.toString())
    def fastq_meta = []
    if (!fastq_1.exists()) {
        exit 1, "ERROR: Please check input samplesheet -> Read 1 FastQ file does not exist!\n${row.fastq_1}"
    }
    if (meta.single_end) {
        fastq_meta = [ meta, [ fastq_1 ] ]
    } else {
        def fastq_2 = resolve_fq(row.fastq_2.toString())
        if (!fastq_2.exists()) {
            exit 1, "ERROR: Please check input samplesheet -> Read 2 FastQ file does not exist!\n${row.fastq_2}"
        }
        fastq_meta = [ meta, [ fastq_1, fastq_2 ] ]
    }
    return fastq_meta
}
