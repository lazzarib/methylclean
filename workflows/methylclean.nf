/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE INPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Check input path parameters to see if they exist
def checkPathParamList = [ params.input, params.multiqc_config, params.genome_fasta ]
for (param in checkPathParamList) { if (param) { file(param, checkIfExists: true) } }

// Check mandatory parameters
if (params.input) { ch_input = file(params.input) } else { exit 1, 'Input samplesheet not specified!' }

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { INPUT_CHECK      } from '../subworkflows/local/input_check'
include { PREPARE_GENOME   } from '../subworkflows/local/prepare_genome'
include { BWA_MEM          } from '../modules/local/bwa/mem/main'
include { MAKE_BAM_LIST    } from '../modules/local/make_bam_list/main'
include { SAMTOOLS_MPILEUP } from '../modules/local/samtools/mpileup/main'
include { RUN_R_ANALYSIS   } from '../modules/local/run_r_analysis/main'
include { CPG_ANALYSIS     } from '../modules/local/cpg_analysis/main'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//
include { CAT_FASTQ                         } from '../modules/nf-core/cat/fastq/main'
include { FASTQC                            } from '../modules/nf-core/fastqc/main'
include { MULTIQC                           } from '../modules/nf-core/multiqc/main'
include {
          SEQKIT_RMDUP as SEQKIT_RMDUP_R1;
          SEQKIT_RMDUP as SEQKIT_RMDUP_R2;
                                            } from '../modules/cnr-ibba/seqkit/rmdup/main'
include { TRIMGALORE                        } from '../modules/nf-core/trimgalore/main'
include { SAMTOOLS_INDEX                    } from '../modules/nf-core/samtools/index/main'
include { CUSTOM_DUMPSOFTWAREVERSIONS       } from '../modules/nf-core/custom/dumpsoftwareversions/main'

// A workflow definition which does not declare any name is assumed to be the
// main workflow and it’s implicitly executed. Therefore it’s the entry point
// of the workflow application.
workflow METHYLCLEAN {
  // collect software version
  ch_versions = Channel.empty()

  //
  // SUBWORKFLOW: Read in samplesheet, validate and stage input files
  //
  INPUT_CHECK (
    ch_input
  )
  .reads
  .map {
      meta, fastq ->
        def meta_clone = meta.clone()
        tmp = meta_clone.id.split('_')
        if (tmp.size() > 1) {
          meta_clone.id = tmp[0..-2].join('_')
        }
        [ meta_clone, fastq ]
    }
    .groupTuple(by: [0])
    .branch {
      meta, fastq ->
        single  : fastq.size() == 1
          return [ meta, fastq.flatten() ]
        multiple: fastq.size() > 1
          return [ meta, fastq.flatten() ]
    }
    .set { ch_fastq }
  ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)

  genome_fasta = Channel.fromPath(params.genome_fasta).collect()
  genome_fasta_fai = params.genome_fasta_fai ? Channel.fromPath(params.genome_fasta_fai).collect() : Channel.empty()
  genome_bwa_index = params.genome_bwa_index ? Channel.fromPath(params.genome_bwa_index).collect() : Channel.empty()

  // Build indices if needed
  PREPARE_GENOME(
    genome_fasta,
    genome_fasta_fai,
    genome_bwa_index
  )
  ch_versions = ch_versions.mix(PREPARE_GENOME.out.versions)

  //
  // MODULE: Concatenate FastQ files from same sample if required
  //
  CAT_FASTQ (
    ch_fastq.multiple
  )
  .reads
  .mix(ch_fastq.single)
  .set { ch_cat_fastq }
  ch_versions = ch_versions.mix(CAT_FASTQ.out.versions.first().ifEmpty(null))

  // call FASTQC from module
  FASTQC(INPUT_CHECK.out.reads)
  ch_versions = ch_versions.mix(FASTQC.out.versions)

  // remove duplicates (if necessary)
  if (params.remove_fastq_duplicates) {
    // collect multiple files in one
    ch_cat_fastq
      .multiMap { meta, reads ->
          r1: [meta, reads[0]]
          r2: [meta, reads[1]]
      }.set{ ch_seqkit_input }

    SEQKIT_RMDUP_R1(ch_seqkit_input.r1)
    SEQKIT_RMDUP_R2(ch_seqkit_input.r2)
    ch_versions = ch_versions.mix(SEQKIT_RMDUP_R1.out.versions)

    ch_trimgalore_input = SEQKIT_RMDUP_R1.out.unique
      .join(SEQKIT_RMDUP_R2.out.unique)
      .map{ meta, r1, r2 -> [meta, [r1, r2]]}

    // Trimming reads
    TRIMGALORE(ch_trimgalore_input)
    ch_versions = ch_versions.mix(TRIMGALORE.out.versions)
  } else {
    // Trimming reads
    TRIMGALORE(ch_cat_fastq)
    ch_versions = ch_versions.mix(TRIMGALORE.out.versions)
  }

  // aligning with bwa: need reads in the same format used with FASTQC, a index file
  // which can be read from BWA_INDEX.out emit channel (https://www.nextflow.io/docs/edge/dsl2.html#process-named-output)
  // third params is if we want to sort data or not (true, so I don't need to SORT
  // with an additional step)
  // BWA_MEM expects: tuple val(meta), path(reads) and tuple val(meta2), path(index)
  // Ensure the genome index channel is provided as a tuple with metadata
    BWA_MEM(
      TRIMGALORE.out.reads,
      PREPARE_GENOME.out.bwa_index.map { meta, idx -> [[id: 'genome'], idx] },
      true
    )
  ch_versions = ch_versions.mix(BWA_MEM.out.versions)

  // Index BAM files produced by BWA_MEM
  SAMTOOLS_INDEX(BWA_MEM.out.cram)
  ch_versions = ch_versions.mix(SAMTOOLS_INDEX.out.versions)

// Prepare positions
ch_positions = Channel.fromPath(params.positions, checkIfExists: true)

// Build mpileup input tuple - one per sample
ch_mpileup_input =
    PREPARE_GENOME.out.genome_fasta
        .combine(ch_positions)
        .combine(BWA_MEM.out.cram)
        .map { combined ->
            def meta_genome = combined[0]
            def genome = combined[1]
            def positions = combined[2]
            def meta_cram = combined[3]
            def cram = combined[4]
            tuple(meta_cram, genome, positions, cram)
        }

// Run samtools mpileup per sample
SAMTOOLS_MPILEUP(ch_mpileup_input)

ch_versions = ch_versions.mix(SAMTOOLS_MPILEUP.out.versions)

//////////////////////////////////////////
// 3. R script channel — single value
//////////////////////////////////////////
ch_rscript = Channel.fromPath("${projectDir}/scripts/pileup_analysis.R").first()

ch_r_analysis_input =
    SAMTOOLS_MPILEUP.out.pileup
        .map { meta, pileup_files -> pileup_files }
        .flatten()
        .combine(ch_rscript)

//////////////////////////////////////////
// 4. Run R analysis per sample
//////////////////////////////////////////
RUN_R_ANALYSIS(
    ch_r_analysis_input.map { it[0] },
    ch_r_analysis_input.map { it[1] }
)

ch_versions = ch_versions.mix(RUN_R_ANALYSIS.out.versions)

//////////////////////////////////////////
// 5. Integrated CpG analysis across all Summary files
//////////////////////////////////////////
ch_r_outputs = Channel.empty()
RUN_R_ANALYSIS.out.each { stream ->
    ch_r_outputs = ch_r_outputs.mix(stream)
}

CPG_ANALYSIS(
    ch_r_outputs
        .flatten()
        .filter { it instanceof Path && it.name.endsWith('_Summary.txt') }
        .collect(),
    params.cpg_target_chr,
    params.cpg_max_snp
)

ch_versions = ch_versions.mix(CPG_ANALYSIS.out.versions)

  // get only the data I need for a MultiQC step
  multiqc_input = FASTQC.out.html.map{it[1]}.ifEmpty([])
        .concat(FASTQC.out.zip.map{it[1]}.ifEmpty([]))
        .concat(TRIMGALORE.out.log.map{it[1]}.ifEmpty([]))
        .collect()
        // .view()

  // prepare multiqc_config file
  multiqc_config = Channel.fromPath(params.multiqc_config)
  multiqc_logo = Channel.fromPath(params.multiqc_logo)

  // calling MultiQC
  MULTIQC(multiqc_input, multiqc_config, [], multiqc_logo)
  ch_versions = ch_versions.mix(MULTIQC.out.versions)

  // return software version
  CUSTOM_DUMPSOFTWAREVERSIONS (
    ch_versions.unique().collectFile(name: 'collated_versions.yml')
  )

}
