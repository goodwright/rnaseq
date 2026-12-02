#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Flow wrapper: genome preparation only
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Builds every reference file and index the RNA-Seq pipeline can take as input
    (gene BED, transcript FASTA, STAR, RSEM, HISAT2 and Salmon indices) so that later
    RNA-Seq runs can reuse them. The form Flow shows for it is
    flow/schema/prepare_genome.json.

    Test with:
        nextflow run ./prepare_genome.nf -profile docker,test -c ./flow/conf/test_wrapper.config --save_reference --outdir ./results
----------------------------------------------------------------------------------------
*/

include { PREPARE_GENOME            } from './subworkflows/local/prepare_genome'
include { HISAT2_EXTRACTSPLICESITES } from './modules/nf-core/hisat2/extractsplicesites'
include { HISAT2_BUILD              } from './modules/nf-core/hisat2/build'

// main.nf fills these from --genome (iGenomes); this wrapper only takes explicit files.
// Values given on the command line or in a config take precedence over these defaults.
params.fasta            = null
params.gtf              = null
params.additional_fasta = null
params.transcript_fasta = null

workflow {

    main:
    if (!params.fasta || !params.gtf) {
        error("Genome preparation needs both --fasta and --gtf.")
    }

    //
    // SUBWORKFLOW: Reference files (filtered GTF, gene BED, transcript FASTA) and the
    // STAR, RSEM and Salmon indices.
    // PREPARE_GENOME builds for one aligner and one pseudo-aligner per call:
    // 'star_rsem' gives the STAR and RSEM indices, 'salmon' the Salmon index.
    //
    PREPARE_GENOME (
        params.fasta,
        params.gtf,
        null,                              // gff
        params.additional_fasta,
        params.transcript_fasta,
        null,                              // gene_bed: always derived from the GTF
        null,                              // splicesites
        null,                              // bbsplit_fasta_list
        null,                              // sortmerna_fasta_list: no rRNA references here
        null,                              // star_index
        null,                              // rsem_index
        null,                              // salmon_index
        null,                              // kallisto_index
        null,                              // hisat2_index
        null,                              // bowtie2_index
        null,                              // bbsplit_index
        null,                              // sortmerna_index
        null,                              // kraken_db
        params.gencode,
        params.gffread_transcript_fasta,
        params.featurecounts_group_type,
        'star_rsem',                       // aligner -> STAR + RSEM
        'salmon',                          // pseudo_aligner -> Salmon
        params.skip_gtf_filter,
        true,                              // skip_bbsplit
        null,                              // ribo_removal_tool
        false,                             // skip_alignment
        false,                             // skip_pseudo_alignment
        false,                             // use_sentieon_star
        false,                             // use_parabricks_star
        null,                              // contaminant_screening
        false,                             // prokaryotic
        false                              // star_index_legacy
    )

    //
    // MODULES: HISAT2 splice sites and index, from the same FASTA and GTF.
    // Same calls as the 'hisat2' branch of PREPARE_GENOME; made here because a second
    // call of PREPARE_GENOME would repeat all the reference steps above.
    //
    ch_gtf = PREPARE_GENOME.out.gtf.map { gtf -> [ [:], gtf ] }

    HISAT2_EXTRACTSPLICESITES ( ch_gtf )

    HISAT2_BUILD (
        PREPARE_GENOME.out.fasta.map { fasta -> [ [:], fasta ] },
        ch_gtf,
        HISAT2_EXTRACTSPLICESITES.out.txt.map { _meta, splicesites -> [ [:], splicesites ] }
    )
}
