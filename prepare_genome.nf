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
        nextflow run ./prepare_genome.nf -profile docker,test --save_reference --outdir ./results
----------------------------------------------------------------------------------------
*/

include { PREPARE_GENOME_REFERENCES                               } from './subworkflows/local/prepare_genome_references'
include { PREPARE_GENOME_INDICES                                  } from './subworkflows/local/prepare_genome_indices'
include { PREPARE_GENOME_INDICES as PREPARE_GENOME_INDICES_HISAT2 } from './subworkflows/local/prepare_genome_indices'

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
    // SUBWORKFLOW: Uncompress / derive reference files (filtered GTF, gene BED, transcript FASTA, FASTA index)
    //
    PREPARE_GENOME_REFERENCES (
        params.fasta,
        params.gtf,
        null,                              // gff
        params.additional_fasta,
        params.transcript_fasta,
        null,                              // gene_bed: always derived from the GTF
        null,                              // sortmerna_fasta_list: no rRNA references here
        null,                              // kraken_db
        params.gencode,
        params.gffread_transcript_fasta,
        params.featurecounts_group_type,
        'star_rsem',                       // aligner (only used to decide whether to filter the GTF)
        'salmon',                          // pseudo_aligner (same)
        params.skip_gtf_filter,
        null,                              // ribo_removal_tool
        false,                             // skip_alignment
        false,                             // skip_pseudo_alignment
        false,                             // use_sentieon_star
        null,                              // contaminant_screening
        false                              // prokaryotic
    )

    //
    // SUBWORKFLOW: Build the indices.
    // PREPARE_GENOME_INDICES builds for one aligner per call, so it is called twice:
    // 'star_rsem' gives the STAR and RSEM indices (plus Salmon as pseudo-aligner),
    // 'hisat2' gives the HISAT2 index and splice sites.
    //
    PREPARE_GENOME_INDICES (
        PREPARE_GENOME_REFERENCES.out.fasta_fai,
        PREPARE_GENOME_REFERENCES.out.gtf,
        PREPARE_GENOME_REFERENCES.out.transcript_fasta,
        PREPARE_GENOME_REFERENCES.out.rrna_fastas,
        true,                              // fasta_provided
        null,                              // splicesites
        null,                              // bbsplit_fasta_list
        null,                              // star_index
        null,                              // rsem_index
        null,                              // salmon_index
        null,                              // kallisto_index
        null,                              // hisat2_index
        null,                              // bowtie2_index
        null,                              // bbsplit_index
        null,                              // sortmerna_index
        null,                              // bowtie2_rrna_index
        'star_rsem',                       // aligner -> STAR + RSEM
        'salmon',                          // pseudo_aligner -> Salmon
        true,                              // skip_bbsplit
        null,                              // ribo_removal_tool
        false,                             // skip_alignment
        false,                             // skip_pseudo_alignment
        false,                             // use_sentieon_star
        false,                             // use_parabricks_star
        false,                             // star_index_legacy
        params.hisat2_build_memory,
        false                              // any_auto_strandedness
    )

    PREPARE_GENOME_INDICES_HISAT2 (
        PREPARE_GENOME_REFERENCES.out.fasta_fai,
        PREPARE_GENOME_REFERENCES.out.gtf,
        PREPARE_GENOME_REFERENCES.out.transcript_fasta,
        PREPARE_GENOME_REFERENCES.out.rrna_fastas,
        true,                              // fasta_provided
        null,                              // splicesites
        null,                              // bbsplit_fasta_list
        null,                              // star_index
        null,                              // rsem_index
        null,                              // salmon_index
        null,                              // kallisto_index
        null,                              // hisat2_index
        null,                              // bowtie2_index
        null,                              // bbsplit_index
        null,                              // sortmerna_index
        null,                              // bowtie2_rrna_index
        'hisat2',                          // aligner -> HISAT2 + splice sites
        null,                              // pseudo_aligner
        true,                              // skip_bbsplit
        null,                              // ribo_removal_tool
        false,                             // skip_alignment
        false,                             // skip_pseudo_alignment
        false,                             // use_sentieon_star
        false,                             // use_parabricks_star
        false,                             // star_index_legacy
        params.hisat2_build_memory,
        false                              // any_auto_strandedness
    )
}
