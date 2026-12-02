//
// Flow: coverage of uniquely mapped reads, made the way the ENCODE RNA-seq pipeline makes its
// "signal of unique reads" tracks (STAR --runMode inputAlignmentsFromBAM --outWigType bedGraph),
// with an optional copy scaled to 1 million reads of 100 nt.
//
process STAR_SIGNAL_UNIQUE {
    tag "${meta.id}"
    label 'process_low'

    // Same container as modules/nf-core/star/align (STAR, samtools, gawk)
    conda "${moduleDir}/../../nf-core/star/align/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/26/268b4c9c6cbf8fa6606c9b7fd4fafce18bf2c931d1a809a0ce51b105ec06c89d/data' :
        'community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4' }"

    input:
    tuple val(meta), path(bam)   // coordinate-sorted, with the NH attribute (STAR, HISAT2)
    val normalise                // boolean: also write bedGraphs scaled to 1 million reads of 100 nt

    output:
    tuple val(meta), path("*.unique.bedGraph")             , emit: combined
    tuple val(meta), path("*.unique.forward.bedGraph")     , emit: forward     , optional: true
    tuple val(meta), path("*.unique.reverse.bedGraph")     , emit: reverse     , optional: true
    tuple val(meta), path("*.unique.norm.bedGraph")        , emit: norm_combined, optional: true
    tuple val(meta), path("*.unique.norm.forward.bedGraph"), emit: norm_forward, optional: true
    tuple val(meta), path("*.unique.norm.reverse.bedGraph"), emit: norm_reverse, optional: true
    tuple val(meta), path("*.unique.norm_factor.tsv")      , emit: factor
    tuple val("${task.process}"), val('star'), eval('STAR --version | sed "s/STAR_//"'), topic: versions, emit: versions_star

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def stranded = meta.strandedness in ['forward', 'reverse']
    // STAR writes str1 for fragments whose first read is on the + strand and str2 for the others.
    // In a forward-stranded library the first read has the sense of the transcript, so str1 is the
    // + (forward) strand; in a reverse-stranded (dUTP) library it is the other way round.
    def fwd      = meta.strandedness == 'reverse' ? 'str2' : 'str1'
    def rev      = meta.strandedness == 'reverse' ? 'str1' : 'str2'
    def buffer   = task.memory ? "--buffer-size=${Math.max(1, task.memory.toGiga().intdiv(4))}G" : ''
    def sort_cmd = "LC_ALL=C sort ${buffer} -T . -k1,1 -k2,2n"
    """
    STAR \\
        --runMode inputAlignmentsFromBAM \\
        --inputBAMfile ${bam} \\
        --outWigType bedGraph \\
        --outWigStrand Unstranded \\
        --outWigNorm None \\
        --outFileNamePrefix both.
    ${sort_cmd} both.Signal.Unique.str1.out.bg > ${prefix}.unique.bedGraph

    if ${stranded}; then
        STAR \\
            --runMode inputAlignmentsFromBAM \\
            --inputBAMfile ${bam} \\
            --outWigType bedGraph \\
            --outWigStrand Stranded \\
            --outWigNorm None \\
            --outFileNamePrefix stranded.
        ${sort_cmd} stranded.Signal.Unique.${fwd}.out.bg > ${prefix}.unique.forward.bedGraph
        ${sort_cmd} stranded.Signal.Unique.${rev}.out.bg > ${prefix}.unique.reverse.bedGraph
    fi
    rm -f both.Signal.*.bg stranded.Signal.*.bg

    # Scale so that the signal of both strands together sums to 1 million reads of 100 nt
    # (1e8), the normalisation the first AlphaGenome paper applied to ENCODE's bigWigs.
    gawk 'BEGIN { OFS = "\\t" } { s += (\$3 - \$2) * \$4 } END {
        print "sample", "unique_read_bases", "scale_factor"
        printf "%s\\t%.0f\\t%.10g\\n", "${meta.id}", s, (s > 0 ? 1e8 / s : 0)
    }' ${prefix}.unique.bedGraph > ${prefix}.unique.norm_factor.tsv

    if ${normalise}; then
        factor=\$(gawk 'NR == 2 { print \$3 }' ${prefix}.unique.norm_factor.tsv)
        for bg in ${prefix}.unique.bedGraph ${prefix}.unique.forward.bedGraph ${prefix}.unique.reverse.bedGraph; do
            [ -f "\$bg" ] || continue
            out=\$(echo "\$bg" | sed 's/\\.unique\\./.unique.norm./')
            gawk -v f="\$factor" 'BEGIN { OFS = "\\t" } { print \$1, \$2, \$3, sprintf("%.6g", \$4 * f) }' "\$bg" > "\$out"
        done
    fi
    """

    stub:
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def stranded = meta.strandedness in ['forward', 'reverse']
    """
    touch ${prefix}.unique.bedGraph ${prefix}.unique.norm_factor.tsv
    if ${stranded}; then touch ${prefix}.unique.forward.bedGraph ${prefix}.unique.reverse.bedGraph; fi
    if ${normalise}; then
        touch ${prefix}.unique.norm.bedGraph
        if ${stranded}; then touch ${prefix}.unique.norm.forward.bedGraph ${prefix}.unique.norm.reverse.bedGraph; fi
    fi
    """
}
