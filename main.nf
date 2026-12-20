#!/usr/bin/env nextflow

/*
 * CUT&TAG Processing Pipeline
 * Alignment → peak calling (SEACR | MACS2) → shell QC → motif analysis (HOMER + MEME-ChIP)
 */

nextflow.enable.dsl = 2

// ── Parameters ───────────────────────────────────────────────────────────────
params.input            = "samplesheet.csv"   // columns: sample,rep,fastq_r1,fastq_r2[,is_control]
params.outdir           = "results"
params.genome_index     = "/path/to/bt2-index/mm39"
params.chrom_sizes      = "/path/to/mm39.chrom.sizes"
params.genome_fasta     = "/path/to/mm39.fa"           // required for HOMER + MEME-ChIP
params.picard_jar       = "/path/to/picard-2.8.0.jar"
params.min_mapq         = 10
params.max_frag_size    = 700
params.min_frag_size    = 10
params.run_fastp        = true
// Duplicates are deliberately KEPT in the reference protocol (Picard MarkDuplicates is not run,
// MACS2 uses --keep-dup all). Only change these if you want a different protocol.
params.remove_dups      = false
params.mark_dups        = false
params.spike_in_index   = ""
params.cores            = 8

// ── Peak calling ──────────────────────────────────────────────────────────────
params.peak_caller      = "macs2"            // "macs2" (TF, narrowPeak) or "seacr"
params.seacr_script     = "SEACR_1.3.sh"
params.seacr_norm       = "non"              // "non" | "norm"
params.seacr_stringency = "stringent"        // "stringent" | "relaxed"
params.peak_types       = "control,top0.01"  // SEACR modes (comma-separated)
params.macs2_broad      = false
params.macs2_genome     = "mm"               // hs | mm | ce | dm | <int>
params.macs2_qvalue     = 0.1                // -q used in the original protocol
params.macs2_format     = "BAMPE"

// ── Motif analysis ────────────────────────────────────────────────────────────
params.run_motif        = true               // set false to skip entirely
params.motif_tool       = "both"             // "homer" | "memechip" | "both"
params.homer_genome     = "mm10"             // HOMER genome identifier
params.homer_size       = 200                // window around peak summit (bp)
params.meme_db          = ""                 // path to MEME motif DB (.meme); leave blank for JASPAR auto-download
params.meme_nmotifs     = 10                 // max motifs to report
params.peak_summit_slop = 100               // bp either side of summit for MEME-ChIP input
params.blacklist        = ""                 // optional BED of blacklisted regions, in the SAME assembly as genome_index
                                             // (lift it over beforehand if needed)
params.blacklist_mode   = "flag"             // "flag"   : peaks overlapping the blacklist are only reported (*.blacklisted.*);
                                             //            QC keeps all peaks, motif finding uses the non-blacklisted ones
                                             // "remove" : they are removed from every downstream step
params.motif_peak_type  = ""                 // blank = auto: "macs2" for MACS2, "top0.01" for SEACR

// ── One caller per run: validate before anything starts ───────────────────────
if (!(params.blacklist_mode in ['flag', 'remove'])) {
    error "Unknown --blacklist_mode '${params.blacklist_mode}'. Choose 'flag' or 'remove'."
}
if (!(params.peak_caller in ['macs2', 'seacr'])) {
    error "Unknown --peak_caller '${params.peak_caller}'. Choose 'macs2' or 'seacr'."
}

def caller_info = params.peak_caller == 'macs2' ?
    """MACS2 q-value    : ${params.macs2_qvalue}
MACS2 genome     : ${params.macs2_genome}
MACS2 format     : ${params.macs2_format}
MACS2 broad      : ${params.macs2_broad}""" :
    """SEACR script    : ${params.seacr_script}
SEACR modes      : ${params.peak_types}
SEACR norm       : ${params.seacr_norm}
SEACR stringency : ${params.seacr_stringency}"""

log.info """
==============================================
        CUT&TAG Nextflow Pipeline
==============================================
input           : ${params.input}
outdir          : ${params.outdir}
genome index    : ${params.genome_index}
genome fasta    : ${params.genome_fasta}
min MAPQ        : ${params.min_mapq}
run fastp       : ${params.run_fastp}
duplicates      : ${params.remove_dups ? 'REMOVED' : (params.mark_dups ? 'marked' : 'kept (reference protocol)')}
spike-in index  : ${params.spike_in_index ?: 'disabled'}
peak caller     : ${params.peak_caller}
${caller_info}
blacklist       : ${params.blacklist ?: 'none'}${params.blacklist ? ' (mode: ' + params.blacklist_mode + ')' : ''}
run motif       : ${params.run_motif}
motif tool(s)   : ${params.motif_tool}
==============================================
""".stripIndent()

// ── Samplesheet parser ────────────────────────────────────────────────────────
def parse_samplesheet(csv_path) {
    // Every row is one analysis unit. Any merging of libraries/replicates is done BEFORE the
    // pipeline (see README) and is a decision of the user, not of the pipeline.
    def rows = file(csv_path, checkIfExists: true).splitCsv(header: true)
    def opt     = { row, k -> (row.containsKey(k) && row[k]?.trim()) ? row[k].trim() : null }
    def is_ctrl = { row -> (opt(row, 'is_control') ?: 'false').toBoolean() }
    def id_of   = { row -> "${row.sample}_${row.rep}".toString() }

    def ids = rows.collect { id_of(it) }
    if (ids.unique().size() != ids.size()) {
        throw new IllegalArgumentException("Duplicated sample+rep combinations in ${csv_path}")
    }
    def ctrl_ids = rows.findAll { is_ctrl(it) }.collect { id_of(it) }
    if (!ctrl_ids) {
        throw new IllegalArgumentException("No control found: set is_control=true on at least one row")
    }

    Channel
        .fromList(rows)
        .map { row ->
            def control = null
            if (!is_ctrl(row)) {
                // explicit "control" column wins; otherwise a single control is used for everything
                control = opt(row, 'control') ?: (ctrl_ids.size() == 1 ? ctrl_ids[0] : null)
                if (!control || !(control in ctrl_ids)) {
                    throw new IllegalArgumentException(
                        "'${id_of(row)}': set the 'control' column to one of ${ctrl_ids}")
                }
            }
            def meta = [ id: id_of(row), sample: row.sample, rep: row.rep,
                         is_control: is_ctrl(row), control: control ]
            tuple(meta, file(row.fastq_r1, checkIfExists: true), file(row.fastq_r2, checkIfExists: true))
        }
}

// Pair every treatment file with the file of its control (BAMs or bedgraphs).
def pair_with_control(treat, ctrl) {
    treat
        .map     { m, f -> tuple(m.control, m, f) }
        .combine ( ctrl.map { m, f -> tuple(m.id, f) }, by: 0 )
        .map     { _k, m, f, cf -> tuple(m, f, cf) }
}

// ════════════════════════════════════════════════════════════
//  ALIGNMENT & PRE-PROCESSING
// ════════════════════════════════════════════════════════════

process FASTP {
    tag "${meta.id}"
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: "*.json"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_R1_filtered.fastq.gz"), path("${meta.id}_R2_filtered.fastq.gz"), emit: reads
    path "${meta.id}_fastp.json", emit: report

    script:
    """
    fastp \\
        -i ${r1} -I ${r2} \\
        -o ${meta.id}_R1_filtered.fastq.gz \\
        -O ${meta.id}_R2_filtered.fastq.gz \\
        -j ${meta.id}_fastp.json \\
        --thread ${params.cores}
    """
}

process BOWTIE2_ALIGN {
    tag "${meta.id}"
    publishDir "${params.outdir}/bowtie2_summary", mode: 'copy', pattern: "*.txt"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}.sam"), emit: sam
    path "${meta.id}_bowtie2_summary.txt",   emit: log

    script:
    """
    bowtie2 \\
        --end-to-end --very-sensitive \\
        --no-mixed --no-discordant --phred33 \\
        -I ${params.min_frag_size} -X ${params.max_frag_size} \\
        -p ${params.cores} \\
        -x ${params.genome_index} \\
        -1 ${r1} -2 ${r2} \\
        -S ${meta.id}.sam \\
        2> ${meta.id}_bowtie2_summary.txt
    """
}

process BOWTIE2_SPIKEIN {
    tag "${meta.id} [spike-in]"
    publishDir "${params.outdir}/spikein_summary", mode: 'copy', pattern: "*.txt"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_spikeIn.sam"), emit: sam
    path "${meta.id}_spikeIn_summary.txt",            emit: log

    script:
    """
    bowtie2 \\
        --end-to-end --very-sensitive \\
        --no-mixed --no-discordant --phred33 \\
        -I ${params.min_frag_size} -X ${params.max_frag_size} \\
        -p ${params.cores} \\
        -x ${params.spike_in_index} \\
        -1 ${r1} -2 ${r2} \\
        -S ${meta.id}_spikeIn.sam \\
        2> ${meta.id}_spikeIn_summary.txt
    """
}

process SORT_SAM {
    tag "${meta.id}"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.id}.sorted.sam")

    script:
    """
    java -jar ${params.picard_jar} SortSam \\
        I=${sam} O=${meta.id}.sorted.sam \\
        SORT_ORDER=coordinate
    """
}

process MARK_DUPLICATES {
    tag "${meta.id}"
    publishDir "${params.outdir}/picard_summary", mode: 'copy', pattern: "*.txt"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.id}.dupMarked.sam"), emit: sam
    path "${meta.id}_picard_dupMark.txt",               emit: metrics

    script:
    def remove_flag = params.remove_dups ? "REMOVE_DUPLICATES=true" : ""
    """
    java -jar ${params.picard_jar} MarkDuplicates \\
        I=${sam} O=${meta.id}.dupMarked.sam \\
        ${remove_flag} \\
        METRICS_FILE=${meta.id}_picard_dupMark.txt
    """
}

process FILTER_SAM {
    tag "${meta.id}"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.id}.filtered.bam")

    script:
    """
    samtools view -q ${params.min_mapq} -h ${sam} > ${meta.id}.qfiltered.sam
    samtools view -bS -F 0x04 ${meta.id}.qfiltered.sam > ${meta.id}.filtered.bam
    """
}

process SORT_BAM {
    tag "${meta.id}"
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"),     emit: bam
    tuple val(meta), path("${meta.id}.sorted.bam.bai"), emit: bai

    script:
    """
    samtools sort ${bam} > ${meta.id}.sorted.bam
    samtools index ${meta.id}.sorted.bam
    """
}

process BEDGRAPH {
    tag "${meta.id}"
    publishDir "${params.outdir}/bedgraph", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.bedgraph"), emit: bedgraph

    script:
    """
    bedtools genomecov -pc -bg -ibam ${bam} > ${meta.id}.bedgraph
    """
}

// ════════════════════════════════════════════════════════════
//  PEAK CALLING: SEACR
// ════════════════════════════════════════════════════════════

process SEACR_CALL {
    tag "${meta.id} [SEACR:${peak_type}]"
    publishDir "${params.outdir}/peakCalling/SEACR", mode: 'copy'

    input:
    tuple val(meta), path(bedgraph), path(ctrl_bg), val(peak_type)

    output:
    tuple val(meta), val(peak_type), path("${meta.id}_seacr_${peak_type}.peaks.stringent.bed"), emit: peaks
    tuple val(meta), val(peak_type), path("${meta.id}_seacr_${peak_type}.peaks.relaxed.bed"),   emit: peaks_relaxed

    script:
    def threshold = (peak_type == "control") ? ctrl_bg.name : "0.01"
    """
    bash ${params.seacr_script} \\
        ${bedgraph} \\
        ${threshold} \\
        ${params.seacr_norm} \\
        ${params.seacr_stringency} \\
        ${meta.id}_seacr_${peak_type}.peaks

    # Normalise output filename (SEACR version-dependent .bed extension)
    for mode in stringent relaxed; do
        f="${meta.id}_seacr_${peak_type}.peaks.\${mode}"
        [ -f "\${f}" ] && mv "\${f}" "\${f}.bed" || true
    done
    """
}

// ════════════════════════════════════════════════════════════
//  PEAK CALLING: MACS2
// ════════════════════════════════════════════════════════════

process MACS2_CALL {
    tag "${meta.id} [MACS2]"
    publishDir "${params.outdir}/peakCalling/MACS2", mode: 'copy'

    input:
    tuple val(meta), path(treatment_bam), path(control_bam)

    output:
    tuple val(meta), val("macs2"), path("${meta.id}_peaks.narrowPeak"), emit: peaks,   optional: true
    tuple val(meta), val("macs2"), path("${meta.id}_peaks.broadPeak"),  emit: broad,   optional: true
    tuple val(meta), val("macs2"), path("${meta.id}_peaks.xls"),        emit: xls
    tuple val(meta), val("macs2"), path("${meta.id}_summits.bed"),      emit: summits, optional: true

    script:
    def broad_flag = params.macs2_broad ? "--broad" : ""
    def ctrl_flag  = control_bam.name != "NO_CONTROL" ? "-c ${control_bam}" : ""
    """
    macs2 callpeak \\
        -t ${treatment_bam} \\
        ${ctrl_flag} \\
        -f ${params.macs2_format} \\
        -g ${params.macs2_genome} \\
        -q ${params.macs2_qvalue} \\
        ${broad_flag} \\
        --keep-dup all \\
        --outdir . \\
        -n ${meta.id}
    """
}

process BLACKLIST_FILTER {
    tag "${meta.id} [${peak_type}]"
    publishDir "${params.outdir}/peakCalling/blacklist", mode: 'copy'

    input:
    tuple val(meta), val(peak_type), path(bed)
    path(blacklist)

    output:
    tuple val(meta), val(peak_type), path("*.noBL.*"),        emit: kept
    tuple val(meta), val(peak_type), path("*.blacklisted.*"), emit: flagged
    path "${meta.id}_${peak_type}.blacklist.tsv",             emit: summary

    script:
    def kept    = "${bed.baseName}.noBL.${bed.extension}"
    def flagged = "${bed.baseName}.blacklisted.${bed.extension}"
    """
    # peaks and blacklist must use the same chromosome names (Ensembl "1" vs UCSC "chr1"),
    # otherwise bedtools silently finds no overlap
    cut -f1 ${bed}       | sort -u > peak_chroms.txt
    cut -f1 ${blacklist} | sort -u > blacklist_chroms.txt
    if [ -s peak_chroms.txt ] && [ -z "\$(comm -12 peak_chroms.txt blacklist_chroms.txt)" ]; then
        echo "ERROR: no chromosome name shared between the peaks and the blacklist (naming mismatch, e.g. 1 vs chr1)" >&2
        exit 1
    fi

    # peaks overlapping a blacklisted region (any overlap) and peaks that do not
    bedtools intersect -u -a ${bed} -b ${blacklist} > ${flagged}
    bedtools intersect -v -a ${bed} -b ${blacklist} > ${kept}

    n_in=\$(grep -c -v '^#' ${bed} || true)
    n_flag=\$(grep -c -v '^#' ${flagged} || true)
    n_kept=\$(grep -c -v '^#' ${kept} || true)
    printf 'Sample\tReplicate\tPeakType\tMode\tPeaks\tBlacklisted\tNotBlacklisted\n' > ${meta.id}_${peak_type}.blacklist.tsv
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${meta.sample}" "${meta.rep}" "${peak_type}" "${params.blacklist_mode}" \\
        "\${n_in}" "\${n_flag}" "\${n_kept}" >> ${meta.id}_${peak_type}.blacklist.tsv
    """
}

// ════════════════════════════════════════════════════════════
//  QC  (shell / bedtools / samtools — no R required)
// ════════════════════════════════════════════════════════════

/*
 * PEAK_STATS
 * Per-sample: count peaks, compute widths, write TSVs.
 * Input: (meta, peak_type, peak_bed)
 * Output: per-sample TSVs that are later merged by MERGE_QC.
 */
process PEAK_STATS {
    tag "${meta.id} [${peak_type}]"

    input:
    tuple val(meta), val(peak_type), path(bed)

    output:
    tuple val(meta), val(peak_type), path("${meta.id}_${peak_type}.peak_counts.tsv"), emit: counts
    tuple val(meta), val(peak_type), path("${meta.id}_${peak_type}.peak_widths.tsv"), emit: widths

    script:
    """
    # Peak count
    n=\$(grep -c -v '^#' ${bed} || true)
    printf 'Sample\tReplicate\tPeakType\tPeakN\n'   > ${meta.id}_${peak_type}.peak_counts.tsv
    printf '%s\t%s\t%s\t%s\n' "${meta.sample}" "${meta.rep}" "${peak_type}" "\${n}" \\
        >> ${meta.id}_${peak_type}.peak_counts.tsv

    # Peak widths (col3 - col2)
    printf 'Sample\tReplicate\tPeakType\tWidth\n'   > ${meta.id}_${peak_type}.peak_widths.tsv
    grep -v '^#' ${bed} | awk -v s="${meta.sample}" -v r="${meta.rep}" -v t="${peak_type}" \\
        'BEGIN{OFS="\t"} \$3>\$2 {print s, r, t, \$3-\$2}' \\
        >> ${meta.id}_${peak_type}.peak_widths.tsv
    """
}

/*
 * PEAK_REPRODUCIBILITY
 * For each (sample, peak_type) group: intersect all replicate BEDs with
 * bedtools intersect -u and report the overlap count.
 *
 * Input: all (meta, peak_type, bed) tuples grouped by (sample, peak_type)
 */
process PEAK_REPRODUCIBILITY {
    tag "${sample_id} [${peak_type}]"
    publishDir "${params.outdir}/QC", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(sample_id), val(peak_type), path(beds)   // beds = list of BED files for this group

    output:
    path "${sample_id}_${peak_type}.reproducibility.tsv", emit: reprod_tsv

    script:
    """
    # Sort files so the order is deterministic
    readarray -t BEDFILES < <(ls *.bed *.narrowPeak *.broadPeak 2>/dev/null | sort)
    n_reps=\${#BEDFILES[@]}

    if [[ \$n_reps -lt 2 ]]; then
        # Only one replicate — write NA row
        printf 'Sample\tPeakType\tReplicate\tPeakN\tPeakReprodN\tPeakReprodPct\n' \\
            > ${sample_id}_${peak_type}.reproducibility.tsv
        n=\$(grep -c -v '^#' "\${BEDFILES[0]}" || true)
        printf '%s\t%s\tNA\t%s\tNA\tNA\n' "${sample_id}" "${peak_type}" "\${n}" \\
            >> ${sample_id}_${peak_type}.reproducibility.tsv
        exit 0
    fi

    # Iteratively intersect: start from rep1, keep only peaks overlapping next rep
    cp "\${BEDFILES[0]}" overlap_current.bed
    for (( i=1; i<\$n_reps; i++ )); do
        bedtools intersect -u -a overlap_current.bed -b "\${BEDFILES[\$i]}" \\
            > overlap_next.bed
        mv overlap_next.bed overlap_current.bed
    done

    reprod_n=\$(grep -c -v '^#' overlap_current.bed || true)

    # Write one row per replicate (reproducibility denominator = that rep's peak count)
    printf 'Sample\tPeakType\tReplicate\tPeakN\tPeakReprodN\tPeakReprodPct\n' \\
        > ${sample_id}_${peak_type}.reproducibility.tsv

    for bed in "\${BEDFILES[@]}"; do
        rep=\$(basename "\${bed}" | sed -E 's/.*_(rep[0-9]+).*/\\1/')
        n=\$(grep -c -v '^#' "\${bed}" || true)
        pct=\$(awk "BEGIN { printf \\"%.2f\\", (\$n > 0 ? \${reprod_n}/\${n}*100 : 0) }")
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' \\
            "${sample_id}" "${peak_type}" "\${rep}" "\${n}" "\${reprod_n}" "\${pct}" \\
            >> ${sample_id}_${peak_type}.reproducibility.tsv
    done
    """
}

/*
 * FRIP
 * Fraction of Reads / fragments In Peaks using bedtools intersect + samtools flagstat.
 * One process per sample × peak_type combination.
 *
 * Input: (meta, peak_type, bed, bam, bai)
 */
process FRIP {
    tag "${meta.id} [${peak_type}]"

    input:
    tuple val(meta), val(peak_type), path(bed), path(bam), path(bai)

    output:
    path "${meta.id}_${peak_type}.frip.tsv", emit: frip_tsv

    script:
    """
    # Total mapped read pairs (fragments) via samtools flagstat
    total_reads=\$(samtools flagstat ${bam} | awk '/properly paired/ {print \$1}')
    # Halve to get fragments (each pair counted once)
    total_frags=\$(( total_reads / 2 ))

    # Reads overlapping peaks (count read pairs, not individual reads)
    in_peak_reads=\$(samtools view -c -L ${bed} -f 0x2 ${bam})
    in_peak_frags=\$(( in_peak_reads / 2 ))

    frip=\$(awk "BEGIN { printf \\"%.4f\\", (\${total_frags} > 0 ? \${in_peak_frags}/\${total_frags}*100 : 0) }")

    printf 'Sample\tReplicate\tPeakType\tTotalFragments\tFragsInPeaks\tFRiP\n' \\
        > ${meta.id}_${peak_type}.frip.tsv
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' \\
        "${meta.sample}" "${meta.rep}" "${peak_type}" \\
        "\${total_frags}" "\${in_peak_frags}" "\${frip}" \\
        >> ${meta.id}_${peak_type}.frip.tsv
    """
}

/*
 * MERGE_QC
 * Concatenates all per-sample TSVs and produces a single summary TSV per metric.
 * A lightweight awk plot summary is also written (no R needed).
 */
process MERGE_QC {
    publishDir "${params.outdir}/QC", mode: 'copy'

    input:
    path(count_tsvs)   // all *.peak_counts.tsv
    path(width_tsvs)   // all *.peak_widths.tsv
    path(frip_tsvs)    // all *.frip.tsv
    // reproducibility TSVs are already published directly by PEAK_REPRODUCIBILITY

    output:
    path "peak_counts.tsv",  emit: peak_counts
    path "peak_widths.tsv",  emit: peak_widths
    path "frip_scores.tsv",  emit: frip
    path "qc_summary.txt",   emit: summary

    script:
    """
    # Merge peak counts (keep header once)
    head -1 \$(ls *.peak_counts.tsv | head -1) > peak_counts.tsv
    for f in *.peak_counts.tsv; do tail -n +2 "\$f"; done >> peak_counts.tsv

    # Merge peak widths
    head -1 \$(ls *.peak_widths.tsv | head -1) > peak_widths.tsv
    for f in *.peak_widths.tsv; do tail -n +2 "\$f"; done >> peak_widths.tsv

    # Merge FRiP scores
    head -1 \$(ls *.frip.tsv | head -1) > frip_scores.tsv
    for f in *.frip.tsv; do tail -n +2 "\$f"; done >> frip_scores.tsv

    # Plain-text QC summary
    {
        echo "=============================="
        echo " CUT&TAG QC Summary"
        echo "=============================="
        echo ""
        echo "--- Peak Counts ---"
        column -t peak_counts.tsv
        echo ""
        echo "--- FRiP Scores ---"
        column -t frip_scores.tsv
        echo ""
        echo "--- Peak Width Summary (per sample×type) ---"
        awk 'NR>1 {sum[\$1"_"\$3]+=\$4; n[\$1"_"\$3]++; \
             if(\$4>mx[\$1"_"\$3]) mx[\$1"_"\$3]=\$4; \
             if(mn[\$1"_"\$3]=="" || \$4<mn[\$1"_"\$3]) mn[\$1"_"\$3]=\$4} \
             END {printf "%-30s %10s %10s %10s\\n","Group","MeanWidth","MinWidth","MaxWidth"; \
             for(k in sum) printf "%-30s %10.0f %10.0f %10.0f\\n",k,sum[k]/n[k],mn[k],mx[k]}' \\
             peak_widths.tsv | sort
    } > qc_summary.txt

    cat qc_summary.txt
    """
}

// ════════════════════════════════════════════════════════════
//  MOTIF ANALYSIS
// ════════════════════════════════════════════════════════════

/*
 * PEAK_SUMMIT_FASTA
 * Extracts a fixed-width window around each peak summit (col2+col10 for
 * narrowPeak, midpoint for BED) and produces a FASTA for MEME-ChIP.
 */
process PEAK_SUMMIT_FASTA {
    tag "${meta.id} [${peak_type}]"

    input:
    tuple val(meta), val(peak_type), path(bed)

    output:
    tuple val(meta), val(peak_type), path("${meta.id}_${peak_type}.summits.fa"), emit: fasta

    script:
    def slop = params.peak_summit_slop
    """
    # Determine summit column: narrowPeak (10-col) uses col2+col10; BED uses midpoint
    ncols=\$(awk 'NR==1{print NF; exit}' ${bed})

    if [[ "\${ncols}" -ge 10 ]]; then
        # narrowPeak: summit = chromStart + col10
        awk 'OFS="\t" { summit=\$2+\$10; print \$1, summit, summit }' ${bed}
    else
        # BED: summit = midpoint
        awk 'OFS="\t" { mid=int((\$2+\$3)/2); print \$1, mid, mid }' ${bed}
    fi | \\
    bedtools slop -i stdin -g ${params.chrom_sizes} -b ${slop} | \\
    bedtools getfasta -fi ${params.genome_fasta} -bed stdin -fo ${meta.id}_${peak_type}.summits.fa
    """
}

/*
 * HOMER_MOTIF
 * Runs HOMER findMotifsGenome on a peak BED file.
 * Outputs the full HOMER results directory.
 */
process HOMER_MOTIF {
    tag "${meta.id} [${peak_type}]"
    publishDir "${params.outdir}/motif/HOMER/${meta.id}_${peak_type}", mode: 'copy'

    input:
    tuple val(meta), val(peak_type), path(bed)

    output:
    path "homer_results/", emit: homer_dir

    script:
    """
    mkdir -p homer_results

    # Convert BED to HOMER peak format (chr start end name score strand)
    awk 'OFS="\t" {print \$1, \$2, \$3, NR, (NF>=5?\$5:0), "+"}' ${bed} \\
        > homer_peaks.txt

    findMotifsGenome.pl \\
        homer_peaks.txt \\
        ${params.homer_genome} \\
        homer_results/ \\
        -size ${params.homer_size} \\
        -p ${params.cores} \\
        -nomotif        \\
    || true  # HOMER exits non-zero when no motifs pass threshold; don't fail pipeline

    # Re-run motif finding (previous was background prep; now find enriched motifs)
    findMotifsGenome.pl \\
        homer_peaks.txt \\
        ${params.homer_genome} \\
        homer_results/ \\
        -size ${params.homer_size} \\
        -p ${params.cores}
    """
}

/*
 * MEMECHIP_MOTIF
 * Runs MEME-ChIP on the summit FASTA produced by PEAK_SUMMIT_FASTA.
 * Optionally uses a supplied motif database; otherwise downloads JASPAR.
 */
process MEMECHIP_MOTIF {
    tag "${meta.id} [${peak_type}]"
    publishDir "${params.outdir}/motif/MEME-ChIP/${meta.id}_${peak_type}", mode: 'copy'

    input:
    tuple val(meta), val(peak_type), path(fasta)

    output:
    path "memechip_results/", emit: meme_dir

    script:
    def db_flag = params.meme_db ? "-db ${params.meme_db}" : ""
    """
    mkdir -p memechip_results

    meme-chip \\
        -oc memechip_results \\
        -meme-nmotifs ${params.meme_nmotifs} \\
        -meme-p ${params.cores} \\
        ${db_flag} \\
        ${fasta}
    """
}

// ════════════════════════════════════════════════════════════
//  WORKFLOW
// ════════════════════════════════════════════════════════════

// ════════════════════════════════════════════════════════════
//  PEAK-CALLING SUBWORKFLOWS  (exactly one runs per execution)
//  take (meta, bam)  →  emit peaks = (meta, peak_type, peak_file)
// ════════════════════════════════════════════════════════════

workflow MACS2_PEAKS {
    take:
    bams

    main:
    treatment_bams = bams.filter { meta, _bam -> !meta.is_control }
    control_bams   = bams.filter { meta, _bam ->  meta.is_control }

    called    = MACS2_CALL( pair_with_control(treatment_bams, control_bams) )
    all_peaks = called.peaks.mix(called.broad)

    emit:
    peaks = all_peaks
}

workflow SEACR_PEAKS {
    take:
    bams

    main:
    bedgraphs = BEDGRAPH(bams).bedgraph

    treatment_bgs = bedgraphs.filter { meta, _bg -> !meta.is_control }
    control_bgs   = bedgraphs.filter { meta, _bg ->  meta.is_control }
    peak_type_ch  = Channel.of( params.peak_types.tokenize(',') ).flatten()

    called = SEACR_CALL( pair_with_control(treatment_bgs, control_bgs).combine(peak_type_ch) )

    emit:
    peaks = called.peaks
}

// ════════════════════════════════════════════════════════════
//  MAIN WORKFLOW
// ════════════════════════════════════════════════════════════

workflow {

    // 1. Samplesheet (one row = one analysis unit)
    raw_reads = parse_samplesheet(params.input)

    // 2. Optional trimming
    reads_to_align = params.run_fastp ? FASTP(raw_reads).reads : raw_reads

    // 3. Alignment
    aligned = BOWTIE2_ALIGN(reads_to_align)
    if (params.spike_in_index) { BOWTIE2_SPIKEIN(reads_to_align) }

    // 4. SAM → BAM  (duplicates kept unless mark_dups / remove_dups are set)
    sorted_sam = SORT_SAM(aligned.sam)
    sam_for_filter = (params.remove_dups || params.mark_dups)
        ? MARK_DUPLICATES(sorted_sam).sam
        : sorted_sam
    sorted_bam = SORT_BAM( FILTER_SAM(sam_for_filter) )

    // 5. Peak calling: ONE caller per run, everything downstream is caller-agnostic
    if (params.peak_caller == 'macs2') {
        called_peaks = MACS2_PEAKS(sorted_bam.bam).peaks
    } else {
        called_peaks = SEACR_PEAKS(sorted_bam.bam).peaks
    }

    // 5b. Optional blacklist handling (after peak calling, before QC and motif finding)
    if (params.blacklist) {
        bl        = BLACKLIST_FILTER(called_peaks, file(params.blacklist, checkIfExists: true))
        peaks_ch  = params.blacklist_mode == 'remove' ? bl.kept : called_peaks   // QC input
        motif_src = bl.kept                                                      // motif finding input
    } else {
        peaks_ch  = called_peaks
        motif_src = called_peaks
    }

    // 6. QC ─────────────────────────────────────────────────
    peak_stats = PEAK_STATS(peaks_ch)

    reprod_input = peaks_ch
        .map { meta, peak_type, bed -> tuple("${meta.sample}", peak_type, bed) }
        .groupTuple(by: [0, 1])

    PEAK_REPRODUCIBILITY(reprod_input)

    bam_by_id = sorted_bam.bam
        .filter { meta, _bam -> !meta.is_control }
        .map    { meta, bam  -> tuple(meta.id, meta, bam) }

    bai_by_id = sorted_bam.bai
        .filter { meta, _bai -> !meta.is_control }
        .map    { meta, bai  -> tuple(meta.id, bai) }

    frip_input = peaks_ch
        .map  { meta, peak_type, bed -> tuple(meta.id, meta, peak_type, bed) }
        .join ( bam_by_id, by: 0 )
        .join ( bai_by_id, by: 0 )
        .map  { _id, meta, peak_type, bed, _meta2, bam, bai ->
                tuple(meta, peak_type, bed, bam, bai) }

    frip_results = FRIP(frip_input)

    MERGE_QC(
        peak_stats.counts.map { _m, _t, f -> f }.collect(),
        peak_stats.widths.map { _m, _t, f -> f }.collect(),
        frip_results.frip_tsv.collect()
    )

    // 7. Motif analysis ──────────────────────────────────────
    if (params.run_motif) {

        def motif_type = params.motif_peak_type ?:
            (params.peak_caller == 'macs2' ? 'macs2' : 'top0.01')

        motif_peaks = motif_src
            .filter { _meta, peak_type, _bed -> peak_type == motif_type }

        if (params.motif_tool in ['homer', 'both']) {
            HOMER_MOTIF(motif_peaks)
        }
        if (params.motif_tool in ['memechip', 'both']) {
            summit_fastas = PEAK_SUMMIT_FASTA(motif_peaks)
            MEMECHIP_MOTIF(summit_fastas.fasta)
        }
    }
}

// ── Record the exact configuration of every run (for methods / reproducibility) ──
workflow.onComplete {
    def info = file("${params.outdir}/pipeline_info/run_params.json")
    info.parent.mkdirs()
    info.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson([
        nextflow_version : nextflow.version.toString(),
        command_line     : workflow.commandLine,
        profile          : workflow.profile,
        success          : workflow.success,
        params           : params.collectEntries { k, v -> [(k): v.toString()] }
    ]))
}
