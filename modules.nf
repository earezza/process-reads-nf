/*
 * ===================================================
 *  Process Reads Pipeline - process definitions
 * ===================================================
 * Resource requests (cpus/memory/time) are intentionally NOT hardcoded here -
 * they are assigned centrally per label in nextflow.config so the same
 * modules run efficiently on a laptop (-profile standard) or a SLURM cluster
 * (-profile slurm) without editing this file.
 */

// Groovy helper: Nextflow presents a `path` input as a single Path when only
// one file is staged, and as a List<Path> when several are. Normalize to a
// List so processes behave the same for paired-end (2 files) and single-end
// (1 file) reads.
def asList(x) { return (x instanceof List) ? x : [x] }

// Each sample's original reads directory (the --target or --control path), so
// every output is published next to the raw reads. A process's `sample` input is
// the staged copy of that directory, which on its own carries only the folder
// name - used directly in publishDir it would resolve against the launch
// directory and create a second folder there.
def readsDir(sample) {
    def match = [params.target, params.control]
        .findAll { d -> d instanceof CharSequence && d }
        .collect { d -> file(d as String) }
        .find { d -> d.name == sample.name }
    return match ? match.toString() : sample.name
}

// --merge with single-end reads: every fastq.gz in a sample's directory is a
// separate library, processed on its own up to its final BAM; the per-file BAMs
// are then merged into the sample's BAM (MERGE_BAMS). Per-file outputs are
// named after the file (rep1.fastq.gz -> rep1); otherwise after the sample
// directory, as without --merge.
def isMerge() {
    return params.merge && params.reads_type != 'paired'
}
def readsId(f) {
    return f.name.replaceAll('(_trimmed)?\\.(fastq|fq)(\\.gz)?$', '')
}
def unitName(sample, reads) {
    return isMerge() ? readsId(asList(reads)[0]) : sample.simpleName
}
def unitTag(sample, reads) {
    return isMerge() ? "${sample.name} | ${readsId(asList(reads)[0])}" : "${sample.name}"
}

// Read-group fields. In merge mode each file gets its own read-group ID and
// library (LB) and shares the sample name (SM), so they stay distinguishable
// in the merged BAM.
def readGroupFields(sample, unit) {
    def rg_id = isMerge() ? (params.rg_id ? "${params.rg_id}.${unit}" : unit) : (params.rg_id ?: sample.name)
    def rg_sm = params.rg_sm ?: (isMerge() ? sample.name : rg_id)
    def rg_lb = params.rg_lb ?: (isMerge() ? unit : params.reads_type)
    return [ID: rg_id, SM: rg_sm, LB: rg_lb, PU: params.rg_pu, PL: params.rg_pl]
}
// bowtie2 / hisat2 form
def readGroupArgs(sample, unit) {
    def rg = readGroupFields(sample, unit)
    return "--rg-id ${rg.ID} --rg SM:${rg.SM} --rg LB:${rg.LB} --rg PU:${rg.PU} --rg PL:${rg.PL}"
}
// STAR form (--outSAMattrRGline): fields separated by spaces, ID first
def starReadGroup(sample, unit) {
    def rg = readGroupFields(sample, unit)
    return "ID:${rg.ID} SM:${rg.SM} LB:${rg.LB} PU:${rg.PU} PL:${rg.PL}"
}

// RNA-seq library strandedness is not a parameter: salmon detects the library
// type of every sample (or takes --salmon_libtype), and that type sets
// featureCounts -s and which strand bigwigs are made (see SALMON_QUANT). When
// salmon doesn't run (HISAT2 without --salmon_index), --salmon_libtype if given,
// otherwise INFER_STRANDEDNESS works it out from the alignments.

// --salmon_index as text, '' when not given. With an index salmon maps the
// trimmed reads; without one it quantifies STAR's transcriptome alignments.
def salmonIndex() {
    return optionalParam(params.salmon_index)
}

// Whether the STAR genome directory (--genome_index) was generated with an
// annotation: then it holds every transcript's exons (transcriptInfo.tab,
// exonInfo.tab), which STAR projects alignments onto and TRANSCRIPT_FASTA can
// build the transcript sequences from without a GTF.
def starIndexAnnotated() {
    def dir = optionalParam(params.genome_index)
    return dir != '' && ['transcriptInfo.tab', 'exonInfo.tab'].every { f -> file(dir).resolve(f).exists() }
}

// STAR writes transcriptome alignments for salmon only without --salmon_index,
// and only when the transcripts are known: from --gtf, or from the STAR index
def starTranscriptomeBam() {
    return !salmonIndex() && (optionalParam(params.gtf) != '' || starIndexAnnotated())
}

// Shell snippet: copy a SAF annotation as annotation.saf with its chromosome
// names written the way the BAM header writes them, so 'chr1'-style
// annotations (UCSC; the --assembly TxDb packages) count reads aligned to
// '1'-style genomes (Ensembl) and vice versa (chrM <-> MT). Names already in
// the BAM, and names with no counterpart there, are kept as they are.
def safForBam(saf, bam) {
    return [
        "samtools view -H ${bam} | awk -F '\\t' '\$1 == \"@SQ\" { for (i = 2; i <= NF; i++) if (\$i ~ /^SN:/) print substr(\$i, 4) }' > bam_chroms.txt",
        "awk -F '\\t' -v OFS='\\t' '",
        '    NR == FNR { bam[$1] = 1; next }',
        '    FNR == 1 { print; next }',
        '    !($2 in bam) {',
        '        alt = ($2 == "chrM") ? "MT" : ($2 == "MT") ? "chrM" : ($2 ~ /^chr/) ? substr($2, 4) : "chr" $2',
        '        if (alt in bam) $2 = alt',
        '    }',
        "    { print }' bam_chroms.txt ${saf} > annotation.saf"
    ].join('\n        ')
}

// salmon library type (-l): 'A' by default - salmon detects it from the first
// few thousand reads and reports what it found in salmon/lib_format_counts.json
// (aux_info/meta_info.json in alignment mode), summarised in
// QC/<name>_salmon_libtype.txt. --salmon_libtype overrides it with a
// type valid for the read layout: paired-end = orientation I/O/M (inward /
// outward / matching; Illumina pairs are I) + U (unstranded) or S + F/R
// (stranded, read 1 from the forward / reverse strand); single-end = U, SF, SR.
def salmonLibType() {
    def given = optionalParam(params.salmon_libtype)
    if (!given) { return 'A' }
    def libtype = given.toUpperCase()
    def paired  = params.reads_type == 'paired'
    def valid   = paired ? ['A', 'IU', 'ISF', 'ISR', 'OU', 'OSF', 'OSR', 'MU', 'MSF', 'MSR'] : ['A', 'U', 'SF', 'SR']
    if (!(libtype in valid)) {
        error("--salmon_libtype '${given}' is not a salmon library type for ${paired ? 'paired' : 'single'}-end reads: use one of ${valid.join(', ')} (A = detect automatically, the default)")
    }
    return libtype
}

// Shell snippet: run an aligner piped into samtools sort and exit with the status
// of whichever side actually failed. The bowtie2/hisat2 wrapper scripts exit 1
// even when the aligner binary was killed (e.g. 137 = out of memory) and only
// write the real code into the log, and with `pipefail` alone the task would
// report samtools' secondary "fail to read the header" error instead. Passing
// the real code through lets errorStrategy retry OOM kills with more memory;
// printing the log puts the aligner's own message in Nextflow's error report.
// (Lines are indented to match the process script blocks they are inserted
// into, so Nextflow's indent stripping keeps `#!/bin/bash` in column 1.)
def alignPipe(align_cmd, log_file, bam_file, cpus) {
    // Alignments are coordinate-sorted as they stream out of the aligner (no
    // separate sort step or unsorted BAM on disk). samtools sort mostly waits
    // while the aligner runs and uses its threads for the final merge.
    def sort_threads = Math.max(1, (cpus as int).intdiv(2))
    def sort_order   = (params.sort_bam_order == 'queryname') ? '-n ' : ''
    return [
        "set +e",
        "${align_cmd} 2> ${log_file} | samtools sort -@ ${sort_threads} ${sort_order}-T ${bam_file}.tmp -o ${bam_file} -",
        'status=("${PIPESTATUS[@]}")',
        "set -e",
        'if [ "${status[0]}" -ne 0 ]; then',
        '    echo "Aligner failed (exit ${status[0]}); log follows:" >&2',
        "    cat ${log_file} >&2",
        "    code=\$(sed -n 's/.*exited with value \\([0-9][0-9]*\\).*/\\1/p' ${log_file} | tail -n 1)",
        '    exit "${code:-${status[0]}}"',
        "fi",
        // samtools' status; on success the script continues (e.g. STAR_ALIGN
        // adds column names to its junction table after the alignment)
        'if [ "${status[1]}" -ne 0 ]; then exit "${status[1]}"; fi'
    ].join('\n        ')
}

// Java heap for Picard, sized from the task's memory request (85%, leaving room
// for the JVM itself). Without it Java picks a default - typically a quarter of
// the memory it can see, which is either too small for large BAMs or, under the
// local executor, more than the task asked for.
def javaHeap(mem) {
    return "-Xmx${(mem.toMega() * 85).intdiv(100)}m"
}


process MD5SUMCHECK {
    label 'md5sum_check'
    tag "${sample.name} | ${read}"
    publishDir { "${readsDir(sample)}" }, mode: params.publish_mode, overwrite: false, pattern: "*.md5"

    input:
        tuple path(sample), path(read)

    output:
        path "${read}.md5"

    script:
        // The read is staged directly in the work dir; a pre-existing hash
        // (if any) lives alongside the original file inside the staged
        // `sample` directory. Checking with a shell test avoids declaring a
        // Nextflow `path` input for a file that may not exist.
        """
        #!/bin/sh
        set -e
        if [ -f "${sample}/${read}.md5" ]; then
            echo "Found existing md5 checksum for ${read}, verifying..."
            cp "${sample}/${read}.md5" "${read}.md5"
        else
            echo "Generating md5 checksum hash for ${read}..."
            md5sum ${read} > ${read}.md5
        fi
        md5sum -c ${read}.md5
        """
}

process FASTQC {
    label 'fastqc_check'
    tag "${unitTag(sample, reads)}"
    cpus { Math.min(asList(reads).size(), 2) }    // FastQC runs one thread per file
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*fastqc.{zip,html}"

    input:
        tuple path(sample), path(reads)

    output:
        path "*fastqc.{zip,html}"

    script:
        """
        #!/bin/bash
        set -euo pipefail
        fastqc -t ${task.cpus} ${reads}
        """
}

process MULTIQC {
    label 'multiqc_report'
    tag "${sample.name}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.html"

    input:
        tuple path(sample), path(bam), path(bai)
        path multiqc_config

    output:
        path "${sample.simpleName}_multiqc_report.html"

    script:
        config_file = (multiqc_config.name == 'NO_MULTIQC_CONFIG_FILE') ? '' : "-c ${multiqc_config}"
        """
        #!/bin/bash
        set -euo pipefail
        multiqc ${sample} ${config_file} -v --force --filename ${sample.simpleName}_multiqc_report.html
        """
}

// Adapter / quality trimming in one cutadapt pass per file (RNA-seq poly-A
// trimming included - cutadapt applies it after adapter trimming). Output is
// gzip level 1 (-Z): written in parallel by cutadapt's cores and several times
// smaller than plain FASTQ, which cuts disk I/O for this and the next steps.
process CUTADAPT {
    label 'cutadapt'
    tag "${unitTag(sample, reads)}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "cutadapt_*.log"

    input:
        tuple path(sample), path(reads)

    output:
        path "cutadapt_${unit}.log"
        tuple path(sample), path("*_trimmed.fastq.gz"), emit: trimmed_reads

    script:
        def r = asList(reads)
        unit = unitName(sample, reads)
        polya = (params.assay == 'rnaseq' && params.polyAtrim) ? '--poly-a' : ''
        if (params.reads_type == 'paired') {
            adapters = params.trim_adapters ? '-a CTGTCTCTTATACACATCT -A CTGTCTCTTATACACATCT' : ''
            trim     = params.qctrim ? '-m 20 -q 20,20 -u 11 -U 11' : '-m 1'
            outputs  = "-o ${r[0].name.replace('.fastq.gz', '_trimmed.fastq.gz')} -p ${r[1].name.replace('.fastq.gz', '_trimmed.fastq.gz')}"
            """
            #!/bin/bash
            set -euo pipefail
            cutadapt --cores=${task.cpus} -Z ${trim} ${adapters} ${polya} ${outputs} ${r[0]} ${r[1]} &>> cutadapt_${unit}.log
            """
        } else {
            // Single-end: one file (in merge mode each file is its own task)
            adapters = params.trim_adapters ? '-a CTGTCTCTTATACACATCT' : ''
            trim     = params.qctrim ? '-m 20 -q 20 -u 11' : '-m 1'
            """
            #!/bin/bash
            set -euo pipefail
            for f in ${r.join(' ')}; do
                base=\$(basename "\$f" .fastq.gz)
                cutadapt --cores=${task.cpus} -Z ${trim} ${adapters} ${polya} -o "\${base}_trimmed.fastq.gz" "\$f" &>> cutadapt_${unit}.log
            done
            """
        }
}


process BOWTIE2 {
    label 'bowtie2'
    tag { "${unitTag(sample, reads)} | ${align_to}" }
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "bowtie2_*.log"

    input:
        tuple path(sample), path(reads)
        // Index files are staged as inputs (not passed as a path string) so
        // Nextflow makes them visible inside the container on any filesystem.
        path(index_files, stageAs: 'index/*')
        val(index_name)
        val(align_to)

    output:
        path "bowtie2_${unit}_${align_to}.log"
        tuple path(sample), path("${reads_name}.bam"), emit: mapped_reads

    script:
        def r = asList(reads)
        unit = unitName(sample, reads)
        reads_name = (align_to in ['target', 'control']) ? "${unit}" : "${unit}_${align_to}"

        if (params.reads_type == 'paired') {
            align = (align_to == 'spikein') ?
                "-1 ${r[0]} -2 ${r[1]} --end-to-end --very-sensitive --no-overlap --no-dovetail --no-mixed --no-discordant --phred33 -I 10 -X 700 -k 1" :
                (align_to == 'ecoli') ?
                "-1 ${r[0]} -2 ${r[1]} --end-to-end --very-sensitive --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700" :
                "-1 ${r[0]} -2 ${r[1]} --local --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700"
        } else {
            reads_csv = r.join(',')
            align = (align_to == 'spikein') ?
                "-U ${reads_csv} --end-to-end --very-sensitive --phred33 -k 1" :
                (align_to == 'ecoli') ?
                "-U ${reads_csv} --end-to-end --very-sensitive --no-unal --phred33" :
                "-U ${reads_csv} --local --very-sensitive-local --no-unal --phred33"
        }

        align_cmd = "bowtie2 -p ${task.cpus} ${align} -x index/${index_name} ${readGroupArgs(sample, unit)}"
        """
        #!/bin/bash
        set -euo pipefail
        ${alignPipe(align_cmd, "bowtie2_${unit}_${align_to}.log", "${reads_name}.bam", task.cpus)}
        """
}

process HISAT2 {
    label 'hisat2'
    tag "${unitTag(sample, reads)}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "hisat2_*.log"

    input:
        tuple path(sample), path(reads)
        path(index_files, stageAs: 'index/*')
        val(index_name)

    output:
        path "hisat2_${unit}.log"
        tuple path(sample), path("${reads_name}.bam"), emit: mapped_reads

    script:
        def r = asList(reads)
        unit = unitName(sample, reads)
        reads_name = "${unit}"
        // The aligner binary (hisat2-align-s/-l) is run directly rather than via
        // the `hisat2` launcher script. Given .gz files, the launcher decompresses
        // them through named pipes (or, with --no-named-pipes, full temporary
        // files) called /tmp/<process ID>.*; inside the container every task has
        // the same small process ID while /tmp is the node's, so alignments
        // running side by side collide ("mkfifo(/tmp/42.unp) failed"). Passing
        // decompressed streams instead fails the launcher's own regular-file
        // check ("Read file '/dev/fd/63' doesn't exist"). The binary has neither
        // problem: it reads the streams below, decompressed by separate gzip
        // processes alongside the alignment threads. `--wrapper basic-0` is what
        // the launcher itself passes; options and log output are unchanged.
        align = (params.reads_type == 'paired') ?
            "-1 <(gzip -cdf ${r[0]}) -2 <(gzip -cdf ${r[1]}) --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700" :
            "-U <(gzip -cdf ${r.join(' ')}) --no-unal --phred33"

        align_cmd = "\"\$hisat2_bin\" --wrapper basic-0 -p ${task.cpus} ${align} -x index/${index_name} ${readGroupArgs(sample, unit)}"
        """
        #!/bin/bash
        set -euo pipefail
        # Locate the aligner binary next to the launcher (as the launcher does),
        # using the large-index build when only a .ht2l index is present.
        hisat2_dir=\$(dirname "\$(readlink -f "\$(command -v hisat2)")")
        hisat2_bin="\$hisat2_dir/hisat2-align-s"
        if [ ! -e index/${index_name}.1.ht2 ] && [ -e index/${index_name}.1.ht2l ]; then
            hisat2_bin="\$hisat2_dir/hisat2-align-l"
        fi
        ${alignPipe(align_cmd, "hisat2_${unit}.log", "${reads_name}.bam", task.cpus)}
        """
}

// RNA-seq alignment with STAR - the default RNA-seq aligner (--use_hisat2 for
// HISAT2) - against the existing STAR genome directory given as --genome_index.
// ENCODE long-RNA-seq options: up to 20 loci per read, <= 4% mismatches per
// read length, introns 20 bp - 1 Mb, junction overhang >= 8 bp unannotated /
// >= 1 bp annotated, and unannotated junctions filtered by the junction table
// (BySJout). Annotated junctions come from the index; with --star_twopass,
// junctions found in a first pass are added for the final pass ("Basic"
// 2-pass mode). Alignments get the XS strand attribute from the intron motif
// (--outSAMstrandField intronMotif, as in nf-core/rnaseq) for transcript
// assemblers such as StringTie; the library's strandedness isn't needed to align.
//
// The genome BAM streams into samtools sort like the other aligners and is
// named like HISAT2's (<unit>.bam; MAPQ 255 = unique, so --mapq keeps unique
// reads), so filtering, de-duplication, --merge, bigwigs and featureCounts are
// unchanged. Also:
//  - <unit>.Log.final.out   mapping summary -> QC/ (read by MultiQC)
//  - <unit>.SJ.out.tab      splice junctions -> star/, with a header row (STAR
//    writes none): chromosome, intron_start, intron_end (1-based intron
//    bases), strand (0 undefined, 1 +, 2 -), intron_motif (0 non-canonical,
//    1 GT/AG, 2 CT/AC, 3 GC/AG, 4 CT/GC, 5 AT/AC, 6 GT/AT), annotated (0/1),
//    unique_reads, multimapping_reads, max_overhang (longest spliced overhang)
//  - <unit>.Aligned.toTranscriptome.out.bam   without --salmon_index (needs an
//    annotated STAR index): the
//    alignments projected onto transcripts, which salmon quantifies (not
//    published). Single-end alignments of pairs are excluded and soft-clips
//    extended; indels are kept (salmon models them).
process STAR_ALIGN {
    label 'star'
    tag "${unitTag(sample, reads)}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.Log.final.out"
    publishDir { "${readsDir(sample)}/star/" }, mode: params.publish_mode, overwrite: false, pattern: "*.SJ.out.tab"

    input:
        tuple path(sample), path(reads)
        // The existing STAR genome directory (--genome_index), staged as an
        // input so Nextflow makes it visible inside the container on any filesystem.
        path(genome_dir, stageAs: 'star_genome')

    output:
        path "${unit}.Log.final.out"
        path "${unit}.SJ.out.tab"
        tuple path(sample), path("${unit}.bam"), emit: mapped_reads
        tuple path(sample), val(unit), path("${unit}.Aligned.toTranscriptome.out.bam"), optional: true, emit: transcriptome_bam

    script:
        def r = asList(reads)
        unit = unitName(sample, reads)
        def read_files = (params.reads_type == 'paired') ? "${r[0]} ${r[1]}" : r.join(',')
        def options = [
            "--runThreadN ${task.cpus}",
            "--genomeDir star_genome",
            "--readFilesIn ${read_files}",
            "--readFilesCommand gzip -cd",
            "--outFileNamePrefix ${unit}.",
            // genome alignments go to stdout for samtools sort (alignPipe)
            "--outSAMtype BAM Unsorted",
            "--outStd BAM_Unsorted",
            "--outSAMattrRGline ${starReadGroup(sample, unit)}",
            "--outSAMattributes NH HI AS NM MD",
            "--outSAMstrandField intronMotif",
            "--outFilterType BySJout",
            "--outFilterMultimapNmax 20",
            "--outFilterMismatchNmax 999",
            "--outFilterMismatchNoverReadLmax 0.04",
            "--alignIntronMin 20",
            "--alignIntronMax 1000000",
            "--alignMatesGapMax 1000000",
            "--alignSJoverhangMin 8",
            "--alignSJDBoverhangMin 1",
            "--sjdbScore 1"
        ]
        if (starTranscriptomeBam()) {
            // salmon quantifies these transcriptome alignments
            options << "--quantMode TranscriptomeSAM --quantTranscriptomeSAMoutput BanSingleEnd_ExtendSoftclip"
        }
        if (params.star_twopass) { options << "--twopassMode Basic" }
        def extra = optionalParam(params.star_args)
        if (extra) { options << extra }

        align_cmd = "STAR ${options.join(' ')}"
        """
        #!/bin/bash
        set -euo pipefail
        ${alignPipe(align_cmd, "star_${unit}.stderr.log", "${unit}.bam", task.cpus)}
        # column names for STAR's splice-junction table (codes explained above)
        { printf 'chromosome\\tintron_start\\tintron_end\\tstrand\\tintron_motif\\tannotated\\tunique_reads\\tmultimapping_reads\\tmax_overhang\\n'; cat ${unit}.SJ.out.tab; } > ${unit}.SJ.out.tab.tmp
        mv ${unit}.SJ.out.tab.tmp ${unit}.SJ.out.tab
        """
}

// Gene-level counts with featureCounts - every RNA-seq run, alongside salmon.
// Counts the MAPQ-filtered alignments (not de-duplicated: without UMIs,
// duplicates in RNA-seq are mostly real reads of highly expressed genes)
// against the gene annotation from GENE_ANNOTATION: the --gtf's
// --featurecounts_feature features (exon) grouped by gene, or without --gtf
// the exons of the --assembly TxDb package's genes; each gene named by its
// symbol - so rows are true genes even with GTFs whose gene_id is the
// transcript ID (UCSC). The annotation's chromosome names are matched to the
// BAM's ('chr1' / '1'; safForBam). Strandedness (-s) from the library type
// salmon found for the sample (or INFER_STRANDEDNESS when salmon is skipped);
// paired-end reads are counted as fragments (-p --countReadPairs). Reads overlapping several genes and multi-mapping reads
// are not counted (featureCounts defaults; change with --featurecounts_args,
// e.g. '-O' or '-M --fraction').
// Output: <name>_featureCounts_gene_counts.csv (gene_symbol, length = gene's
// exonic length, <name>) in <reads dir>/counts/, the summary in QC/ (MultiQC).
process FEATURECOUNTS {
    label 'featurecounts'
    tag "${sample.name} | ${bam.simpleName}"
    publishDir { "${readsDir(sample)}/counts/" }, mode: params.publish_mode, overwrite: false, pattern: "*_counts.csv"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.featureCounts.txt.summary"

    input:
        // strand: unstranded / forward / reverse (salmon's library type, or inferred)
        tuple path(sample), path(bam), path(bam_index), val(strand)
        path(saf)

    output:
        // none when no gene annotation was available (genes.saf has only its header)
        tuple path(sample), path("${name}_featureCounts_gene_counts.csv"), optional: true, emit: counts
        path "${name}.featureCounts.txt.summary", optional: true

    script:
        name = bam.simpleName
        def strand_code = [unstranded: 0, forward: 1, reverse: 2][strand]
        def paired = (params.reads_type == 'paired') ? '-p --countReadPairs' : ''
        def extra  = optionalParam(params.featurecounts_args)
        """
        #!/bin/bash
        set -euo pipefail
        if [ "\$(wc -l < ${saf})" -le 1 ]; then
            echo "WARNING: no gene annotation available (no --gtf, and no TxDb package for --assembly ${params.assembly}): featureCounts skipped for ${name}" >&2
            exit 0
        fi
        ${safForBam(saf, bam)}
        featureCounts -T ${task.cpus} -a annotation.saf -F SAF -s ${strand_code} ${paired} ${extra} -o ${name}.featureCounts.txt ${bam}
        assigned=\$(awk '\$1 == "Assigned" { print \$2 }' ${name}.featureCounts.txt.summary)
        if [ "\${assigned:-0}" -eq 0 ]; then
            echo "WARNING: no reads of ${name} were assigned to a gene: check that the annotation (--gtf, or the --assembly ${params.assembly} package) matches --genome_index" >&2
        fi
        # counts table: gene symbol, gene length (non-overlapping exon bases) and
        # the count, from featureCounts' output (a '#' command line, then the header)
        awk -F '\\t' -v OFS=',' -v sample='${name}' '/^#/ { next } !header { print "gene_symbol", "length", sample; header = 1; next } { print \$1, \$6, \$7 }' ${name}.featureCounts.txt > ${name}_featureCounts_gene_counts.csv
        """
}

// Library strandedness from the alignments, for runs without salmon (HISAT2
// without --salmon_index, and no --salmon_libtype): the sample's BAM is counted
// with featureCounts against the gene annotation twice - reads on the gene's
// strand (-s 1) and on the opposite strand (-s 2). The share of assigned reads
// on the gene's strand gives the type (same thresholds as salmon / RSeQC):
//   >= 0.8 forward (-s 1), <= 0.2 reverse (-s 2, e.g. dUTP / TruSeq Stranded),
//   0.4 - 0.6 unstranded (-s 0); anything else is ambiguous, warned about and
//   treated as unstranded (set --salmon_libtype to override).
// The annotation is the --gtf's, or the --assembly TxDb package's genes, with
// chromosome names matched to the BAM (safForBam); with no annotation at all
// the library is reported as unstranded (set --salmon_libtype instead).
// Output: QC/<name>_strandedness.txt, and the strandedness for featureCounts
// and the bigwigs.
process INFER_STRANDEDNESS {
    label 'infer_strandedness'
    tag "${sample.name} | ${bam.simpleName}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*_strandedness.txt"

    input:
        tuple path(sample), path(bam), path(bam_index)
        path(saf)

    output:
        tuple path(sample), env('STRANDEDNESS'), emit: strand
        path "${name}_strandedness.txt"

    script:
        name = bam.simpleName
        def paired = (params.reads_type == 'paired') ? '-p --countReadPairs' : ''
        """
        #!/bin/bash
        set -euo pipefail
        if [ "\$(wc -l < ${saf})" -le 1 ]; then
            # no gene annotation: strandedness can't be measured
            printf 'sample\\t%s\\nmethod\\tnone (no gene annotation)\\nstrandedness\\tunstranded\\nfeaturecounts_s\\t0\\nnotes\\tno --gtf and no TxDb package for --assembly ${params.assembly}: treated as unstranded; set --salmon_libtype to override\\n' '${name}' > ${name}_strandedness.txt
            echo "WARNING: ${name}: no gene annotation to infer strandedness from - treated as unstranded" >&2
        else
        ${safForBam(saf, bam)}
        featureCounts -T ${task.cpus} -a annotation.saf -F SAF -s 1 ${paired} -o gene_strand.txt ${bam}
        featureCounts -T ${task.cpus} -a annotation.saf -F SAF -s 2 ${paired} -o opposite_strand.txt ${bam}
        fwd=\$(awk '\$1 == "Assigned" { print \$2 }' gene_strand.txt.summary)
        rev=\$(awk '\$1 == "Assigned" { print \$2 }' opposite_strand.txt.summary)
        awk -v f="\${fwd:-0}" -v r="\${rev:-0}" -v name='${name}' 'BEGIN {
            OFS = "\\t"
            total = f + r
            if (total == 0) {
                print "ERROR: no reads of " name " were assigned to a gene on either strand; check that the annotation (--gtf, or the --assembly package) matches --genome_index" > "/dev/stderr"
                exit 1
            }
            frac = f / total
            strand = (frac >= 0.8) ? "forward" : (frac <= 0.2) ? "reverse" : "unstranded"
            note = "none"
            if ((frac > 0.2 && frac < 0.4) || (frac > 0.6 && frac < 0.8)) {
                note = "ambiguous (neither clearly stranded nor unstranded): counted as unstranded; set --salmon_libtype to override"
                print "WARNING: " name ": " note > "/dev/stderr"
            }
            code = (strand == "forward") ? 1 : (strand == "reverse") ? 2 : 0
            print "sample", name
            print "method", "featureCounts assigned reads on the gene strand (-s 1) vs the opposite strand (-s 2)"
            print "assigned_gene_strand", f
            print "assigned_opposite_strand", r
            print "fraction_gene_strand", sprintf("%.4f", frac)
            print "strandedness", strand
            print "featurecounts_s", code
            print "notes", note
        }' > ${name}_strandedness.txt
        fi
        STRANDEDNESS=\$(awk -F '\\t' '\$1 == "strandedness" { print \$2 }' ${name}_strandedness.txt)
        """
}

// Transcript sequences for salmon's alignment-based mode (STAR runs without
// --salmon_index), built once per run from the genome and the transcripts'
// exons, so they match the transcripts STAR projects alignments onto: every
// transcript's exons are joined and, for minus-strand transcripts,
// reverse-complemented (bedtools getfasta -split -s). The exons come from:
//  - --gtf: its 'exon' lines grouped by transcript_id;
//  - without --gtf: the STAR index itself - transcriptInfo.tab (transcript ID,
//    start and end as genome-wide 0-based positions, strand 1 = + / 2 = -,
//    exon count, first exon) and exonInfo.tab (each exon's start and end
//    relative to the transcript start, end inclusive, and the summed length of
//    the transcript's earlier exons). The decoder checks those summed lengths
//    and that every transcript lies on one chromosome, and stops if the files
//    look different (then give --gtf).
//
// Genome sequence: --genome_fasta if given, otherwise read back from the STAR
// genome directory itself (exactly the sequence the index was built from):
// its `Genome` file holds every chromosome as one byte per base (A,C,G,T,N =
// 0-4) starting at its offset in chrStart.txt, with the gaps between
// chromosomes filled with 5; the decoder checks exactly that and stops if the
// file looks different (then give --genome_fasta).
//
// Checks that stop the run if the inputs don't belong together: every STAR
// chromosome is in the genome with the same length; the annotation's
// transcripts are on this genome; every transcript in the STAR index
// (transcriptInfo.tab) has a sequence. Not published; the intermediate genome FASTA is deleted at the end.
//
// BAM input (STAR's *Aligned.toTranscriptome.out.bam given next to the genome
// BAM): the STAR genome directory is optional - without one (the NO_STAR_INDEX placeholder)
// the transcripts come from --gtf and the genome from --genome_fasta, and the
// checks against the STAR index are skipped (salmon itself stops if the BAMs'
// transcripts aren't in the FASTA).
process TRANSCRIPT_FASTA {
    label 'transcript_fasta'
    // "shared": used by every sample, so it is listed in each sample's commands log
    tag "shared | transcript FASTA"

    input:
        // --gtf, or the NO_GTF_FILE placeholder: exons read from the STAR index
        path(gtf_file)
        // staged under its own name (no stageAs folder), so .name below is the
        // bare file name and the NO_GENOME_FASTA placeholder is recognised
        path(genome_fasta)
        // STAR genome directory, or the NO_STAR_INDEX placeholder (BAM input)
        path(genome_dir, stageAs: 'star_genome')

    output:
        path "transcripts.fa", emit: fasta

    script:
        // Genome sequence as work_genome.fa (a name that can't clash with a
        // --genome_fasta file): from the index, decompressed, or linked as is
        def fasta_name = genome_fasta.getName().toString()
        def prep_fasta = (fasta_name == 'NO_GENOME_FASTA') ? "python3 decode_star_genome.py star_genome work_genome.fa" :
            fasta_name.endsWith('.gz') ? "gzip -cd ${genome_fasta} > work_genome.fa" :
            "ln -s ${genome_fasta} work_genome.fa"
        def has_gtf = gtf_file.name != 'NO_GTF_FILE'
        def source = has_gtf ? '--gtf' : 'the STAR index'
        """
        #!/bin/bash
        set -euo pipefail
        cat > decode_star_genome.py <<'PYEOF'
        # Write the genome stored in a STAR genome directory as FASTA.
        import sys
        star_dir, out_path = sys.argv[1], sys.argv[2]
        def fail(msg):
            sys.exit("ERROR: cannot read the genome sequence from the STAR index " + star_dir + " (" + msg + "). Give the genome FASTA the index was generated from with --genome_fasta.")
        chroms = [l.rstrip('\\n').split('\\t') for l in open(star_dir + '/chrNameLength.txt') if l.strip()]
        starts = [int(l) for l in open(star_dir + '/chrStart.txt') if l.strip()]
        if len(starts) != len(chroms) + 1:
            fail('chrStart.txt does not match chrNameLength.txt')
        bases = bytes([0, 1, 2, 3, 4])
        to_letters = bytes.maketrans(bases, b'ACGTN')
        with open(star_dir + '/Genome', 'rb') as genome, open(out_path, 'wb') as out:
            for i, (name, length) in enumerate(chroms):
                length = int(length)
                genome.seek(starts[i])
                seq = genome.read(length)
                if len(seq) != length or seq.translate(None, bases):
                    fail('unexpected content for ' + name)
                # the gap up to the next chromosome is padding (5) in STAR's format
                gap = genome.read(starts[i + 1] - starts[i] - length) if i + 1 < len(chroms) else b''
                if gap.strip(bytes([5])):
                    fail('unexpected padding after ' + name)
                seq = seq.translate(to_letters)
                out.write(b'>' + name.encode() + b'\\n')
                out.write(b'\\n'.join(seq[j:j + 100] for j in range(0, length, 100)) + b'\\n')
        PYEOF
        cat > star_transcripts.py <<'PYEOF'
        # Exons of every transcript in an annotated STAR genome directory, one line
        # per exon: transcript_id, chromosome, 0-based start, end, strand.
        import bisect, sys
        star_dir = sys.argv[1]
        def fail(msg):
            sys.exit("ERROR: cannot read the transcripts of the STAR index " + star_dir + " (" + msg + "). Give the GTF the index was generated with as --gtf.")
        names = [l.split('\\t')[0] for l in open(star_dir + '/chrNameLength.txt') if l.strip()]
        starts = [int(l) for l in open(star_dir + '/chrStart.txt') if l.strip()]
        if len(starts) != len(names) + 1:
            fail('chrStart.txt does not match chrNameLength.txt')
        with open(star_dir + '/exonInfo.tab') as f:
            n_ex = int(f.readline().split()[0])
            exons = [[int(x) for x in l.split()[:3]] for l in f if l.strip()]
        if len(exons) != n_ex:
            fail('exonInfo.tab holds ' + str(len(exons)) + ' exons, its first line says ' + str(n_ex))
        n_tr = 0
        with open(star_dir + '/transcriptInfo.tab') as f:
            n_listed = int(f.readline().split()[0])
            for line in f:
                col = line.split()
                if not col:
                    continue
                n_tr += 1
                if len(col) < 7:
                    fail('unexpected transcriptInfo.tab line: ' + line.strip())
                tid, tr_s, tr_e, strand, ex_n, ex_i = col[0], int(col[1]), int(col[2]), col[4], int(col[5]), int(col[6])
                c = bisect.bisect_right(starts, tr_s) - 1
                if c < 0 or c >= len(names) or tr_e >= starts[c + 1] or ex_n < 1 or ex_i + ex_n > len(exons):
                    fail('unexpected position or exons for transcript ' + tid)
                strand = '-' if strand == '2' else '+'
                length = 0
                for s, e, cum in exons[ex_i:ex_i + ex_n]:
                    if cum != length or e < s or tr_s + e > tr_e:
                        fail('unexpected exon coordinates for transcript ' + tid)
                    sys.stdout.write(tid + '\\t' + names[c] + '\\t' + str(tr_s + s - starts[c]) + '\\t' + str(tr_s + e + 1 - starts[c]) + '\\t' + strand + '\\n')
                    length += e - s + 1
        if n_tr != n_listed:
            fail('transcriptInfo.tab holds ' + str(n_tr) + ' transcripts, its first line says ' + str(n_listed))
        PYEOF
        if [ ! -f star_genome/chrNameLength.txt ] && { [ "${has_gtf}" != true ] || [ "${fasta_name}" = NO_GENOME_FASTA ]; }; then
            echo "ERROR: no STAR genome directory (--genome_index): transcript sequences need --gtf and --genome_fasta" >&2
            exit 1
        fi
        ${prep_fasta}
        samtools faidx work_genome.fa

        # Same assembly as the STAR index: names and lengths of its chromosomes
        if [ -f star_genome/chrNameLength.txt ]; then
            awk -F '\\t' 'NR == FNR { len[\$1] = \$2; next }
                !(\$1 in len) || len[\$1] != \$2 { bad++; if (bad <= 3) ex = ex " " \$1 }
                END { if (bad) { print "ERROR: " bad " chromosome(s) of the STAR index are missing from the genome FASTA or differ in length (e.g." ex "). Use the genome FASTA the index was generated from." > "/dev/stderr"; exit 1 } }' \\
                work_genome.fa.fai star_genome/chrNameLength.txt
        fi

        # Exons per transcript (0-based starts), from the GTF or the STAR index,
        # sorted by transcript then position
        if [ "${has_gtf}" = true ]; then
            gzip -cdf ${gtf_file} \\
                | awk -F '\\t' -v OFS='\\t' '\$3 == "exon" && match(\$9, /transcript_id "[^"]+"/) { print substr(\$9, RSTART + 15, RLENGTH - 16), \$1, \$4 - 1, \$5, \$7 }'
        else
            python3 star_transcripts.py star_genome
        fi | sort -t \$'\\t' -k1,1 -k3,3n -S 2G > exons.tsv

        # One BED12 line per transcript (exons as blocks); transcripts whose exons
        # are on different chromosomes or strands are skipped
        awk -F '\\t' -v OFS='\\t' '
            function flush(   i, sizes, starts) {
                if (id == "" || bad) return
                for (i = 1; i <= n; i++) { sizes = sizes (e[i] - s[i]) ","; starts = starts (s[i] - s[1]) "," }
                print chr, s[1], tend, id, 0, str, s[1], s[1], 0, n, sizes, starts
            }
            \$1 != id { flush(); id = \$1; chr = \$2; str = \$5; n = 0; tend = 0; bad = 0 }
            { if (\$2 != chr || \$5 != str) bad = 1; n++; s[n] = \$3; e[n] = \$4; if (\$4 > tend) tend = \$4 }
            END { flush() }' exons.tsv > transcripts.bed

        # Spliced, strand-aware sequences; headers trimmed to the transcript_id
        bedtools getfasta -fi work_genome.fa -bed transcripts.bed -split -s -nameOnly \\
            | sed -E 's/^>([^(:]+).*/>\\1/' > transcripts.fa

        # The annotation must describe this genome (same chromosome names)
        grep '^>' transcripts.fa | cut -c2- | sort -u > fasta_ids.txt || true
        n_gtf=\$(cut -f1 exons.tsv | uniq | wc -l)
        n_fa=\$(wc -l < fasta_ids.txt)
        if [ "\$n_fa" -eq 0 ]; then
            echo "ERROR: no transcript of --gtf could be built: its chromosome names don't match the genome's (e.g. '1' vs 'chr1'). Use the GTF matching --genome_index." >&2
            exit 1
        fi
        if [ \$((n_fa * 10)) -lt \$((n_gtf * 9)) ]; then
            echo "WARNING: sequences built for only \$n_fa of \$n_gtf transcripts in ${source}; the rest are on chromosomes missing from the genome" >&2
        fi

        # every transcript STAR can project alignments onto must have a sequence
        # (when there is an annotated STAR index to check against)
        if [ -f star_genome/transcriptInfo.tab ]; then
            awk 'NR > 1 { print \$1 }' star_genome/transcriptInfo.tab | sort -u > star_ids.txt
            comm -23 star_ids.txt fasta_ids.txt > missing_ids.txt
            if [ -s missing_ids.txt ]; then
                echo "ERROR: \$(wc -l < missing_ids.txt) transcript(s) of the STAR index have no sequence from ${source} (e.g. \$(head -n 3 missing_ids.txt | tr '\\n' ' ')). Use the GTF the STAR index was generated with." >&2
                exit 1
            fi
        fi
        echo "Built \$n_fa transcript sequences from \$n_gtf transcripts in ${source}"
        # the genome FASTA (decoded, decompressed or linked) is no longer needed
        rm -f work_genome.fa work_genome.fa.fai
        """
}

// Transcript-level quantification with salmon - every RNA-seq run, alongside
// featureCounts. Two modes:
//  - --salmon_index given: salmon's mapping-based mode on the trimmed reads
//    (selective alignment, which replaced quasi-mapping in salmon 1.0), with
//    either aligner;
//  - no --salmon_index (STAR runs): alignment-based mode on STAR's
//    transcriptome alignments against the sequences from TRANSCRIPT_FASTA
//    (transcripts from --gtf, or read from the STAR index). Skipped with an
//    unannotated STAR index and no --gtf, and with HISAT2 without --salmon_index.
// Library type -l A (detected from the first reads) unless --salmon_libtype.
// The type salmon reports (lib_format_counts.json in mapping mode;
// aux_info/meta_info.json in alignment mode, which writes no
// lib_format_counts.json) is checked against
// --reads_type (a mismatch stops the run), flagged if the mates aren't
// inward-facing or under 90% of fragments fit it, and summarised in
// QC/<name>_salmon_libtype.txt. The sample's type then sets featureCounts' -s
// and which strand bigwigs are made.
// Sequence-specific bias correction always; fragment GC bias correction for
// paired-end reads (salmon only models it for paired-end). Gene-level counts
// and gene symbols: TXIMPORT.
// Output: salmon writes straight into the task directory, so its files and
// folders - quant.sf, cmd_info.json, lib_format_counts.json (mapping mode
// only), logs/, libParams/ and aux_info/ (meta_info.json, fragment-length /
// bias models, bootstrap/ with --numBootstraps) - are published under salmon's
// own names directly in <reads dir>/salmon/ (no extra sub-directory): the
// layout tximport / tximeta, MultiQC and other salmon readers expect. With
// --merge the per-file runs go in <reads dir>/salmon/<file>/ next to the
// sample's. The library-type summary goes in QC/.
process SALMON_QUANT {
    label 'salmon'
    tag "${sample.name} | ${name}"
    // salmon/ for the sample-level run, salmon/<file>/ for --merge per-file runs
    publishDir { (name == sample.simpleName) ? "${readsDir(sample)}/salmon" : "${readsDir(sample)}/salmon/${name}" },
        mode: params.publish_mode, overwrite: false,
        pattern: "{quant.sf,cmd_info.json,lib_format_counts.json,aux_info,libParams,logs}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*_salmon_libtype.txt"

    input:
        // name: output prefix (the unit, or the sample for a merged quantification)
        // inputs: reads (R1/R2 pair, or single-end file(s)) with --salmon_index,
        // else STAR transcriptome BAM(s); several are quantified together
        tuple path(sample), val(name), path(inputs, stageAs: 'in/*')
        // salmon index directory (--salmon_index) or transcript FASTA (STAR BAM mode)
        path(salmon_ref, stageAs: 'ref/*')

    output:
        // quant.sf with aux_info/ (meta_info.json, bootstraps) for tximport
        tuple path(sample), val(name), path("quant.sf"), path("aux_info"), emit: quant
        tuple path(sample), val(name), env('SALMON_LIBTYPE'), emit: libtype
        path "${name}_salmon_libtype.txt"
        // salmon's other outputs (lib_format_counts.json: mapping mode only)
        path "{cmd_info.json,lib_format_counts.json,libParams,logs}"

    script:
        def f = asList(inputs)
        def from_reads = salmonIndex() != ''
        // salmon parses the library type (-l) as the start of a read library, so
        // it must come after the reference and before the reads / alignments
        def ref_arg    = from_reads ? "-i ${salmon_ref}" : "-t ${salmon_ref}"
        def input_args = !from_reads ? "-a ${f.join(' ')}" :
            (params.reads_type == 'paired') ? "-1 ${f[0]} -2 ${f[1]}" :
            "-r ${f.join(' ')}"
        def bias  = (params.reads_type == 'paired') ? '--seqBias --gcBias' : '--seqBias'
        def extra = optionalParam(params.salmon_args)
        """
        #!/bin/bash
        set -euo pipefail
        salmon quant ${ref_arg} -l ${salmonLibType()} ${input_args} ${bias} -p ${task.cpus} ${extra} -o .

        # Library type salmon found (or was given): check and summarise it. Mapping
        # mode reports it with fragment counts in lib_format_counts.json; alignment
        # mode (STAR BAMs) doesn't write that file and records only the type, in
        # aux_info/meta_info.json (library_types)
        python3 - . ${params.reads_type} ${name} > ${name}_salmon_libtype.txt <<'PYEOF'
        import json, os, sys
        quant_dir, reads_type, name = sys.argv[1], sys.argv[2], sys.argv[3]
        def read_json(path):
            return json.load(open(path)) if os.path.exists(path) else {}
        counts = read_json(os.path.join(quant_dir, "lib_format_counts.json"))
        meta = read_json(os.path.join(quant_dir, "aux_info", "meta_info.json"))
        libtype = counts.get("expected_format")
        source = "lib_format_counts.json"
        if not libtype:
            types = meta.get("library_types")
            libtype = types[0] if isinstance(types, list) and types else types
            source = "aux_info/meta_info.json"
        if not libtype or libtype == "A":
            sys.exit("ERROR: salmon reported no library type for " + name + " (neither lib_format_counts.json nor library_types in aux_info/meta_info.json)")
        paired = libtype[0] in "IOM"
        if paired != (reads_type == "paired"):
            sys.exit("ERROR: salmon found a " + ("paired" if paired else "single") + "-end library (" + libtype + ") for " + name + ", but --reads_type is " + reads_type)
        strand = "forward" if "SF" in libtype else "reverse" if "SR" in libtype else "unstranded"
        ratio = counts.get("compatible_fragment_ratio")
        notes = []
        if paired and libtype[0] != "I":
            notes.append("mates are not inward-facing (" + libtype + "), unusual for Illumina paired-end reads")
        if ratio is not None and float(ratio) < 0.9:
            notes.append("only " + format(float(ratio) * 100, ".1f") + "% of fragments fit library type " + libtype)
        for note in notes:
            print("WARNING: " + name + ": " + note, file=sys.stderr)
        rows = [
            ("sample", name),
            ("library_type", libtype),
            ("layout", "paired-end" if paired else "single-end"),
            ("strandedness", strand + " (" + {"unstranded": "featureCounts -s 0", "forward": "featureCounts -s 1", "reverse": "featureCounts -s 2"}[strand] + ")"),
            ("compatible_fragment_ratio", str(ratio) if ratio is not None else "NA (not reported in alignment mode)"),
            ("strand_mapping_bias", str(counts.get("strand_mapping_bias", "NA"))),
            ("reported_in", source),
            ("notes", "; ".join(notes) if notes else "none"),
        ]
        for key, value in rows:
            print(key + "\\t" + value)
        PYEOF
        SALMON_LIBTYPE=\$(awk -F '\\t' '\$1 == "library_type" { print \$2 }' ${name}_salmon_libtype.txt)
        """
}

// Gene annotation for the counts, built once per run from the --gtf and the
// Bioconductor annotation packages for --assembly (offline, in the container):
//  - each transcript_id -> gene symbol, looked up in order in: the UCSC
//    knownGene/refGene TxDb (transcript -> Entrez gene -> org.*.eg.db symbol),
//    org.*.eg.db (Ensembl or RefSeq transcript -> symbol) and EnsDb (Ensembl
//    transcript -> gene name), as given and without version suffixes; then via
//    the GTF's gene_id (Ensembl / Entrez gene ID, or an official symbol);
//    transcripts none of these name keep the GTF's gene_id. The GTF's own
//    gene_name is not used.
//    Packages: mm10 TxDb.Mmusculus.UCSC.mm10.knownGene + org.Mm.eg.db +
//    EnsDb.Mmusculus.v79; hg38/hg19 the TxDb.Hsapiens knownGene + org.Hs.eg.db
//    (+ EnsDb.Hsapiens.v86 for hg38); rn6 TxDb.Rnorvegicus.UCSC.rn6.refGene +
//    org.Rn.eg.db + EnsDb.Rnorvegicus.v79.
//  - tx2gene.tsv (transcript_id, gene): tximport's transcript-to-gene table;
//  - genes.saf: featureCounts' annotation - every --featurecounts_feature line
//    (exon) under its gene's symbol, so each gene's exons are counted together;
//  - symbol_lookup.R: the lookup functions, reused by TXIMPORT for salmon
//    transcripts that are not in the GTF (e.g. from a separately built index).
// Without --gtf, genes.saf and tx2gene.tsv come from the --assembly TxDb
// package alone (UCSC knownGene / refGene: mm9, mm10, hg19, hg38, rn6): every
// gene's exons (by Entrez gene ID, named by its org.*.eg.db symbol) for
// featureCounts, and each transcript's gene symbol for tximport. Chromosome
// names are UCSC's ('chr1'); FEATURECOUNTS / INFER_STRANDEDNESS match them to
// the BAM. --featurecounts_feature does not apply (exons only). If the package
// isn't in the container, genes.saf has only its header (no featureCounts)
// and tx2gene.tsv is empty (TXIMPORT then looks transcripts up itself).
process GENE_ANNOTATION {
    label 'gene_annotation'
    tag "shared | gene annotation"

    input:
        path(gtf_file)

    output:
        path "tx2gene.tsv", emit: tx2gene
        path "genes.saf", emit: saf
        path "symbol_lookup.R", emit: lookup

    script:
        // NO_GTF_FILE placeholder: annotation from the --assembly packages only
        def has_gtf = gtf_file.name != 'NO_GTF_FILE'
        """
        #!/bin/bash
        set -euo pipefail
        cat > symbol_lookup.R <<'REOF'
        # Gene symbols for transcript / gene IDs from the Bioconductor annotation
        # packages for an assembly. Unknown IDs give NA.
        annotation_packages <- function(assembly) {
            org   <- c(mm9 = "org.Mm.eg.db", mm10 = "org.Mm.eg.db", mm39 = "org.Mm.eg.db", hg19 = "org.Hs.eg.db",
                       hg38 = "org.Hs.eg.db", rn6 = "org.Rn.eg.db", rn7 = "org.Rn.eg.db")
            txdb  <- c(mm9 = "TxDb.Mmusculus.UCSC.mm9.knownGene", mm10 = "TxDb.Mmusculus.UCSC.mm10.knownGene",
                       hg19 = "TxDb.Hsapiens.UCSC.hg19.knownGene", hg38 = "TxDb.Hsapiens.UCSC.hg38.knownGene",
                       rn6 = "TxDb.Rnorvegicus.UCSC.rn6.refGene")
            ensdb <- c(mm10 = "EnsDb.Mmusculus.v79", hg38 = "EnsDb.Hsapiens.v86", rn6 = "EnsDb.Rnorvegicus.v79")
            list(org = unname(org[assembly]), txdb = unname(txdb[assembly]), ensdb = unname(ensdb[assembly]))
        }
        load_db <- function(pkg) {
            if (is.na(pkg) || !requireNamespace(pkg, quietly = TRUE)) return(NULL)
            suppressPackageStartupMessages(library(pkg, character.only = TRUE))
            get(pkg)
        }
        # ID without GENCODE |-separated extras or a version suffix (.3)
        base_id <- function(ids) sub("[.][0-9]+\$", "", sub("[|].*", "", ids))
        # mapIds for the keys the database knows; NA for the rest
        lookup <- function(db, ids, keytype, column) {
            none <- rep(NA_character_, length(ids))
            if (is.null(db)) return(none)
            tryCatch({
                known <- unique(ids[!is.na(ids) & ids %in% AnnotationDbi::keys(db, keytype = keytype)])
                if (length(known) == 0) return(none)
                hits <- suppressMessages(AnnotationDbi::mapIds(db, keys = known, column = column,
                                                               keytype = keytype, multiVals = "first"))
                unname(hits[ids])
            }, error = function(e) none)
        }
        first_hit <- function(current, new) ifelse(is.na(current) | current == "", new, current)
        symbols_for_transcripts <- function(ids, assembly) {
            p <- annotation_packages(assembly)
            org <- load_db(p[["org"]])
            sym <- rep(NA_character_, length(ids))
            if (is.null(org)) return(sym)
            b <- base_id(ids)
            txdb <- load_db(p[["txdb"]])
            if (!is.null(txdb)) {
                entrez <- first_hit(lookup(txdb, ids, "TXNAME", "GENEID"), lookup(txdb, b, "TXNAME", "GENEID"))
                sym <- first_hit(sym, lookup(org, entrez, "ENTREZID", "SYMBOL"))
            }
            sym <- first_hit(sym, lookup(org, b, "ENSEMBLTRANS", "SYMBOL"))
            sym <- first_hit(sym, lookup(org, b, "REFSEQ", "SYMBOL"))
            sym <- first_hit(sym, lookup(load_db(p[["ensdb"]]), b, "TXID", "GENENAME"))
            sym[!is.na(sym) & sym == ""] <- NA
            sym
        }
        symbols_for_genes <- function(ids, assembly) {
            org <- load_db(annotation_packages(assembly)[["org"]])
            sym <- rep(NA_character_, length(ids))
            if (is.null(org)) return(sym)
            b <- base_id(ids)
            sym <- first_hit(sym, lookup(org, b, "ENSEMBL", "SYMBOL"))
            sym <- first_hit(sym, lookup(org, b, "ENTREZID", "SYMBOL"))
            official <- tryCatch(AnnotationDbi::keys(org, keytype = "SYMBOL"), error = function(e) character(0))
            sym <- first_hit(sym, ifelse(ids %in% official, ids, NA))
            sym[!is.na(sym) & sym == ""] <- NA
            sym
        }
        REOF

        # Without --gtf: genes and transcripts from the --assembly TxDb package
        if [ "${has_gtf}" != true ]; then
            if [ "${params.featurecounts_feature}" != exon ]; then
                echo "WARNING: --featurecounts_feature ${params.featurecounts_feature} needs --gtf; the ${params.assembly} package annotation counts exons" >&2
            fi
            Rscript - <<'REOF'
        source("symbol_lookup.R")
        assembly <- "${params.assembly}"
        p <- annotation_packages(assembly)
        txdb <- load_db(p[["txdb"]])
        org <- load_db(p[["org"]])
        saf_cols <- c("GeneID", "Chr", "Start", "End", "Strand")
        if (is.null(txdb)) {
            message("WARNING: no gene annotation package (TxDb) for --assembly ", assembly,
                    " in the container: no featureCounts gene counts (give --gtf to count genes)")
            write.table(setNames(data.frame(matrix(character(0), ncol = 5)), saf_cols), "genes.saf",
                        sep = "\\t", quote = FALSE, row.names = FALSE)
            write.table(data.frame(transcript_id = character(0), gene = character(0)), "tx2gene.tsv",
                        sep = "\\t", quote = FALSE, row.names = FALSE)
            quit(save = "no")
        }
        # every gene's exons (UCSC knownGene / refGene genes are Entrez gene IDs)
        exons <- unlist(GenomicFeatures::exonsBy(txdb, by = "gene"), use.names = TRUE)
        gene_ids <- names(exons)
        names(exons) <- NULL
        exons <- as.data.frame(exons)
        gene_sym <- lookup(org, gene_ids, "ENTREZID", "SYMBOL")
        gene_sym[is.na(gene_sym)] <- gene_ids[is.na(gene_sym)]
        saf <- unique(data.frame(GeneID = gene_sym, Chr = as.character(exons[["seqnames"]]),
                                 Start = exons[["start"]], End = exons[["end"]],
                                 Strand = as.character(exons[["strand"]])))
        write.table(saf, "genes.saf", sep = "\\t", quote = FALSE, row.names = FALSE)
        # each transcript's gene symbol, for tximport
        tx <- suppressMessages(AnnotationDbi::select(txdb, keys = AnnotationDbi::keys(txdb, keytype = "TXNAME"),
                                                     columns = "GENEID", keytype = "TXNAME"))
        tx <- tx[!is.na(tx[["GENEID"]]) & !duplicated(tx[["TXNAME"]]), ]
        tx_sym <- lookup(org, tx[["GENEID"]], "ENTREZID", "SYMBOL")
        tx_sym[is.na(tx_sym)] <- tx[["GENEID"]][is.na(tx_sym)]
        write.table(data.frame(transcript_id = tx[["TXNAME"]], gene = tx_sym), "tx2gene.tsv",
                    sep = "\\t", quote = FALSE, row.names = FALSE)
        message("No --gtf: ", length(unique(gene_sym)), " genes (", nrow(saf), " exons) and ", nrow(tx),
                " transcripts from ", p[["txdb"]], ", named with ", p[["org"]])
        REOF
            exit 0
        fi

        # From the GTF: each transcript's gene_id, and the features featureCounts
        # counts (keyed by transcript_id, or gene_id on lines without one)
        gzip -cdf ${gtf_file} | awk -F '\\t' -v OFS='\\t' -v q='"' -v feature='${params.featurecounts_feature}' '
            function attr(key,   s) {
                if (!match(\$9, "(^|[; ])" key " " q "[^" q "]*" q)) return ""
                s = substr(\$9, RSTART, RLENGTH)
                s = substr(s, index(s, q) + 1)
                return substr(s, 1, length(s) - 1)
            }
            !/^#/ && NF >= 9 {
                g = attr("gene_id"); if (g == "") next
                t = attr("transcript_id")
                if (t != "" && !(t in seen)) { seen[t] = 1; print t, g > "transcripts.tsv" }
                if (\$3 == feature) print ((t != "") ? t : g), \$1, \$4, \$5, \$7 > "features.tsv"
            }'
        if [ ! -s features.tsv ]; then
            echo "ERROR: --gtf has no '${params.featurecounts_feature}' lines (--featurecounts_feature)" >&2
            exit 1
        fi

        Rscript - <<'REOF'
        source("symbol_lookup.R")
        assembly <- "${params.assembly}"
        tx <- read.delim("transcripts.tsv", header = FALSE, quote = "", colClasses = "character",
                         col.names = c("transcript_id", "gene_id"))
        gene <- symbols_for_transcripts(tx[["transcript_id"]], assembly)
        by_tx <- sum(!is.na(gene))
        miss <- is.na(gene)
        gene[miss] <- symbols_for_genes(tx[["gene_id"]][miss], assembly)
        by_gene <- sum(!is.na(gene)) - by_tx
        miss <- is.na(gene)
        gene[miss] <- tx[["gene_id"]][miss]
        write.table(data.frame(transcript_id = tx[["transcript_id"]], gene = gene), "tx2gene.tsv",
                    sep = "\\t", quote = FALSE, row.names = FALSE)
        # gene_id -> symbol for feature lines without a transcript_id
        genes <- unique(tx[["gene_id"]])
        gene_label <- gene[match(genes, tx[["gene_id"]])]
        write.table(data.frame(id = genes, gene = gene_label), "gene_ids.tsv",
                    sep = "\\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
        message(nrow(tx), " transcripts in the GTF: ", by_tx, " named from their transcript ID, ", by_gene,
                " from their gene ID, ", sum(miss), " keep the GTF gene_id (", assembly, " annotation packages)")
        if (by_tx + by_gene < 0.5 * nrow(tx)) {
            message("WARNING: fewer than half of the GTF's transcripts could be named; check that --assembly matches the GTF")
        }
        REOF

        # featureCounts annotation (SAF): every counted feature under its gene
        awk -F '\\t' -v OFS='\\t' '
            FILENAME == ARGV[1] { if (FNR > 1) gene[\$1] = \$2; next }
            FILENAME == ARGV[2] { gene[\$1] = \$2; next }
            { print ((\$1 in gene) ? gene[\$1] : \$1), \$2, \$3, \$4, \$5 }' tx2gene.tsv gene_ids.tsv features.tsv \\
            | sort -u > genes.body
        { printf 'GeneID\\tChr\\tStart\\tEnd\\tStrand\\n'; cat genes.body; } > genes.saf
        rm -f genes.body
        """
}

// Gene-level salmon counts with tximport, and gene symbols for the transcript
// table. Each salmon transcript gets its gene from tx2gene.tsv (matched as is,
// then without version / GENCODE |-extras); transcripts that aren't in the
// GTF (e.g. a separately built --salmon_index) are looked up in the annotation
// packages with symbol_lookup.R; any left keep their own ID as their gene.
// tximport (countsFromAbundance = "no") then sums each gene's transcripts:
// estimated counts and TPM summed, length = abundance-weighted mean effective
// length - the usual input for DESeq2 / edgeR (e.g. tximport's offsets).
// Output in <reads dir>/counts/:
//  - <name>_salmon_gene_counts.csv: gene_symbol, length, TPM, num_reads
//  - <name>_salmon_transcript_counts.csv: transcript_id, gene_symbol, length,
//    effective_length, TPM, num_reads
process TXIMPORT {
    label 'tximport'
    tag "${sample.name} | ${name}"
    publishDir { "${readsDir(sample)}/counts/" }, mode: params.publish_mode, overwrite: false, pattern: "*_counts.csv"

    input:
        // staged together as quant/quant.sf + quant/aux_info/, salmon's layout
        tuple path(sample), val(name), path(quant_sf, stageAs: 'quant/*'), path(aux_info, stageAs: 'quant/*')
        path(tx2gene)
        path(symbol_lookup)

    output:
        tuple path(sample), path("${name}_salmon_*_counts.csv"), emit: counts

    script:
        """
        #!/bin/bash
        set -euo pipefail
        Rscript - <<'REOF'
        if (!requireNamespace("tximport", quietly = TRUE)) {
            stop("the tximport R package is not installed in the container: rebuild it from the updated biolab.def")
        }
        source("${symbol_lookup}")
        quant_file <- "${quant_sf}"
        quant <- read.delim(quant_file, quote = "", colClasses = c(Name = "character"))
        t2g <- read.delim("${tx2gene}", quote = "", colClasses = "character")
        ids <- quant[["Name"]]
        gene <- t2g[["gene"]][match(ids, t2g[["transcript_id"]])]
        miss <- is.na(gene)
        if (any(miss)) gene[miss] <- t2g[["gene"]][match(base_id(ids[miss]), base_id(t2g[["transcript_id"]]))]
        from_gtf <- sum(!is.na(gene))
        miss <- is.na(gene)
        if (any(miss)) gene[miss] <- symbols_for_transcripts(ids[miss], "${params.assembly}")
        looked_up <- sum(!is.na(gene)) - from_gtf
        miss <- is.na(gene)
        gene[miss] <- ids[miss]
        message(length(ids), " salmon transcripts: ", from_gtf, " matched to the annotation (tx2gene), ", looked_up,
                " named from the annotation packages, ", sum(miss), " keep their own ID")

        txi <- tximport::tximport(quant_file, type = "salmon", tx2gene = data.frame(TXNAME = ids, GENEID = gene))
        genes <- data.frame(gene_symbol = rownames(txi[["counts"]]), length = txi[["length"]][, 1],
                            TPM = txi[["abundance"]][, 1], num_reads = txi[["counts"]][, 1])
        write.csv(genes, "${name}_salmon_gene_counts.csv", row.names = FALSE, quote = FALSE)
        transcripts <- data.frame(transcript_id = ids, gene_symbol = gene, length = quant[["Length"]],
                                  effective_length = quant[["EffectiveLength"]], TPM = quant[["TPM"]],
                                  num_reads = quant[["NumReads"]])
        write.csv(transcripts, "${name}_salmon_transcript_counts.csv", row.names = FALSE, quote = FALSE)
        REOF
        """
}

// RNA-seq coverage tracks for one BAM: all reads always, plus one track per
// gene strand (forward / reverse) when the library is stranded (an
// unstranded library can't separate strands). deepTools' --filterRNAstrand
// assumes a dUTP (reverse) library, so for forward-stranded libraries the
// filter is swapped to keep the track names meaning the gene strand.
// Output in <reads dir>/bigwigs/: <bam>_<norm>.bw, and with a stranded
// library <bam>_forward_<norm>.bw and <bam>_reverse_<norm>.bw.
process RNA_BIGWIG {
    label 'rna_bigwig'
    tag "${sample.name} | ${bam.simpleName}"
    publishDir { "${readsDir(sample)}/bigwigs/" }, mode: params.publish_mode, overwrite: false, pattern: "*.bw"

    input:
        // strand: unstranded / forward / reverse (salmon's library type, or inferred)
        tuple path(sample), path(bam), path(bam_index), val(strand)
        path(blacklist_file)
        val(effective_genome_size)

    output:
        path "*.bw", emit: bigwig

    script:
        def blacklist = (blacklist_file.name == 'NO_BLACKLIST_FILE') ? '' : "--blackListFileName ${blacklist_file}"
        def norm = params.normalize_by
        def options = "--binSize 10 --ignoreForNormalization 'chrM' ${blacklist} --numberOfProcessors ${task.cpus} --effectiveGenomeSize ${effective_genome_size} --scaleFactor 1 --normalizeUsing '${norm}'"
        def commands = ["bamCoverage --bam ${bam} -o ${bam.simpleName}_${norm}.bw ${options}"]
        if (strand in ['forward', 'reverse']) {
            // gene strand of the track -> deepTools' filter (which assumes a reverse library)
            def filter = (strand == 'forward') ? [forward: 'reverse', reverse: 'forward'] : [forward: 'forward', reverse: 'reverse']
            commands << "bamCoverage --bam ${bam} -o ${bam.simpleName}_forward_${norm}.bw ${options} --filterRNAstrand ${filter['forward']}"
            commands << "bamCoverage --bam ${bam} -o ${bam.simpleName}_reverse_${norm}.bw ${options} --filterRNAstrand ${filter['reverse']}"
        }
        def command_lines = commands.join('\n        ')
        """
        #!/bin/bash
        set -euo pipefail
        export MPLCONFIGDIR="\$PWD/matplotlib-config"
        mkdir -p "\$MPLCONFIGDIR"
        ${command_lines}
        """
}

// BAM input (alignment already done): each input BAM made ready to join the
// pipeline where the aligners' BAMs would, and named as they would be - after
// the sample directory (target / control), or with --merge after the library -
// so every later step names its outputs as for fastq input.
//  - genome BAM: used as it is (linked, not copied) when its header says it is
//    coordinate-sorted (@HD SO:coordinate), otherwise coordinate-sorted here.
//    Its reads must be paired or not as --reads_type says (checked on the first
//    100,000 primary records), and it must hold reads.
//  - transcriptome BAM (STAR's *Aligned.toTranscriptome.out.bam, for salmon):
//    salmon needs each read's alignments together, so one that is
//    coordinate-sorted is sorted by read name; any other is used as it is.
// Output: <unit>.bam / <unit>.Aligned.toTranscriptome.out.bam, and
// QC/input_bam_<unit>.log recording the source file and what was done.
process PREPARE_INPUT_BAM {
    label 'prepare_input_bam'
    tag "${sample.name} | ${bam.name.tokenize('/').last()} (input BAM, ${kind})"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "input_bam_*.log"

    input:
        // staged in input/ so the output can carry the same name as the source file
        tuple path(sample), val(unit), val(kind), path(bam, stageAs: 'input/*')

    output:
        tuple path(sample), val(unit), val(kind), path("${out_bam}"), emit: bam
        path "input_bam_${log_name}.log"

    script:
        def src_name      = bam.name.tokenize('/').last()
        def transcriptome = (kind == 'transcriptome')
        out_bam  = transcriptome ? "${unit}.Aligned.toTranscriptome.out.bam" : "${unit}.bam"
        log_name = transcriptome ? "${unit}.toTranscriptome" : "${unit}"
        // samtools sort memory per thread: ~70% of the task's memory overall
        def sort_mem = Math.max(256, (task.memory.toMega() * 0.7 / task.cpus) as int)
        def layout = transcriptome ? '' : (params.reads_type == 'paired') ? """
        if [ "\$p" -eq 0 ]; then
            echo "ERROR: ${src_name} in ${sample.name} holds single-end reads, but --reads_type is paired" >&2
            exit 1
        fi""" : """
        if [ "\$p" -gt 0 ]; then
            echo "ERROR: ${src_name} in ${sample.name} holds paired-end reads, but --reads_type is single (use --reads_type paired)" >&2
            exit 1
        fi"""
        def sort_step = transcriptome ? """
        if [ "\$order" = coordinate ]; then
            samtools sort -n -@ ${task.cpus} -m ${sort_mem}M -T ${out_bam}.tmp -o ${out_bam} ${bam}
            action="coordinate-sorted: sorted by read name for salmon"
        else
            ln -s "\$(readlink -f ${bam})" ${out_bam}
            action="used as it is"
        fi""" : """
        if [ "\$order" = coordinate ]; then
            ln -s "\$(readlink -f ${bam})" ${out_bam}
            action="already coordinate-sorted: used as it is"
        else
            samtools sort -@ ${task.cpus} -m ${sort_mem}M -T ${out_bam}.tmp -o ${out_bam} ${bam}
            action="coordinate-sorted here (header sort order: \$order)"
        fi"""
        """
        #!/bin/bash
        set -euo pipefail
        if ! samtools quickcheck ${bam} 2> /dev/null; then
            echo "ERROR: ${src_name} in ${sample.name} is not a valid BAM file (samtools quickcheck failed: truncated, or not BAM)" >&2
            exit 1
        fi
        # sort order the header declares (@HD SO:)
        order=\$(samtools view -H ${bam} | awk -F '\\t' '\$1 == "@HD" { for (i = 2; i <= NF; i++) if (\$i ~ /^SO:/) print substr(\$i, 4) }')
        order=\${order:-unknown}
        # the first 100,000 primary records: how many, and how many paired (flag 0x1)
        counts=\$( { samtools view -F 0x900 ${bam} 2> /dev/null || true; } | head -n 100000 | awk -F '\\t' '{ n++; if (\$2 % 2 == 1) p++ } END { print n + 0, p + 0 }')
        n=\${counts% *}
        p=\${counts#* }
        if [ "\$n" -eq 0 ]; then
            echo "ERROR: ${src_name} in ${sample.name} holds no reads" >&2
            exit 1
        fi
        ${layout}
        ${sort_step}
        printf 'source\\t%s\\nkind\\t%s\\nused_as\\t%s\\nheader_sort_order\\t%s\\nreads_checked\\t%s\\npaired_reads_checked\\t%s\\naction\\t%s\\n' \\
            '${readsDir(sample)}/${src_name}' '${kind}' '${out_bam}' "\$order" "\$n" "\$p" "\$action" > input_bam_${log_name}.log
        """
}

// Pre-filter QC on each sorted alignment: read counts and duplication rate before
// MAPQ filtering. Runs alongside the filtering steps, not in front of them.
process PREFILTER_QC {
    label 'prefilter_qc'
    tag "${sample.name} | ${bam.name}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.log"

    input:
        tuple path(sample), path(bam)

    output:
        path "picard-dupStats_${bam.simpleName}.log"
        path "samtools-flagstat-prefiltered_${bam.simpleName}.log"

    script:
        """
        #!/bin/bash
        set -euo pipefail
        export JAVA_TOOL_OPTIONS="${javaHeap(task.memory)}"
        samtools flagstat -@ ${task.cpus} ${bam} &>> samtools-flagstat-prefiltered_${bam.simpleName}.log
        # Duplicate stats only (duplicates are removed after MAPQ filtering, in DEDUPLICATE_BAM)
        picard MarkDuplicates -I ${bam} -O /dev/null -METRICS_FILE picard-dupStats_${bam.simpleName}.log
        """
}

// MAPQ / pairing filter. The input is already coordinate-sorted (aligner output,
// or an input BAM after PREPARE_INPUT_BAM) and filtering keeps that order, so no
// re-sort is needed; the result is indexed here.
process QFILTER_BAM {
    label 'qfilter_bam'
    tag "${sample.name} | ${bam.name}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.log"
    publishDir { "${readsDir(sample)}/bams/" }, mode: params.publish_mode, overwrite: false, pattern: "*.{bam,bai}"

    input:
        tuple path(sample), path(bam)

    output:
        path "samtools-flagstat-postqfiltered_${bam.simpleName}.log"
        tuple path(sample), path("${out_bam}"), path("${out_bam}.bai"), emit: bam_qfiltered

    script:
        sam_flags = params.reads_type == 'paired' ? '-f 2' : '-F 4'
        out_bam = "${bam.simpleName}.MAPQ${params.mapq}.bam"
        """
        #!/bin/bash
        set -euo pipefail
        samtools view -@ ${task.cpus} -b ${sam_flags} -q ${params.mapq} -o ${out_bam} ${bam}
        samtools index -@ ${task.cpus} ${out_bam}
        samtools flagstat -@ ${task.cpus} ${out_bam} &>> samtools-flagstat-postqfiltered_${bam.simpleName}.log
        """
}

process DEDUPLICATE_BAM {
    label 'deduplicate_bam'
    tag "${sample.name} | ${bam.name}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.log"
    publishDir { "${readsDir(sample)}/bams/" }, mode: params.publish_mode, overwrite: false, pattern: "*.{bam,bai}"

    input:
        tuple path(sample), path(bam), path(bam_index)

    output:
        path "picard-deduplicate_${bam.simpleName}.log"
        path "samtools-flagstat_${bam.simpleName}.log"
        tuple path(sample), path("${bam.baseName}.NoDups.bam"), path("${bam.baseName}.NoDups.bam.bai"), emit: bam_deduplicated

    script:
        """
        #!/bin/bash
        set -euo pipefail
        export JAVA_TOOL_OPTIONS="${javaHeap(task.memory)}"
        picard MarkDuplicates -I ${bam} -O ${bam.baseName}.NoDups.bam -REMOVE_DUPLICATES true -METRICS_FILE picard-deduplicate_${bam.simpleName}.log
        samtools index -@ ${task.cpus} ${bam.baseName}.NoDups.bam
        samtools flagstat -@ ${task.cpus} ${bam.baseName}.NoDups.bam &>> samtools-flagstat_${bam.simpleName}.log
        """
}

// Merge mode: combine one sample's per-file final BAMs (each already
// MAPQ-filtered and de-duplicated as its own library) into the sample's BAM,
// named as it would be without --merge so every later step is unchanged.
process MERGE_BAMS {
    label 'merge_bams'
    tag "${sample.name} | ${merged_name}"
    publishDir { "${readsDir(sample)}/bams/" }, mode: params.publish_mode, overwrite: false, pattern: "*.{bam,bai}"

    input:
        tuple path(sample), val(merged_name), path(bams, stageAs: 'in/*'), path(bam_index, stageAs: 'in/*')

    output:
        tuple path(sample), path("${merged_name}"), path("${merged_name}.bai"), emit: bam_merged

    script:
        def input_args = asList(bams).collect { b -> "-I ${b}" }.join(' ')
        """
        #!/bin/bash
        set -euo pipefail
        export JAVA_TOOL_OPTIONS="${javaHeap(task.memory)}"
        picard MergeSamFiles ${input_args} -O ${merged_name} -SORT_ORDER coordinate -USE_THREADING true
        samtools index -@ ${task.cpus} ${merged_name}
        """
}

process GET_SCALE_FACTOR {
    label 'scale_factor'
    tag "${sample_target.name} | ${bam_norm.simpleName}"
    publishDir { "${readsDir(sample_target)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*.txt"

    input:
        tuple path(sample_target), path(bam_target), path(bam_index_target)
        // stageAs avoids a work-dir name collision: sample_norm is the same
        // physical reads directory as sample_target (e.g. the target's own
        // ecoli/spike-in alignment), so it must be staged under a distinct name.
        tuple path(sample_norm, stageAs: 'sample_norm'), path(bam_norm), path(bam_index_norm)

    output:
        tuple val("${bam_norm.simpleName}"), stdout, emit: scale_factor
        path "scale_factor_${bam_target.simpleName}_${bam_norm.simpleName}.txt"

    script:
        """
        #!/bin/bash
        set -euo pipefail
        # Read counts from the BAM indexes (idxstats: mapped + unmapped per reference),
        # the same totals as samtools view -c without reading the whole BAMs
        count_target=\$(samtools idxstats ${bam_target} | awk '{s += \$3 + \$4} END {print s}')
        count_norm=\$(samtools idxstats ${bam_norm} | awk '{s += \$3 + \$4} END {print s}')
        echo "${bam_target}: \$count_target" > scale_factor_${bam_target.simpleName}_${bam_norm.simpleName}.txt
        echo "${bam_norm}: \$count_norm" >> scale_factor_${bam_target.simpleName}_${bam_norm.simpleName}.txt
        if [ "\${count_norm:-0}" -eq 0 ]; then
            echo "ERROR: ${bam_norm} has no reads after filtering, so there is no scale factor for ${bam_target}" >&2
            exit 1
        fi
        awk -v t="\$count_target" -v s="\$count_norm" 'BEGIN { print t / s }' | tee -a scale_factor_${bam_target.simpleName}_${bam_norm.simpleName}.txt
        """
}

process BIGWIG_COVERAGE {
    label 'bigwig'
    tag "${sample.name} | ${bam.simpleName}"
    publishDir { "${readsDir(sample)}/bigwigs/" }, mode: params.publish_mode, overwrite: false, pattern: "*.bw"

    input:
        tuple path(sample), path(bam), path(bam_index)
        path(blacklist_file)
        val(effective_genome_size)
        tuple val(scale_source), val(scale_factor)
        val(direction)

    output:
        path "${bw_name}", emit: bigwig

    script:
        blacklist = (blacklist_file.name == 'NO_BLACKLIST_FILE') ? '' : "--blackListFileName ${blacklist_file}"
        coverage_options = "--binSize 10 --ignoreForNormalization 'chrM' ${blacklist} --numberOfProcessors ${task.cpus} --effectiveGenomeSize ${effective_genome_size}"
        if (params.reads_type == 'paired') {
            coverage_options += ' --extendReads'
        }
        if (params.assay == 'mnaseq') {
            coverage_options += ' --MNase'
        }
        // (RNA-seq tracks are made by RNA_BIGWIG; `direction` is unused here)
        if (scale_source == 'None') {    // unscaled track (a scaled one keeps its name even if the factor is 1)
            bw_name = "${bam.simpleName}_${params.normalize_by}.bw"
            coverage_options += " --scaleFactor 1 --normalizeUsing '${params.normalize_by}'"
        } else {
            bw_name = "${bam.simpleName}_${scale_source}-scaled.bw"
            coverage_options += " --normalizeUsing 'None' --scaleFactor ${scale_factor.toString().replace('\"', '')}"
        }

        """
        #!/bin/bash
        set -euo pipefail
        export MPLCONFIGDIR="\$PWD/matplotlib-config"
        mkdir -p "\$MPLCONFIGDIR"
        bamCoverage --bam ${bam} -o ${bw_name} ${coverage_options}
        """
}

process BIGWIG_BAMCOMPARE {
    label 'bamcompare'
    // retry if killed for memory, otherwise skip
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample_target.name} | vs ${bam_control.simpleName}"
    publishDir { "${readsDir(sample_target)}/bigwigs/" }, mode: params.publish_mode, overwrite: false, pattern: "*.bw"

    input:
        tuple path(sample_target), path(bam_target), path(bam_index_target)
        tuple path(sample_control, stageAs: 'sample_control'), path(bam_control), path(bam_index_control)
        path(blacklist_file)
        val(effective_genome_size)

    output:
        path "${bw_name}", emit: bigwig

    script:
        blacklist = (blacklist_file.name == 'NO_BLACKLIST_FILE') ? '' : "--blackListFileName ${blacklist_file}"
        coverage_options = "--binSize 10 --ignoreForNormalization 'chrM' ${blacklist} --numberOfProcessors ${task.cpus} --effectiveGenomeSize ${effective_genome_size}"
        if (params.reads_type == 'paired') {
            coverage_options += ' --extendReads'
        }
        if (params.assay == 'mnaseq') {
            coverage_options += ' --MNase'
        }
        bw_name = "${sample_target.simpleName}_without_${bam_control.simpleName}.bw"   // sample_control is staged as "sample_control", so name from the BAM

        """
        #!/bin/bash
        set -euo pipefail
        export MPLCONFIGDIR="\$PWD/matplotlib-config"
        mkdir -p "\$MPLCONFIGDIR"
        bamCompare -b1 ${bam_target} -b2 ${bam_control} -o ${bw_name} --operation subtract -of bigwig ${coverage_options} --effectiveGenomeSize ${effective_genome_size} --scaleFactorsMethod None
        bigWigToWig ${bw_name} ${bw_name.replaceAll('.bw', '.wig')}
        awk -v OFS='\t' -F'\t' '\$4 = (\$4 > 0 ? \$4 : 1e-30) 1' ${bw_name.replaceAll('.bw', '.wig')} > ${bw_name.replaceAll('.bw', '_nonegative.wig')}
        # chromosome sizes from the BAM header (@SQ SN:<name> LN:<length>)
        samtools view -H ${bam_target} | awk -F '\t' -v OFS='\t' '\$1 == "@SQ" { for (i = 2; i <= NF; i++) { if (\$i ~ /^SN:/) n = substr(\$i, 4); if (\$i ~ /^LN:/) l = substr(\$i, 4) } print n, l }' > chrom.sizes
        wigToBigWig ${bw_name.replaceAll('.bw', '_nonegative.wig')} chrom.sizes ${bw_name}
        """
}

process BEDGRAPH_COVERAGE {
    label 'bedgraph'
    tag "${sample.name}"

    input:
        tuple path(sample), path(bam), path(bam_index)
        path(blacklist_file)
        val(effective_genome_size)

    output:
        tuple path(sample), path("${bam.simpleName}.bedgraph"), emit: bedgraph

    script:
        blacklist = (blacklist_file.name == 'NO_BLACKLIST_FILE') ? '' : "--blackListFileName ${blacklist_file}"
        coverage_options = "--binSize 10 --ignoreForNormalization 'chrM' ${blacklist} --numberOfProcessors ${task.cpus} --effectiveGenomeSize ${effective_genome_size}"
        if (params.reads_type == 'paired') {
            coverage_options += ' --extendReads'
        }
        if (params.assay == 'mnaseq') {
            coverage_options += ' --MNase'
        }

        """
        #!/bin/bash
        set -euo pipefail
        export MPLCONFIGDIR="\$PWD/matplotlib-config"
        mkdir -p "\$MPLCONFIGDIR"
        bamCoverage --bam ${bam} --outFileFormat bedgraph -o ${bam.simpleName}.bedgraph ${coverage_options}
        """
}

process MACS_PEAKS {
    label 'macs_peaks'
    tag "${sample_target.name}"
    publishDir { "${readsDir(sample_target)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*"

    input:
        tuple path(sample_target), path(bam_target), path(bam_index_target)
        val(effective_genome_size)

    output:
        tuple val(sample_target.name), path("${peaks_file}.narrowPeak"), emit: macs_narrowpeak
        tuple val(sample_target.name), path("${peaks_file}.broadPeak"), emit: macs_broadpeak
        tuple val(sample_target.name), path("${peaks_file}.gappedPeak"), emit: macs_gappedpeak

    script:
        bamformat  = (params.reads_type == 'paired') ? 'BAMPE' : 'BAM'
        parameters = "--keep-dup all --format ${bamformat} --gsize ${effective_genome_size} --qvalue ${params.macs_qvalue}"
        parameters += macsShiftModelArgs(params.assay, params.reads_type)

        command    = "macs3 callpeak -t ${bam_target} ${parameters} --nolambda --outdir ./ -n ${bam_target.simpleName}"
        peaks_file = "${bam_target.simpleName}_peaks"
        """
        #!/bin/bash
        set -euo pipefail
        # narrow and broad calls run at the same time (each is single-threaded);
        # the broad call works in its own folder so the two don't share files
        rc=0
        ${command} > macs_narrow.log 2>&1 &
        narrow=\$!
        ${command} --broad --outdir broad > macs_broad.log 2>&1 &
        broad=\$!
        wait \$narrow || rc=\$?
        wait \$broad || rc=\$?
        if [ "\$rc" -ne 0 ]; then cat macs_narrow.log macs_broad.log >&2; exit "\$rc"; fi
        mv broad/${peaks_file}.broadPeak broad/${peaks_file}.gappedPeak .
        """
}

process MACS_PEAKS_WITH_CONTROL {
    label 'macs_peaks_control'
    tag "${sample_target.name} | vs ${bam_control.simpleName}"
    publishDir { "${readsDir(sample_target)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*"

    input:
        tuple path(sample_target), path(bam_target), path(bam_index_target)
        tuple path(sample_control, stageAs: 'sample_control'), path(bam_control), path(bam_index_control)
        val(effective_genome_size)

    output:
        tuple val(sample_target.name), path("${peaks_file}.narrowPeak"), emit: macs_narrowpeak
        tuple val(sample_target.name), path("${peaks_file}.broadPeak"), emit: macs_broadpeak
        tuple val(sample_target.name), path("${peaks_file}.gappedPeak"), emit: macs_gappedpeak

    script:
        bamformat  = (params.reads_type == 'paired') ? 'BAMPE' : 'BAM'
        parameters = "--keep-dup all --format ${bamformat} --gsize ${effective_genome_size} --qvalue ${params.macs_qvalue}"
        parameters += macsShiftModelArgs(params.assay, params.reads_type)

        command    = "macs3 callpeak -t ${bam_target} -c ${bam_control} ${parameters} --outdir ./ -n ${bam_target.simpleName}_without_${bam_control.simpleName}-control"
        peaks_file = "${bam_target.simpleName}_without_${bam_control.simpleName}-control_peaks"
        """
        #!/bin/bash
        set -euo pipefail
        # narrow and broad calls run at the same time (each is single-threaded);
        # the broad call works in its own folder so the two don't share files
        rc=0
        ${command} > macs_narrow.log 2>&1 &
        narrow=\$!
        ${command} --broad --outdir broad > macs_broad.log 2>&1 &
        broad=\$!
        wait \$narrow || rc=\$?
        wait \$broad || rc=\$?
        if [ "\$rc" -ne 0 ]; then cat macs_narrow.log macs_broad.log >&2; exit "\$rc"; fi
        mv broad/${peaks_file}.broadPeak broad/${peaks_file}.gappedPeak .
        """
}

// Shared MACS3 --nomodel / --shift / --extsize logic used by both MACS_PEAKS processes
def macsShiftModelArgs(assay, reads_type) {
    if (assay == 'cutntag') {
        return (reads_type == 'paired') ? ' --nomodel' : ' --nomodel --shift 0 --extsize 200'
    } else if (assay == 'chipseq') {
        return ' --nomodel'
    } else {
        // atacseq and any other/default assay
        return (reads_type == 'paired') ? ' --nomodel' : ' --nomodel --shift -100 --extsize 200'
    }
}

process SEACR_PEAKS {
    label 'seacr_peaks'
    // retry if killed for memory, otherwise skip
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample.name}"
    publishDir { "${readsDir(sample)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.stringent.bed"

    input:
        tuple path(sample), path(bedgraph)

    output:
        tuple val(sample.name), path("${peaks_file_prefix}.stringent.bed"), emit: seacr_peaks

    script:
        peaks_file_prefix = "${bedgraph.simpleName}_peaks"
        """
        #!/bin/bash
        set -euo pipefail
        SEACR ${bedgraph} ${params.seacr_threshold} non stringent ${peaks_file_prefix}
        """
}

process SEACR_PEAKS_WITH_CONTROL {
    label 'seacr_peaks_control'
    // retry if killed for memory, otherwise skip
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample_target.name} | vs ${bedgraph_control.simpleName}"
    publishDir { "${readsDir(sample_target)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.stringent.bed"

    input:
        tuple path(sample_target), path(bedgraph_target)
        tuple path(sample_control, stageAs: 'sample_control'), path(bedgraph_control)

    output:
        tuple val(sample_target.name), path("${peaks_file_prefix}.stringent.bed"), emit: seacr_peaks

    script:
        peaks_file_prefix = "${bedgraph_target.simpleName}_without_${bedgraph_control.simpleName}-control_peaks"
        """
        #!/bin/bash
        set -euo pipefail
        SEACR ${bedgraph_target} ${bedgraph_control} non stringent ${peaks_file_prefix}
        """
}

process GOPEAKS_PEAKS {
    label 'gopeaks_peaks'
    // retry if killed for memory, otherwise skip (like the other secondary peak callers)
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample.name}"
    publishDir { "${readsDir(sample)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.bed"

    input:
        tuple path(sample), path(bam), path(bam_index)

    output:
        tuple val(sample.name), path("${bam.simpleName}_gopeaks_peaks.bed"), emit: gopeaks_peaks

    script:
        """
        #!/bin/bash
        set -euo pipefail
        gopeaks -b ${bam} -o ${bam.simpleName}_gopeaks -p ${params.gopeaks_pvalue}
        """
}

process GOPEAKS_PEAKS_WITH_CONTROL {
    label 'gopeaks_peaks_control'
    // retry if killed for memory, otherwise skip (like the other secondary peak callers)
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample_target.name} | vs ${bam_control.simpleName}"
    publishDir { "${readsDir(sample_target)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.bed"

    input:
        tuple path(sample_target), path(bam_target), path(bam_index_target)
        tuple path(sample_control, stageAs: 'sample_control'), path(bam_control), path(bam_index_control)

    output:
        tuple val(sample_target.name), path("${peaks_file}_gopeaks_peaks.bed"), emit: gopeaks_peaks

    script:
        peaks_file = "${bam_target.simpleName}_without_${bam_control.simpleName}-control"
        """
        #!/bin/bash
        set -euo pipefail
        gopeaks -b ${bam_target} -c ${bam_control} -o ${bam_target.simpleName}_without_${bam_control.simpleName}-control_gopeaks -p ${params.gopeaks_pvalue}
        """
}

// Genrich reads alignments grouped by read name, so each final BAM is sorted
// by name once here (multi-threaded) and shared by both Genrich processes.
process NAME_SORT_BAM {
    label 'name_sort_bam'
    tag "${sample.name} | ${bam.name}"

    input:
        tuple path(sample), path(bam), path(bam_index)

    output:
        tuple path(sample), path("${bam.simpleName}.namesorted.bam"), emit: bam_namesorted

    script:
        """
        #!/bin/bash
        set -euo pipefail
        samtools sort -n -@ ${task.cpus} -o ${bam.simpleName}.namesorted.bam ${bam}
        """
}

// Genrich options shared by both Genrich processes, chosen from the assay and
// read type:
//  - ATAC-seq: -j (ATAC mode: intervals centred on Tn5 cut sites, with the
//    standard +5/-5 bp Tn5 shift); single-end reads also need -y so unpaired
//    alignments (their 5' cut site) are used.
//  - Other assays, paired-end: whole fragments from proper pairs (default).
//  - Other assays, single-end: -w extends reads to the fragment size, like
//    MACS --extsize.
// BAMs are already MAPQ-filtered and de-duplicated, so -m and -r are not used.
// Text value of an optional param, '' when unset. An empty value on the
// command line (e.g. --genrich_exclude_chr '') arrives as boolean true.
def optionalParam(value) {
    def text = (value == null || value instanceof Boolean) ? '' : value.toString().trim()
    return (text in ['true', 'false']) ? '' : text
}

def genrichArgs(blacklist_file) {
    def args = []
    if (params.assay == 'atacseq') {
        args << '-j'
        if (params.reads_type != 'paired') { args << '-y' }
    } else if (params.reads_type != 'paired') {
        args << "-w ${params.genrich_extsize}"
    }
    def exclude_chr = optionalParam(params.genrich_exclude_chr)
    def qvalue      = optionalParam(params.genrich_qvalue)
    if (exclude_chr) { args << "-e ${exclude_chr}" }
    if (blacklist_file.name != 'NO_BLACKLIST_FILE') { args << "-E ${blacklist_file}" }
    args << (qvalue ? "-q ${qvalue}" : "-p ${params.genrich_pvalue}")
    args << "-a ${params.genrich_min_auc}"
    args << "-g ${params.genrich_max_gap}"
    return args.join(' ')
}

// Run Genrich with its -v progress/count report going to a log for QC. If it
// fails, the log is printed to stderr and its real exit code kept, so an
// out-of-memory kill is retried with more memory.
def genrichCommand(genrich_args, log_file) {
    return [
        "set +e",
        "Genrich ${genrich_args} -v 2> ${log_file}",
        'rc=$?',
        "set -e",
        'if [ "$rc" -ne 0 ]; then',
        "    cat ${log_file} >&2",
        '    exit "$rc"',
        "fi"
    ].join('\n        ')
}

process GENRICH_PEAKS {
    label 'genrich_peaks'
    // retry if killed for memory, otherwise skip (like the other secondary peak callers)
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample.name}"
    publishDir { "${readsDir(sample)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.narrowPeak"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "genrich_*.log"

    input:
        tuple path(sample), path(bam)
        path(blacklist_file)

    output:
        tuple val(sample.name), path("${peaks_name}_genrich_peaks.narrowPeak"), emit: genrich_peaks
        path "genrich_${peaks_name}.log"

    script:
        peaks_name = "${bam.simpleName}"
        genrich_cmd = genrichCommand("-t ${bam} -o ${peaks_name}_genrich_peaks.narrowPeak ${genrichArgs(blacklist_file)}", "genrich_${peaks_name}.log")
        """
        #!/bin/bash
        set -euo pipefail
        ${genrich_cmd}
        """
}

process GENRICH_PEAKS_WITH_CONTROL {
    label 'genrich_peaks_control'
    errorStrategy { task.exitStatus in [104, 134, 137, 139, 140, 143, 247] ? 'retry' : 'ignore' }
    tag "${sample_target.name} | vs ${bam_control.simpleName}"
    publishDir { "${readsDir(sample_target)}/peaks/" }, mode: params.publish_mode, overwrite: false, pattern: "*.narrowPeak"
    publishDir { "${readsDir(sample_target)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "genrich_*.log"

    input:
        tuple path(sample_target), path(bam_target)
        tuple path(sample_control, stageAs: 'sample_control'), path(bam_control)
        path(blacklist_file)

    output:
        tuple val(sample_target.name), path("${peaks_name}_genrich_peaks.narrowPeak"), emit: genrich_peaks
        path "genrich_${peaks_name}.log"

    script:
        peaks_name = "${bam_target.simpleName}_without_${bam_control.simpleName}-control"
        genrich_cmd = genrichCommand("-t ${bam_target} -c ${bam_control} -o ${peaks_name}_genrich_peaks.narrowPeak ${genrichArgs(blacklist_file)}", "genrich_${peaks_name}.log")
        """
        #!/bin/bash
        set -euo pipefail
        ${genrich_cmd}
        """
}

// FRiP (fraction of reads in peaks) for every peak file a sample produced,
// scored against that sample's final BAM, written to one table in QC/.
// Reads = mapped primary alignments (-F 0x904: no unmapped, secondary or
// supplementary); paired-end mates are counted individually, as in ENCODE's
// FRiP. A read overlapping several peaks is counted once.
process FRIP {
    label 'frip'
    tag "${sample.name}"
    publishDir { "${readsDir(sample)}/QC/" }, mode: params.publish_mode, overwrite: false, pattern: "*_FRiP.txt"

    input:
        tuple path(sample), path(bam), path(bam_index), path(peak_files, stageAs: 'peaks/*')

    output:
        path "${sample.simpleName}_FRiP.txt"

    script:
        """
        #!/bin/bash
        set -euo pipefail
        out=${sample.simpleName}_FRiP.txt
        total=\$(samtools view -c -@ ${task.cpus} -F 0x904 ${bam})
        {
            echo "# FRiP (fraction of reads in peaks) for ${sample.name}"
            echo "# Reads: ${bam}, mapped primary alignments (samtools -F 0x904); paired-end mates counted individually."
            echo "# A read overlapping several peaks counts once. total_reads includes reads on chromosomes a caller excluded (e.g. chrM)."
            printf 'peak_file\\tpeak_caller\\tpeaks\\treads_in_peaks\\ttotal_reads\\tFRiP\\n'
            for f in \$(ls peaks/ | sort); do
                case "\$f" in
                    *_genrich_peaks.narrowPeak) caller=Genrich ;;
                    *_gopeaks_peaks.bed)        caller=GoPeaks ;;
                    *.stringent.bed)            caller=SEACR ;;
                    *.narrowPeak)               caller=MACS3_narrow ;;
                    *.broadPeak)                caller=MACS3_broad ;;
                    *.gappedPeak)               caller=MACS3_gapped ;;
                    *)                          caller=other ;;
                esac
                peaks=\$(awk '!/^(#|track|browser)/ && NF >= 3 {n++} END {print n+0}' "peaks/\$f")
                in_peaks=\$(samtools view -c -@ ${task.cpus} -F 0x904 -L "peaks/\$f" ${bam})
                frip=\$(awk -v a="\$in_peaks" -v b="\$total" 'BEGIN { if (b > 0) printf "%.4f", a / b; else print "NA" }')
                printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\$f" "\$caller" "\$peaks" "\$in_peaks" "\$total" "\$frip"
            done
        } > "\$out"
        """
}
