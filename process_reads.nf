#!/usr/bin/env nextflow
/*
 * ===================================================
 *  Process Reads Pipeline - main workflow
 * ===================================================
 * Process Illumina raw reads (.fastq.gz) from CUT&Tag, ChIPseq, ATACseq,
 * RNAseq, or other high-throughput next-generation genomic/transcriptomic
 * sequencing.
 *
 * Run locally:  nextflow run process_reads.nf -c process_reads.config -profile standard --target reads/ --genome_index /path/to/index
 * Run on SLURM: nextflow run process_reads.nf -c process_reads.config -profile slurm    --target reads/ --genome_index /path/to/index
 *
 * RNA-seq (--assay rnaseq): STAR alignment (--genome_index = existing STAR genome
 * directory), featureCounts gene counts always and salmon transcript counts, both
 * with gene symbols; strandedness detected by salmon:
 *   --genome_index /path/to/star_genome_dir --gtf genes.gtf
 * salmon on the trimmed reads with an existing salmon index (with either aligner;
 * without one, salmon quantifies STAR's transcriptome alignments):
 *   ... --salmon_index /path/to/salmon_index
 * HISAT2 instead of STAR; salmon only with --salmon_index (HISAT2's genome
 * alignments can't be given to salmon), otherwise skipped and strandedness
 * inferred from the alignments:
 *   --use_hisat2 --genome_index /path/to/hisat2/genome --gtf genes.gtf [--salmon_index /path/to/salmon_index]
 * Without --gtf, featureCounts counts the genes of the --assembly's Bioconductor
 * annotation package (TxDb: mm9, mm10, hg19, hg38, rn6), with chromosome names
 * matched to the alignments, and salmon on STAR's alignments reads the
 * transcripts from the STAR index itself (an index generated with its
 * annotation). Alignments, QC and bigwigs are made in every case.
 *
 * BAM input (alignment already done): a --target / --control directory may hold
 * BAM files instead of fastq.gz - its files decide, per directory, with no option
 * to set; a directory holding both is processed from its fastq.gz reads. Input
 * BAMs skip trimming, FastQC of raw reads and alignment: they are
 * coordinate-sorted if their header doesn't say they are, named after the
 * sample directory like the aligners' BAMs (PREPARE_INPUT_BAM), and from there
 * the workflow runs as usual (pre-filter QC, MAPQ filter, de-duplication,
 * --merge, bigwigs, peaks, FRiP, featureCounts and strandedness, MultiQC).
 * One genome BAM per directory, or with --merge (single-end) one per library.
 * No E. coli / spike-in normalization for BAM input: bigwigs are normalized
 * with --normalize_by. RNA-seq salmon runs only when STAR's transcriptome
 * alignments are given next to the genome BAM (*Aligned.toTranscriptome.out.bam;
 * transcripts from --gtf with --genome_fasta, or from --genome_index, the STAR
 * genome directory). --genome_index is otherwise only needed for fastq input.
 *   --target aligned/SAMPLE-1/ --assay cutntag    (SAMPLE-1/<any name>.bam -> SAMPLE-1.* outputs)
 */

include { MD5SUMCHECK; FASTQC as FASTQC_RAW; FASTQC as FASTQC_TRIMMED; MULTIQC } from './modules.nf'
include { BOWTIE2 as ALIGN_MAIN; BOWTIE2 as ALIGN_ECOLI; BOWTIE2 as ALIGN_SPIKEIN } from './modules.nf'
include { HISAT2 as ALIGN_RNA_HISAT2; STAR_ALIGN as ALIGN_RNA_STAR; TRANSCRIPT_FASTA; SALMON_QUANT } from './modules.nf'
include { GENE_ANNOTATION; FEATURECOUNTS; INFER_STRANDEDNESS; TXIMPORT; RNA_BIGWIG; salmonIndex; salmonLibType; unitName; optionalParam; starIndexAnnotated } from './modules.nf'
include { CUTADAPT; PREFILTER_QC; QFILTER_BAM; DEDUPLICATE_BAM; PREPARE_INPUT_BAM } from './modules.nf'
include { GET_SCALE_FACTOR as ECOLI_SCALE_FACTOR_TARGET; GET_SCALE_FACTOR as ECOLI_SCALE_FACTOR_CONTROL; GET_SCALE_FACTOR as SPIKEIN_SCALE_FACTOR_TARGET; GET_SCALE_FACTOR as SPIKEIN_SCALE_FACTOR_CONTROL } from './modules.nf'
include { BIGWIG_COVERAGE as BIGWIGS_ECOLI_SCALE_FACTOR_TARGET; BIGWIG_COVERAGE as BIGWIGS_SPIKEIN_SCALE_FACTOR_TARGET; BIGWIG_COVERAGE as BIGWIGS_NO_SCALE_FACTOR_TARGET } from './modules.nf'
include { BIGWIG_COVERAGE as BIGWIGS_ECOLI_SCALE_FACTOR_CONTROL; BIGWIG_COVERAGE as BIGWIGS_SPIKEIN_SCALE_FACTOR_CONTROL; BIGWIG_COVERAGE as BIGWIGS_NO_SCALE_FACTOR_CONTROL } from './modules.nf'
include { MERGE_BAMS; BIGWIG_COVERAGE as BIGWIGS_REPLICATES } from './modules.nf'
include { BIGWIG_BAMCOMPARE; BEDGRAPH_COVERAGE } from './modules.nf'
include { MACS_PEAKS; MACS_PEAKS_WITH_CONTROL; SEACR_PEAKS; SEACR_PEAKS_WITH_CONTROL; GOPEAKS_PEAKS; GOPEAKS_PEAKS_WITH_CONTROL } from './modules.nf'
include { NAME_SORT_BAM; GENRICH_PEAKS; GENRICH_PEAKS_WITH_CONTROL; FRIP } from './modules.nf'

def display_start() {
    log.info """\
        ===================================================
            P R O C E S S   R E A D S   P I P E L I N E
        ===================================================
        DESCRIPTION:
        Process Illumina raw reads (.fastq.gz) from CUT&Tag,
        ChIPseq, ATACseq, RNAseq, or other high-throughput
        next-generation genomic/transcriptomic sequences.
        OUTPUTS:
        - QC reports (.html)
        - Alignment (.bam)
        - Coverage (.bw)
        - Peaks (.bed, .narrowPeak, .broadPeak)
        - RNA-seq gene / transcript counts (.csv)
        ---------------------------------------------------
        AUTHOR:
        Eric Arezza
        earezza17@gmail.com
        ---------------------------------------------------
        VERSION: ${workflow.manifest.version}
        NEXTFLOW: ${nextflow.version}
        PROFILE: ${workflow.profile}
        ===================================================
        target          : ${params.target}
        control         : ${params.control}
        reads_type      : ${params.reads_type}
        length          : ${params.length}
        assay           : ${params.assay}
        assembly        : ${params.assembly}
        genome_index    : ${params.genome_index}
        use_hisat2      : ${params.use_hisat2}
        salmon_index    : ${params.salmon_index}
        salmon_libtype  : ${params.salmon_libtype ?: 'A'}
        genome_fasta    : ${params.genome_fasta}
        gtf             : ${optionalParam(params.gtf) ?: (assembly_annotation() ? "none - genes from the ${params.assembly} TxDb package" : 'none (no featureCounts gene counts)')}
        outdir          : ${params.outdir ?: params.target}
    """.stripIndent(true)
}

// Build a (sample_dir, reads) channel for a directory of fastq.gz files.
// One directory = one sample, so a directory must hold exactly one R1/R2 pair
// (paired-end) or one file (single-end) - every output is named after the
// directory. Exception: with --merge, a single-end directory may hold several
// files; each is processed as its own library (outputs named after the file)
// and the final BAMs are merged into the sample's BAM.
def get_reads_ch(reads_dir) {
    if (!reads_dir) {
        return channel.empty()
    }
    assert file(reads_dir).exists() : "Cannot find reads directory: ${reads_dir}"

    if (params.reads_type == 'paired') {
        def pairFiles = files("${reads_dir}/*_R{1,2}*.fastq.gz")
        assert pairFiles.size() > 0 : "Expected paired reads (R1/R2)...check files in ${reads_dir}"
        assert pairFiles.size() == 2 : "Expected exactly one R1/R2 pair in ${reads_dir} but found ${pairFiles.size()} files. Put each sample in its own directory (or concatenate lanes first)"
        return channel.fromFilePairs("${reads_dir}/*_R{1,2}*.fastq.gz", type: 'file')
            .map { _pairId, readPair -> tuple(file(reads_dir), readPair) }
    } else {
        def singleFiles = files("${reads_dir}/*.fastq.gz")
        assert singleFiles.size() > 0 : "Expected reads...check files in ${reads_dir}"
        assert params.merge || singleFiles.size() == 1 : "Found ${singleFiles.size()} single-end files in ${reads_dir}. Use --merge to process each as its own library and merge them into one sample, or put each sample in its own directory"
        if (params.merge) {
            // per-file outputs are named after the file, the merged ones after the directory
            def ids = singleFiles.collect { f -> f.name.replaceAll('(_trimmed)?\\.(fastq|fq)(\\.gz)?$', '') }
            assert ids.toSet().size() == ids.size() : "--merge: file names in ${reads_dir} must differ before .fastq.gz (found ${ids})"
            assert !ids.any { String id -> id.contains('.') } : "--merge: file names in ${reads_dir} may not contain '.' before .fastq.gz (found ${ids})"
            assert !(file(reads_dir).simpleName in ids) : "--merge: a file in ${reads_dir} is named like the directory itself ('${file(reads_dir).simpleName}'), so its outputs would clash with the merged ones. Rename the file"
        }
        return channel.fromPath("${reads_dir}/*.fastq.gz", type: 'file')
            .map { f -> tuple(file(reads_dir), f) }
    }
}

// What a reads directory (--target / --control) holds, from its files, worked
// out before anything runs: fastq.gz reads (processed from the start - also when
// BAM files are there too) or BAM files of reads already aligned. Returns:
//   type           'fastq' or 'bam'
//   count          libraries in the directory (used by --merge): fastq.gz files, or genome BAMs
//   genome         BAM input: [unit: BAM] - unit names the outputs: the directory
//                  (as for fastq input), or with --merge the library
//   transcriptome  BAM input: [unit: STAR transcriptome BAM (*toTranscriptome*.bam)] for salmon
//   ignored        BAM files not used (all of them for fastq input; <name>_ecoli.bam /
//                  <name>_spikein.bam for BAM input - no E. coli / spike-in normalization)
// One genome BAM per directory (one sample), like one R1/R2 pair; with --merge
// (single-end) several, one per library, matched to their transcriptome BAMs by
// library name (rep1.bam / rep1Aligned.sortedByCoord.out.bam with
// rep1Aligned.toTranscriptome.out.bam).
def scan_inputs(reads_dir) {
    def dir = file(reads_dir as String)
    assert dir.exists() && dir.isDirectory() : "Cannot find reads directory: ${reads_dir}"
    def fastqs = files("${reads_dir}/*.fastq.gz")
    def bams   = files("${reads_dir}/*.bam").sort(false) { f -> f.name }
    assert fastqs || bams : "No reads in ${reads_dir}: expected fastq.gz files, or BAM files of reads already aligned"
    if (fastqs) {
        return [type: 'fastq', count: fastqs.size(), genome: [:], transcriptome: [:], ignored: bams]
    }

    def merge_mode    = params.merge && params.reads_type != 'paired'
    def transcriptome = bams.findAll { f -> f.name.contains('toTranscriptome') }
    def ignored       = bams.findAll { f -> !(f in transcriptome) && (f.simpleName ==~ /.*_(ecoli|spikein)/) }
    def genome        = bams.findAll { f -> !(f in transcriptome) && !(f in ignored) }
    assert genome : "No genome BAM in ${reads_dir}: found only ${bams.collect { f -> f.name }.join(', ')}"
    def units = [:]
    def tx    = [:]
    if (!merge_mode) {
        assert genome.size() == 1 :
            "Expected one genome BAM in ${reads_dir} (one sample per directory) but found ${genome.size()}: ${genome.collect { f -> f.name }.join(', ')}. Put each sample in its own directory" +
            (params.reads_type == 'paired' ? '' : ', or use --merge to process each as its own library and merge them')
        assert transcriptome.size() <= 1 : "Expected at most one transcriptome BAM in ${reads_dir} but found ${transcriptome.collect { f -> f.name }.join(', ')}"
        units[dir.simpleName] = genome[0]
        if (transcriptome) {
            tx[dir.simpleName] = transcriptome[0]
        }
    } else {
        genome.each { f -> units[library_id(f.simpleName)] = f }
        assert units.size() == genome.size() : "--merge: the BAMs in ${reads_dir} must differ in their library names (before the first '.', without 'Aligned'; found ${genome.collect { f -> library_id(f.simpleName) }})"
        assert !units.containsKey(dir.simpleName) : "--merge: a BAM in ${reads_dir} is named like the directory itself ('${dir.simpleName}'), so its outputs would clash with the merged ones. Rename the file"
        transcriptome.each { f ->
            def lib = library_id(f.simpleName)
            assert units.containsKey(lib) && !tx.containsKey(lib) :
                "--merge: transcriptome BAM ${f.name} in ${reads_dir} does not match exactly one genome BAM (libraries ${units.keySet()})"
            tx[lib] = f
        }
        assert tx.isEmpty() || tx.size() == units.size() :
            "--merge: give a transcriptome BAM for every library in ${reads_dir} or for none (found ${tx.size()} for ${units.size()} libraries)"
    }
    return [type: 'bam', count: genome.size(), genome: units, transcriptome: tx, ignored: ignored]
}

// A BAM's library name (--merge): the file name before its first '.', without
// STAR's 'Aligned' (rep1Aligned.sortedByCoord.out.bam -> rep1)
def library_id(name) {
    def id = (name as String).replaceAll('[._-]?Aligned$', '')
    return id ?: name
}

// Whether --genome_index is an existing STAR genome directory (it is read for
// transcript sequences with BAM input even when no reads are aligned)
def star_genome_dir() {
    def dir = optionalParam(params.genome_index)
    return dir != '' && file(dir).isDirectory() && ['Genome', 'chrNameLength.txt', 'chrStart.txt'].every { f -> file(dir).resolve(f).exists() }
}

// Where salmon's input comes from for one sample (--assay rnaseq), from what its
// reads directory holds (scan_inputs), or null when salmon can't run for it:
//   'reads'  mapping mode with --salmon_index on the trimmed reads (fastq input)
//   'star'   STAR's transcriptome alignments of fastq input aligned here
//   'bam'    BAM input: its own STAR transcriptome BAM(s), without --salmon_index
// star_transcripts / bam_transcripts: whether transcript sequences can be built
// for the two alignment cases (TRANSCRIPT_FASTA).
def salmon_source(info, star_transcripts, bam_transcripts) {
    if (params.assay != 'rnaseq') { return null }
    if (info.type == 'fastq') {
        return salmonIndex() ? 'reads' : (!params.use_hisat2 && star_transcripts) ? 'star' : null
    }
    return (!salmonIndex() && info.transcriptome && bam_transcripts) ? 'bam' : null
}

// Wrap an optional file path param, falling back to a sentinel file the
// downstream process scripts check for by name (e.g. NO_BLACKLIST_FILE).
// Returns a VALUE channel: these files are shared by every sample, and a
// one-item queue channel would let each process run only once (the first
// BAM to arrive would consume the single item and all later BAMs would wait
// forever with no error).
def optional_file_ch(paramValue, sentinel) {
    return paramValue ?
        channel.fromPath(paramValue, type: 'file', checkIfExists: true).first() :
        channel.value(file(sentinel))
}

// Collect the files of a bowtie2 (.bt2/.bt2l) or hisat2 (.ht2/.ht2l) index
// from its basename into a value channel. The files are passed to the
// aligners as `path` inputs, so Nextflow stages them into each task and makes
// them visible inside the container wherever they live on disk.
def index_files_ch(basename, ext) {
    def idx = files("${basename}.*.${ext}*")
    assert idx.size() > 0 : "No ${ext} index files found for basename '${basename}' (expected ${basename}.1.${ext} etc.)"
    return channel.value(idx)
}

// Memory of the SLURM job this process runs inside (null when not in a job).
// SLURM_MEM_PER_NODE is set by --mem, SLURM_MEM_PER_CPU by --mem-per-cpu;
// both are in MB. Mirrors the calculation used by -profile standard in
// nextflow.config.
def slurm_job_memory() {
    def env = System.getenv()
    def cpus = (env.SLURM_CPUS_PER_TASK ?: env.SLURM_CPUS_ON_NODE ?: '1') as long
    if (env.SLURM_MEM_PER_NODE) { return MemoryUnit.of("${env.SLURM_MEM_PER_NODE} MB") }
    if (env.SLURM_MEM_PER_CPU)  { return MemoryUnit.of("${(env.SLURM_MEM_PER_CPU as long) * cpus} MB") }
    return null
}

// Which reference a BAM was aligned to: BOWTIE2 names off-target
// alignments "<sample>_ecoli" / "<sample>_spikein" (simpleName keeps
// everything before the first '.', i.e. before .MAPQ*.NoDups.bam).
def reference_of(bam) {
    if (bam.simpleName.endsWith('_ecoli'))   { return 'ecoli' }
    if (bam.simpleName.endsWith('_spikein')) { return 'spikein' }
    return 'genome'
}

// Whether the container has a gene annotation package (TxDb) for --assembly,
// used by featureCounts and strandedness inference when no --gtf is given
// (same list as annotation_packages() in GENE_ANNOTATION)
def assembly_annotation() {
    return (params.assembly as String) in ['mm9', 'mm10', 'hg19', 'hg38', 'rn6']
}

// Library type salmon reports -> strandedness used by featureCounts and the
// RNA-seq bigwigs (SF = read 1 from the forward strand, SR = reverse, U = unstranded)
def libtype_strand(libtype) {
    def t = libtype as String
    return t.contains('SF') ? 'forward' : t.contains('SR') ? 'reverse' : 'unstranded'
}

// Check the RNA-seq inputs before anything runs (--assay rnaseq). The STAR
// genome directory is checked only when fastq.gz reads are aligned with STAR.
def check_rnaseq_inputs(use_hisat2, has_fastq) {
    // --gtf is optional (without it: genes from the --assembly package), but must exist if given
    def gtf = optionalParam(params.gtf)
    assert !gtf || file(gtf).exists() : "Cannot find --gtf ${gtf}"
    salmonLibType()    // stops on an invalid --salmon_libtype
    def index = salmonIndex()
    if (index) {
        def indexDir = file(index)
        assert indexDir.isDirectory() && indexDir.resolve('versionInfo.json').exists() :
            "--salmon_index ${index} is not a salmon index directory (no versionInfo.json); give the directory made by 'salmon index', or leave --salmon_index out to quantify STAR's alignments"
    }
    if (!use_hisat2 && has_fastq) {
        // STAR (default): --genome_index is used as it is, an existing STAR genome directory
        def starDir = file(params.genome_index as String)
        assert starDir.isDirectory() && starDir.resolve('SA').exists() && starDir.resolve('Genome').exists() :
            "--assay rnaseq aligns with STAR: --genome_index must be an existing STAR genome directory (got ${params.genome_index}); for a HISAT2 index use --use_hisat2"
        assert index || !gtf || starDir.resolve('transcriptInfo.tab').exists() :
            "The STAR genome directory ${params.genome_index} has no annotation (transcriptInfo.tab missing), so STAR can't write the transcriptome alignments salmon needs without --salmon_index; use an index generated with --sjdbGTFfile, or give --salmon_index"
    }
}

// Write <reads dir>/QC/<sample>_commands.txt (next to the other QC files): every
// command the pipeline ran for that sample, in the order the tasks started.
// Reads the run's trace file (one row per task, with its work directory) and
// each task's .command.sh, the exact script Nextflow executed. Called at the
// end of the run, also when it fails, so the file shows how far the sample
// got and the command that failed. On -resume, cached tasks are included with
// their original start times. Tasks are matched to samples by the tag prefix
// "<sample dir name> | ..." used by every process in modules.nf.
def write_command_logs() {
    def traceFile = file("${(params.outdir as String) ?: (params.target as String) ?: '.'}/pipeline_info/nf-trace_${params.run_timestamp}.txt")
    if (!traceFile.exists()) {
        log.warn "Trace file not found (${traceFile}) - per-sample command logs not written"
        return
    }
    def lines = traceFile.readLines()
    def header = lines[0].tokenize('\t')
    def rows = lines.drop(1).findAll { String l -> l.trim() }.collect { String l ->
        def cols = l.split('\t', -1) as List
        def row = [:]
        header.eachWithIndex { String h, int i -> row[h] = (i < cols.size()) ? cols[i] : '' }
        row
    }

    // Written next to the other QC files, in each sample's reads directory.
    def sampleDirs = [file(params.target as String)]
    if (params.control) {
        sampleDirs << file(params.control as String)
    }

    sampleDirs.each { sampleDir ->
        def sampleName = sampleDir.name
        // the sample's own tasks, plus tasks shared by every sample (tag "shared | ...")
        def tasks = rows.findAll { Map r -> (r.tag as String).tokenize('|')[0]?.trim() in [sampleName, 'shared'] }
        // Execution order: start time (sortable text), then task id; tasks that never started go last
        tasks = tasks.sort { Map r ->
            def start = (r.start as String) in ['', '-'] ? '9999' : (r.start as String)
            "${start} ${(r.task_id as String).padLeft(8, '0')}"
        }
        def out = new StringBuilder()
        out << "# Commands run by ${workflow.manifest.name} ${workflow.manifest.version} for sample: ${sampleName}\n"
        out << "# Run:       ${workflow.runName} (session ${workflow.sessionId})\n"
        out << "# Launched:  ${workflow.commandLine}\n"
        out << "# Nextflow:  ${nextflow.version}   Profile: ${workflow.profile}\n"
        if (workflow.containerEngine) {
            out << "# Container: ${workflow.containerEngine} ${workflow.container}\n"
        }
        out << "# Finished:  ${workflow.complete}   Status: ${workflow.success ? 'success' : 'FAILED'}\n"
        out << "# Each block below is one task, in the order it started. CACHED = reused from an\n"
        out << "# earlier run (-resume). File names are relative to that task's work directory.\n"
        tasks.eachWithIndex { Map r, int i ->
            def script = file("${r.workdir}/.command.sh")
            def body = script.exists() ?
                script.readLines().findAll { String l -> !l.startsWith('#!') }.join('\n').trim() :
                '(script not found - work directory removed?)'
            out << "\n# " + ('-' * 76) + "\n"
            out << "# [${i + 1}] ${r.name}   status=${r.status} exit=${r.exit} attempt=${r.attempt}\n"
            out << "# started ${r.start}   work dir: ${r.workdir}\n"
            out << "# " + ('-' * 76) + "\n"
            out << body << "\n"
        }
        def qcDir = sampleDir.resolve('QC')
        qcDir.mkdirs()
        def dest = qcDir.resolve("${sampleName}_commands.txt")
        dest.text = out.toString()
        log.info "Commands for ${sampleName} (${tasks.size()} tasks) written to ${dest}"
    }
}

workflow {

    display_start()

    def rnaseq      = params.assay == 'rnaseq'
    def has_gtf     = optionalParam(params.gtf) != ''
    // gene annotation for featureCounts (and salmon's tx2gene): the GTF, else the --assembly TxDb package
    def has_annotation = has_gtf || assembly_annotation()
    if (!rnaseq) {
        def rna_only = [
            '--use_hisat2': params.use_hisat2, '--salmon_index': salmonIndex(), '--salmon_libtype': optionalParam(params.salmon_libtype),
            '--gtf': optionalParam(params.gtf), '--genome_fasta': optionalParam(params.genome_fasta)
        ].findAll { _opt, value -> value }.keySet()
        if (rna_only) {
            log.warn "${rna_only.join(', ')} only appl${rna_only.size() == 1 ? 'ies' : 'y'} to --assay rnaseq and ${rna_only.size() == 1 ? 'is' : 'are'} ignored for --assay ${params.assay}"
        }
    }

    assert params.target : "params.target is required (directory of target fastq.gz reads, or of BAM files already aligned)"
    if (params.genome_fasta) {
        // any FASTA name: .fa, .fasta, .fna, optionally .gz
        assert file(params.genome_fasta as String).exists() : "Cannot find --genome_fasta ${params.genome_fasta}"
    }

    // Samples are identified by their reads directory, which travels
    // unchanged as the first element of every tuple. Branching compares that
    // directory name exactly, so it works whatever the directory is called
    // (dots, or a control name that contains the target name).
    def merge_mode = params.merge && params.reads_type != 'paired'
    if (params.merge && !merge_mode) {
        log.warn "--merge only applies to single-end reads (--reads_type single) and is ignored for paired-end data"
    }

    def targetName  = file(params.target).name
    def controlName = params.control ? file(params.control).name : null
    if (controlName) {
        assert targetName != controlName : "Target and control directories must have different names (both are '${targetName}')"
        // Output files are named with the directory name up to its first dot,
        // so those prefixes must differ too or the two samples' files collide.
        assert file(params.target).simpleName != file(params.control).simpleName :
            "Target '${targetName}' and control '${controlName}' share the prefix '${file(params.target).simpleName}' (text before the first '.'), so their output files would collide. Rename one directory"
    }

    // ---------------------------------------------------------------------------
    // Inputs: each reads directory holds fastq.gz reads or BAM files, as its
    // files show (checked on its own, so a target and a control may differ).
    // BAMs are used as the initial alignments; everything after alignment is
    // the same as for fastq input.
    // ---------------------------------------------------------------------------
    def sample_dirs = params.control ? [params.target as String, params.control as String] : [params.target as String]
    def inputs      = sample_dirs.collectEntries { String d -> [(file(d).name): scan_inputs(d)] }
    def has_fastq   = inputs.values().any { Map info -> info.type == 'fastq' }
    def has_bam     = inputs.values().any { Map info -> info.type == 'bam' }
    assert !has_fastq || params.genome_index :
        "params.genome_index is required to align fastq.gz reads (bowtie2 index basename; for --assay rnaseq the STAR genome directory, or the HISAT2 index basename with --use_hisat2)"
    def run_star   = rnaseq && !params.use_hisat2 && has_fastq
    def run_hisat2 = rnaseq && params.use_hisat2 && has_fastq
    if (rnaseq) {
        check_rnaseq_inputs(params.use_hisat2, has_fastq)
    }

    // salmon, per sample: transcripts for STAR's alignments come from --gtf or the
    // annotated STAR index; for input transcriptome BAMs also from --gtf with
    // --genome_fasta (no STAR index needed)
    def star_transcripts = has_gtf || starIndexAnnotated()
    def bam_transcripts  = starIndexAnnotated() || (has_gtf && (optionalParam(params.genome_fasta) != '' || star_genome_dir()))
    def salmon_by_sample = inputs.collectEntries { String n, Map info -> [(n): salmon_source(info, star_transcripts, bam_transcripts)] }
    def salmon_samples   = inputs.keySet().findAll { String n -> salmon_by_sample[n] }
    def run_salmon       = !salmon_samples.isEmpty()

    // ---------------------------------------------------------------------------
    // What will run, as the settings and inputs decide
    // ---------------------------------------------------------------------------
    inputs.each { String n, Map info ->
        if (info.type == 'fastq') {
            log.info "Input ${n}: fastq.gz reads (${info.count} file${info.count == 1 ? '' : 's'}) - trimmed and aligned here" +
                (info.ignored ? "; ${info.ignored.collect { f -> f.name }.join(', ')} not used (the run starts from the reads)" : '')
        } else {
            log.info "Input ${n}: BAM (alignment already done) - ${info.genome.collect { String unit, f -> "${f.name} -> ${unit}.bam" }.join(', ')} " +
                "(coordinate-sorted first if needed); trimming, FastQC of raw reads and alignment skipped"
            if (info.ignored) {
                log.warn "${n}: ${info.ignored.collect { f -> f.name }.join(', ')} not used - there is no E. coli / spike-in normalization for BAM input"
            }
            if (!rnaseq && (params.ecoli_index || (params.spikein && params.spikein_index))) {
                log.warn "${n}: BAM input - no E. coli / spike-in alignment or scaling; its bigwigs are normalized with --normalize_by ${params.normalize_by} only"
            }
            if (!rnaseq && info.transcriptome) {
                log.warn "${n}: transcriptome BAMs are only used for --assay rnaseq (salmon) and are ignored"
            }
        }
    }
    if (rnaseq) {
        // Gene annotation: featureCounts' genes, salmon's transcript -> gene table
        // (tximport), and strandedness inferred from the alignments when salmon
        // doesn't run
        if (has_gtf) {
            log.info "RNA-seq annotation: --gtf ${optionalParam(params.gtf)} - featureCounts counts its '${params.featurecounts_feature}' features by gene, and salmon's transcripts are grouped by its genes; gene symbols from the ${params.assembly} annotation packages (else the GTF's gene_id)"
        } else if (has_annotation) {
            log.warn "RNA-seq annotation: no --gtf, so genes come from the ${params.assembly} Bioconductor TxDb package (UCSC exons, gene symbols from org.db; chromosome names matched to the alignments) - for featureCounts and for salmon's gene-level counts. Give --gtf to use your own annotation"
        } else {
            log.warn "RNA-seq annotation: none - no --gtf, and no TxDb package for --assembly ${params.assembly} (available: mm9, mm10, hg19, hg38, rn6). featureCounts SKIPPED (no featureCounts gene counts)" +
                (run_salmon ? "; salmon still runs, and its gene-level table names transcripts from the annotation packages where it can, otherwise by their own ID" : '') +
                ". Give --gtf for gene counts. Alignments, QC and bigwigs are still made"
        }
        // salmon and strandedness, per sample
        def transcripts_from = has_gtf ? '--gtf' : 'the STAR index'
        inputs.each { String n, Map info ->
            def source = salmon_by_sample[n]
            def salmon_text =
                source == 'reads' ? 'mapping mode on the trimmed reads (--salmon_index)' :
                source == 'star'  ? "alignment mode on STAR's transcriptome alignments (transcripts from ${transcripts_from})" :
                source == 'bam'   ? "alignment mode on ${info.transcriptome.values().collect { f -> f.name }.join(', ')} (transcripts from ${transcripts_from})" :
                info.type == 'fastq' && params.use_hisat2 ? 'SKIPPED - HISAT2 aligns to the genome only; give --salmon_index for transcript counts' :
                info.type == 'fastq' ? 'SKIPPED - the STAR index has no annotation and there is no --gtf; give --gtf or --salmon_index for transcript counts' :
                salmonIndex() ? 'SKIPPED - BAM input has no reads for --salmon_index to map' + (info.transcriptome ? ' (transcriptome BAMs are used without --salmon_index)' : '') :
                info.transcriptome ? 'SKIPPED - no transcript sequences for the transcriptome BAM: give --gtf with --genome_fasta, or --genome_index (STAR genome directory made with its annotation)' :
                'SKIPPED - BAM input without a STAR transcriptome BAM (*Aligned.toTranscriptome.out.bam) next to the genome BAM'
            def strand_text =
                source ? (salmonLibType() == 'A' ? 'detected by salmon' : "--salmon_libtype ${salmonLibType()}, checked by salmon") :
                salmonLibType() != 'A' ? "--salmon_libtype ${salmonLibType()}" :
                has_annotation ? "inferred from the alignments (QC/<name>_strandedness.txt)" :
                'UNKNOWN - treated as unstranded, so only all-reads bigwigs are made; give --salmon_libtype (e.g. ISR) for strand bigwigs'
            def line = "RNA-seq ${n}: salmon ${salmon_text}. Strandedness (featureCounts -s, strand bigwigs): ${strand_text}"
            if (source) { log.info line } else { log.warn line }
        }
    }

    // Running locally (-profile standard) inside a SLURM job: every task
    // shares that job's memory, which the local executor cannot enforce per
    // task. Stop now with a clear message rather than have the aligner killed
    // (exit 137) part-way through.
    def jobMem = slurm_job_memory()
    if (jobMem && !workflow.profile.tokenize(',').contains('slurm')) {
        def minMem = params.min_memory as MemoryUnit
        assert jobMem >= minMem :
            "This SLURM job has ${jobMem} of memory, but running the pipeline inside one job needs at least ${minMem} (the mm10 bowtie2 index alone needs ~4 GB). Request more, e.g. --mem-per-cpu=2G or --mem=64G, or lower --min_memory"
        if (run_star && jobMem < MemoryUnit.of('40 GB')) {
            log.warn "This SLURM job has ${jobMem} of memory; STAR holds the whole genome index in memory (~30 GB for human/mouse) and is requested 40 GB. Request --mem=64G or more if STAR is killed for memory"
        }
        if (rnaseq && salmonIndex() && has_fastq && jobMem < MemoryUnit.of('24 GB')) {
            log.warn "This SLURM job has ${jobMem} of memory; salmon holds its index in memory (up to ~20 GB for a decoy-aware human/mouse index) and is requested 24 GB. Request more if salmon is killed for memory"
        }
        log.info "Running inside SLURM job ${System.getenv('SLURM_JOB_ID')}: ${jobMem} memory available"
    }

    // --merge: number of libraries per sample (fastq.gz files, or BAMs), so
    // each per-sample merge starts as soon as its last library is ready
    def fileCounts = !merge_mode ? [:] : inputs.collectEntries { String n, Map info -> [(n): info.count] }

    // fastq.gz directories: (sample dir, reads)
    target_reads  = inputs[targetName].type == 'fastq' ? get_reads_ch( params.target ) : channel.empty()
    control_reads = (controlName && inputs[controlName].type == 'fastq') ? get_reads_ch( params.control ) : channel.empty()
    raw_reads     = target_reads.concat( control_reads )

    // BAM directories: (sample dir, unit, kind, BAM) for each genome BAM and, where
    // salmon uses them, each transcriptome BAM
    def bam_list = []
    sample_dirs.each { String d ->
        def n = file(d).name
        inputs[n].genome.each { String unit, f -> bam_list << tuple(file(d), unit, 'genome', f) }
        if (salmon_by_sample[n] == 'bam') {
            inputs[n].transcriptome.each { String unit, f -> bam_list << tuple(file(d), unit, 'transcriptome', f) }
        }
    }
    input_bams = channel.fromList( bam_list )

    // One MD5SUMCHECK task per individual fastq.gz file and input BAM
    raw_reads
        .flatMap { sample, reads -> (reads instanceof List ? reads : [reads]).collect { r -> tuple(sample, r) } }
        .mix( input_bams.map { sample, _unit, _kind, bam -> tuple(sample, bam) } )
        .set { individual_reads }
    MD5SUMCHECK( individual_reads )

    blacklist_regions = optional_file_ch( params.blacklist,      'NO_BLACKLIST_FILE' )
    multiqc_config     = optional_file_ch( params.multiqc_config, 'NO_MULTIQC_CONFIG_FILE' )

    def hg38_egs = [50: '2701495761', 75: '2747877777', 100: '2805636331', 150: '2862010578', 200: '2887553303']
    def mm10_egs = [50: '2308125349', 75: '2407883318', 100: '2467481108', 150: '2494787188', 200: '2520869189']
    def rn6_egs  = [50: '2375372135', 75: '2440746491', 100: '2480029900', 150: '2477334634', 200: '2478552171']
    def egs_by_assembly = [mm10: mm10_egs, hg38: hg38_egs, rn6: rn6_egs]
    assert egs_by_assembly.containsKey(params.assembly) : "Assembly '${params.assembly}' not available to estimate effective_genome_size (choose from: ${egs_by_assembly.keySet()})"
    assert egs_by_assembly[params.assembly].containsKey(params.length as int) : "No effective_genome_size entry for read length ${params.length} (choose from: ${egs_by_assembly[params.assembly].keySet()})"
    effective_genome_size = channel.value( egs_by_assembly[params.assembly][params.length as int] )

    // fastq.gz input only: FASTQC on original reads, and trimming if facility provided as raw
    if (has_fastq) {
        FASTQC_RAW( raw_reads )
    }
    if (has_fastq && !params.pretrimmed) {
        CUTADAPT( raw_reads )
        FASTQC_TRIMMED( CUTADAPT.out.trimmed_reads )
        reads = CUTADAPT.out.trimmed_reads
    } else {
        reads = raw_reads
    }

    // BAM input: coordinate-sorted if needed and named like the aligners' BAMs
    // (genome: (sample dir, BAM); transcriptome: (sample dir, unit, BAM) for salmon)
    prepared_bams       = channel.empty()
    input_transcriptome = channel.empty()
    if (has_bam) {
        PREPARE_INPUT_BAM( input_bams )
        PREPARE_INPUT_BAM.out.bam
            .branch { _sample, _unit, kind, _bam ->
                transcriptome: kind == 'transcriptome'
                genome:        true
            }.set { prepared }
        prepared_bams       = prepared.genome.map { sample, _unit, _kind, bam -> tuple(sample, bam) }
        input_transcriptome = prepared.transcriptome.map { sample, unit, _kind, bam -> tuple(sample, unit, bam) }
    }

    // Initial alignments: the prepared input BAMs, plus the alignments of fastq.gz input
    initial_bams = prepared_bams
    if (run_star) {

        // RNA-seq default: STAR, --genome_index is the existing STAR genome directory
        star_genome = channel.value( file(params.genome_index as String, checkIfExists: true) )
        ALIGN_RNA_STAR( reads, star_genome )
        initial_bams = initial_bams.mix( ALIGN_RNA_STAR.out.mapped_reads )

    } else if (run_hisat2) {

        ALIGN_RNA_HISAT2( reads, index_files_ch( params.genome_index, 'ht2' ), file(params.genome_index).name )
        initial_bams = initial_bams.mix( ALIGN_RNA_HISAT2.out.mapped_reads )

    } else if (!rnaseq && has_fastq) {

        // E. coli / spike-in alignments are made from fastq.gz input only
        ALIGN_MAIN( reads, index_files_ch( params.genome_index, 'bt2' ), file(params.genome_index).name, channel.value('target') )
        initial_bams = initial_bams.mix( ALIGN_MAIN.out.mapped_reads )

        if (params.ecoli_index) {
            ALIGN_ECOLI( reads, index_files_ch(params.ecoli_index, 'bt2'), file(params.ecoli_index).name, channel.value('ecoli') )
            initial_bams = initial_bams.mix( ALIGN_ECOLI.out.mapped_reads )
        }
        if (params.spikein && params.spikein_index) {
            ALIGN_SPIKEIN( reads, index_files_ch(params.spikein_index, 'bt2'), file(params.spikein_index).name, channel.value('spikein') )
            initial_bams = initial_bams.mix( ALIGN_SPIKEIN.out.mapped_reads )
        }
    }

    // Alignments arrive coordinate-sorted from the aligners and PREPARE_INPUT_BAM.
    // Pre-filter QC (flagstat + duplication rate) runs alongside the filtering steps.
    PREFILTER_QC( initial_bams )

    // Filter out poor alignments (indexed in the same step)
    QFILTER_BAM( initial_bams )

    // Remove duplicates (indexed in the same step)
    DEDUPLICATE_BAM( QFILTER_BAM.out.bam_qfiltered )

    // Final alignments: both the MAPQ-filtered and the de-duplicated BAM are kept
    indexed_bams = QFILTER_BAM.out.bam_qfiltered.mix( DEDUPLICATE_BAM.out.bam_deduplicated )

    // --merge (single-end): up to here each fastq.gz (or input BAM) was processed
    // as its own library. Merge each sample's per-library BAMs - separately for
    // each reference (genome / ecoli / spikein) and for the MAPQ-filtered and
    // de-duplicated versions - into the sample's BAM, named as without --merge.
    // Everything below runs on the merged BAMs; the per-library BAMs also get
    // their own bigwigs.
    if (merge_mode) {
        indexed_bams
            .map { sample, bam, bai ->
                def ref = reference_of(bam)
                def mergedName = sample.simpleName + (ref == 'genome' ? '' : "_${ref}") + bam.name.substring(bam.name.indexOf('.'))
                tuple(groupKey("${sample.name}/${mergedName}", fileCounts[sample.name] as int), sample, mergedName, bam, bai)
            }
            .groupTuple()
            .map { _key, samples, names, bams, bais -> tuple(samples[0], names[0], bams, bais) }
            .set { bams_to_merge }
        MERGE_BAMS( bams_to_merge )
        final_bams     = MERGE_BAMS.out.bam_merged
        replicate_bams = indexed_bams
    } else {
        final_bams     = indexed_bams
        replicate_bams = channel.empty()
    }

    if (rnaseq) {

        final_bams
            .branch { sample, bam, _bai ->
                def isDedup = bam.name.contains('.NoDups.')
                target:  sample.name == targetName  && !isDedup
                control: controlName && sample.name == controlName && !isDedup
            }.set { bams }

        // per-file BAMs with --merge (MAPQ-filtered, not de-duplicated)
        replicate_bams
            .filter { _sample, bam, _bai -> reference_of(bam) == 'genome' && !bam.name.contains('.NoDups.') }
            .set { rep_bams }
        def sample_bams = params.control ? bams.target.concat(bams.control) : bams.target
        // GTF, or a placeholder: then the annotation comes from the --assembly package
        gtf_file = has_gtf ? channel.value( file(optionalParam(params.gtf), checkIfExists: true) ) : channel.value( file('NO_GTF_FILE') )

        // Gene annotation from the GTF (or, without one, the --assembly TxDb
        // package) + the annotation packages' gene symbols: featureCounts' genes
        // (by symbol) and tximport's transcript -> gene table
        if (has_annotation || run_salmon) {
            GENE_ANNOTATION( gtf_file )
        }

        salmon_counts = channel.empty()
        salmon_strand = channel.empty()
        if (run_salmon) {
            // salmon (transcripts), one quantification per sample, plus one per file with --merge
            if (salmonIndex()) {
                // --salmon_index: salmon maps the same (trimmed) reads itself, as (sample, name, reads)
                salmon_inputs = reads.map { sample, r -> tuple(sample, unitName(sample, r), r) }
                salmon_ref    = channel.value( file(salmonIndex(), checkIfExists: true) )
            } else {
                // Transcriptome alignments, as (sample, name, BAM): STAR's (fastq
                // input) and the input directories' own, against transcript
                // sequences from the genome (read from the STAR index, or
                // --genome_fasta) + the transcripts' exons (--gtf, or without it
                // the STAR index's own), checked against the STAR index when there is one
                salmon_inputs = (run_star ? ALIGN_RNA_STAR.out.transcriptome_bam : channel.empty())
                    .mix( input_transcriptome )
                transcript_star = star_genome_dir() ?
                    channel.value( file(params.genome_index as String, checkIfExists: true) ) :
                    channel.value( file('NO_STAR_INDEX') )
                TRANSCRIPT_FASTA( gtf_file, optional_file_ch( params.genome_fasta, 'NO_GENOME_FASTA' ), transcript_star )
                salmon_ref    = TRANSCRIPT_FASTA.out.fasta
            }
            if (merge_mode) {
                // --merge: each file is quantified on its own, and each sample
                // from all of its files together
                salmon_inputs
                    .map { sample, _name, files_in -> tuple(groupKey(sample.name, fileCounts[sample.name] as int), sample, files_in) }
                    .groupTuple()
                    .map { _key, samples, groups ->
                        // one flat list of the sample's files (a pair or a list counts as several)
                        def sample_files = []
                        groups.each { g ->
                            def items = (g instanceof List) ? g : [g]
                            sample_files.addAll(items)
                        }
                        tuple(samples[0], samples[0].simpleName, sample_files)
                    }
                    .set { salmon_inputs_merged }
                salmon_inputs = salmon_inputs.mix( salmon_inputs_merged )
            }
            SALMON_QUANT( salmon_inputs, salmon_ref )
            TXIMPORT( SALMON_QUANT.out.quant, GENE_ANNOTATION.out.tx2gene, GENE_ANNOTATION.out.lookup )
            salmon_counts = TXIMPORT.out.counts

            // Each sample's library type, from its sample-level salmon run (also the
            // run on all files together with --merge): sets featureCounts -s and the
            // strand bigwigs for that sample's BAMs, as (sample name, strandedness)
            salmon_strand = SALMON_QUANT.out.libtype
                .filter { sample, name, _libtype -> name == sample.simpleName }
                .map { sample, _name, libtype ->
                    def strand = libtype_strand(libtype)
                    log.info "salmon: ${sample.name} library type ${libtype} -> ${strand} (featureCounts and bigwigs)"
                    tuple(sample.name, strand)
                }
        }

        // Samples without salmon: strandedness from --salmon_libtype, else
        // inferred from the alignments, else (no annotation) unstranded
        other_strand = channel.empty()
        if (salmon_samples.size() < inputs.size()) {
            def no_salmon_bams = sample_bams.filter { sample, _bam, _bai -> !(sample.name in salmon_samples) }
            if (salmonLibType() != 'A') {
                // library type given: --salmon_libtype for every such sample
                def given_strand = libtype_strand(salmonLibType())
                other_strand = no_salmon_bams.map { sample, _bam, _bai ->
                    log.info "${sample.name}: library type ${salmonLibType()} (--salmon_libtype) -> ${given_strand} (featureCounts and bigwigs)"
                    tuple(sample.name, given_strand)
                }
            } else if (has_annotation) {
                // strandedness inferred from each sample's alignments
                INFER_STRANDEDNESS( no_salmon_bams, GENE_ANNOTATION.out.saf )
                other_strand = INFER_STRANDEDNESS.out.strand.map { sample, strand ->
                    log.info "${sample.name}: strandedness inferred from the alignments -> ${strand} (featureCounts and bigwigs)"
                    tuple(sample.name, strand)
                }
            } else {
                // no salmon, no gene annotation, no --salmon_libtype: strandedness
                // can't be determined, so all-reads bigwigs only
                other_strand = no_salmon_bams.map { sample, _bam, _bai -> tuple(sample.name, 'unstranded') }
            }
        }
        sample_strand = salmon_strand.mix( other_strand )

        sample_bams
            .mix( rep_bams )
            .map { sample, bam, bai -> tuple(sample.name, sample, bam, bai) }
            .combine( sample_strand, by: 0 )
            .map { _name, sample, bam, bai, strand -> tuple(sample, bam, bai, strand) }
            .set { bams_with_strand }

        // Bigwigs: all reads, plus forward / reverse gene-strand tracks for stranded libraries
        RNA_BIGWIG( bams_with_strand, blacklist_regions, effective_genome_size )

        // featureCounts (genes): every run with a gene annotation (--gtf or the --assembly package)
        if (has_annotation) {
            FEATURECOUNTS( bams_with_strand, GENE_ANNOTATION.out.saf )
            gene_counts = FEATURECOUNTS.out.counts
        } else {
            gene_counts = channel.empty()
        }

        // MultiQC reads each sample's reads directory, so it starts once all
        // counting has finished and the featureCounts / salmon results are included
        def counts_done = gene_counts.mix( salmon_counts ).collect().map { _all -> true }.ifEmpty(true)
        sample_bams
            .combine( counts_done )
            .map { sample, bam, bai, _done -> tuple(sample, bam, bai) }
            .set { multiqc_bams }
        MULTIQC( multiqc_bams, multiqc_config )

    } else {

        final_bams
            .branch { sample, bam, _bai ->
                def isDedup   = bam.name.contains('.NoDups.')
                def isTarget  = sample.name == targetName
                def isControl = controlName && sample.name == controlName
                def ref       = reference_of(bam)
                target:          isTarget  && ref == 'genome'  && isDedup
                target_ecoli:    isTarget  && ref == 'ecoli'   && isDedup
                target_spikein:  isTarget  && ref == 'spikein' && isDedup
                control:         isControl && ref == 'genome'  && isDedup
                control_ecoli:   isControl && ref == 'ecoli'   && isDedup
                control_spikein: isControl && ref == 'spikein' && isDedup
            }.set { bams }

        if (params.ecoli_index) {
            ECOLI_SCALE_FACTOR_TARGET( bams.target, bams.target_ecoli )
            if (params.control) {
                ECOLI_SCALE_FACTOR_CONTROL( bams.control, bams.control_ecoli )
            }
        }

        // Bigwigs: unscaled and ecoli-normalized
        BIGWIGS_NO_SCALE_FACTOR_TARGET( bams.target, blacklist_regions, effective_genome_size, channel.value(tuple('None', 1)), channel.value('na') )
        if (merge_mode) {
            // per-file bigwigs (unscaled, from each file's de-duplicated BAM)
            BIGWIGS_REPLICATES(
                replicate_bams.filter { _sample, bam, _bai -> reference_of(bam) == 'genome' && bam.name.contains('.NoDups.') },
                blacklist_regions, effective_genome_size, channel.value(tuple('None', 1)), channel.value('na') )
        }
        if (params.ecoli_index) {
            BIGWIGS_ECOLI_SCALE_FACTOR_TARGET( bams.target, blacklist_regions, effective_genome_size, ECOLI_SCALE_FACTOR_TARGET.out.scale_factor, channel.value('na') )
        }
        if (params.control) {
            BIGWIGS_NO_SCALE_FACTOR_CONTROL( bams.control, blacklist_regions, effective_genome_size, channel.value(tuple('None', 1)), channel.value('na') )
            if (params.ecoli_index) {
                BIGWIGS_ECOLI_SCALE_FACTOR_CONTROL( bams.control, blacklist_regions, effective_genome_size, ECOLI_SCALE_FACTOR_CONTROL.out.scale_factor, channel.value('na') )
            }
            BIGWIG_BAMCOMPARE( bams.target, bams.control, blacklist_regions, effective_genome_size )
        }

        // Bigwigs: spike-in normalized
        if (params.spikein && params.spikein_index) {
            SPIKEIN_SCALE_FACTOR_TARGET( bams.target, bams.target_spikein )
            BIGWIGS_SPIKEIN_SCALE_FACTOR_TARGET( bams.target, blacklist_regions, effective_genome_size, SPIKEIN_SCALE_FACTOR_TARGET.out.scale_factor, channel.value('na') )
            if (params.control) {
                SPIKEIN_SCALE_FACTOR_CONTROL( bams.control, bams.control_spikein )
                BIGWIGS_SPIKEIN_SCALE_FACTOR_CONTROL( bams.control, blacklist_regions, effective_genome_size, SPIKEIN_SCALE_FACTOR_CONTROL.out.scale_factor, channel.value('na') )
            }
        }

        // Peak calling
        def targetControlBams = params.control ? bams.target.concat(bams.control) : bams.target

        BEDGRAPH_COVERAGE( targetControlBams, blacklist_regions, effective_genome_size )
        BEDGRAPH_COVERAGE.out.bedgraph
            .branch { sample, _bedgraph ->
                target:  sample.name == targetName
                control: controlName && sample.name == controlName
            }.set { bedgraphs }

        MACS_PEAKS( targetControlBams, effective_genome_size )
        SEACR_PEAKS( params.control ? bedgraphs.target.concat(bedgraphs.control) : bedgraphs.target )
        GOPEAKS_PEAKS( targetControlBams )

        // Genrich needs BAMs sorted by read name: sort each BAM once and share
        // it between the per-sample and target-vs-control calls
        NAME_SORT_BAM( targetControlBams )
        NAME_SORT_BAM.out.bam_namesorted
            .branch { sample, _bam ->
                target:  sample.name == targetName
                control: controlName && sample.name == controlName
            }.set { namesorted_bams }
        GENRICH_PEAKS( NAME_SORT_BAM.out.bam_namesorted, blacklist_regions )

        if (params.control) {
            MACS_PEAKS_WITH_CONTROL( bams.target, bams.control, effective_genome_size )
            SEACR_PEAKS_WITH_CONTROL( bedgraphs.target, bedgraphs.control )
            GOPEAKS_PEAKS_WITH_CONTROL( bams.target, bams.control )
            GENRICH_PEAKS_WITH_CONTROL( namesorted_bams.target, namesorted_bams.control, blacklist_regions )
        }

        // FRiP: gather every peak file each sample produced (peak callers that
        // failed and were skipped simply contribute nothing) and score them all
        // against that sample's final BAM in one task per sample
        peak_files = MACS_PEAKS.out.macs_narrowpeak
            .mix( MACS_PEAKS.out.macs_broadpeak, MACS_PEAKS.out.macs_gappedpeak,
                  SEACR_PEAKS.out.seacr_peaks, GOPEAKS_PEAKS.out.gopeaks_peaks,
                  GENRICH_PEAKS.out.genrich_peaks )
        if (params.control) {
            peak_files = peak_files.mix(
                MACS_PEAKS_WITH_CONTROL.out.macs_narrowpeak, MACS_PEAKS_WITH_CONTROL.out.macs_broadpeak,
                MACS_PEAKS_WITH_CONTROL.out.macs_gappedpeak, SEACR_PEAKS_WITH_CONTROL.out.seacr_peaks,
                GOPEAKS_PEAKS_WITH_CONTROL.out.gopeaks_peaks, GENRICH_PEAKS_WITH_CONTROL.out.genrich_peaks )
        }
        targetControlBams
            .map { sample, bam, bai -> tuple(sample.name, sample, bam, bai) }
            .join( peak_files.groupTuple() )
            .map { _name, sample, bam, bai, peaks -> tuple(sample, bam, bai, peaks) }
            .set { frip_input }
        FRIP( frip_input )

        MULTIQC( targetControlBams, multiqc_config )
    }

    // Assignment form inside the entry workflow: accepted by both the
    // classic parser and the strict syntax parser (Nextflow 25.10+ default),
    // unlike a top-level `workflow.onComplete { }` block.
    workflow.onComplete = {
        try {
            write_command_logs()
        } catch (Exception e) {
            log.warn "Could not write per-sample command logs: ${e.message}"
        }
        log.info "Pipeline ${workflow.success ? 'completed successfully' : 'failed'} at ${workflow.complete} (duration: ${workflow.duration})"
    }
}

