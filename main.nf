#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { VALIDATE_SAMPLESHEET    } from './modules/validate_samplesheet'
include { FASTQC as FASTQC_RAW    } from './modules/fastqc'
include { FASTP                   } from './modules/fastp'
include { FASTQC as FASTQC_TRIMMED} from './modules/fastqc'
include { HISAT2_INDEX            } from './modules/hisat2_index'
include { EXTRACT_SPLICE_SITES    } from './modules/hisat2_index'
include { EXTRACT_GENE_ANNOTATION } from './modules/extract_gene_map'
include { HISAT2_ALIGN            } from './modules/hisat2_align'
include { FEATURECOUNTS           } from './modules/featurecounts'
include { BUILD_COUNT_MATRIX      } from './modules/build_count_matrix'
include { MULTIQC                 } from './modules/multiqc'
include { DESEQ2_DE               } from './modules/deseq2'
include { GSEA_GMT                } from './modules/gsea'
include { GSEA_MSIGDB             } from './modules/gsea'
include { FINAL_REPORT            } from './modules/report'

workflow {
    // Validate required reference inputs
    if (!params.gtf) {
        error "Parameter '--gtf' is required (Ensembl GTF annotation file)."
    }
    if (!params.hisat2_index && !params.fasta) {
        error "Provide either '--hisat2_index' (directory of *.ht2 files) or '--fasta' to build the index."
    }

    ch_samplesheet_raw = Channel.fromPath(params.samplesheet, checkIfExists: true)
    ch_gtf             = Channel.value(file(params.gtf, checkIfExists: true))
    ch_python_pkg      = Channel.value(file("${projectDir}/src/rnaseq_pipeline", checkIfExists: true))

    // 1. Validate samplesheet schema and biological replicate structure
    VALIDATE_SAMPLESHEET(
        ch_samplesheet_raw,
        file("${projectDir}/scripts/validate_samplesheet.py", checkIfExists: true),
        ch_python_pkg
    )

    ch_reads = VALIDATE_SAMPLESHEET.out.samplesheet
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                id           : row.sample_id,
                sra_accession: row.sra_accession,
                cell_line    : row.cell_line,
                condition    : row.condition,
                strandedness : row.strandedness,
                single_end   : !row.fastq_2
            ]
            def reads = meta.single_end
                ? [ file(row.fastq_1, checkIfExists: true) ]
                : [ file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true) ]
            tuple(meta, reads)
        }

    // 2. Raw read quality control
    FASTQC_RAW(ch_reads, 'raw')

    // 3. Adapter and quality trimming
    FASTP(ch_reads)

    // 4. Post-trimming quality control
    FASTQC_TRIMMED(FASTP.out.reads, 'trimmed')

    // 5. Reference index and annotation preparation
    if (params.hisat2_index) {
        ch_hisat2_index = Channel.value(file(params.hisat2_index, checkIfExists: true))
    } else {
        ch_fasta = Channel.value(file(params.fasta, checkIfExists: true))
        HISAT2_INDEX(ch_fasta)
        ch_hisat2_index = HISAT2_INDEX.out.index_dir
    }

    EXTRACT_SPLICE_SITES(ch_gtf)
    EXTRACT_GENE_ANNOTATION(
        ch_gtf,
        file("${projectDir}/scripts/extract_gene_map.py", checkIfExists: true),
        ch_python_pkg
    )

    // 6. Splice-aware alignment
    HISAT2_ALIGN(
        FASTP.out.reads,
        ch_hisat2_index,
        params.hisat2_index_prefix,
        EXTRACT_SPLICE_SITES.out.splicesites
    )

    // 7. Gene-level raw count quantification
    FEATURECOUNTS(HISAT2_ALIGN.out.bam, ch_gtf)

    // 8. Assemble raw gene count matrix ordered to sample metadata
    BUILD_COUNT_MATRIX(
        FEATURECOUNTS.out.counts.collect(),
        VALIDATE_SAMPLESHEET.out.metadata,
        file("${projectDir}/scripts/build_count_matrix.py", checkIfExists: true),
        ch_python_pkg
    )

    // 9. Aggregate upstream QC reports with MultiQC
    ch_multiqc_files = Channel.empty()
        .mix(FASTQC_RAW.out.zip.collect())
        .mix(FASTP.out.json.collect())
        .mix(FASTQC_TRIMMED.out.zip.collect())
        .mix(HISAT2_ALIGN.out.log.collect())
        .mix(FEATURECOUNTS.out.summary.collect())
        .collect()

    MULTIQC(ch_multiqc_files)

    // 10. Differential expression analysis and sample-level QC
    DESEQ2_DE(
        BUILD_COUNT_MATRIX.out.counts,
        BUILD_COUNT_MATRIX.out.metadata,
        EXTRACT_GENE_ANNOTATION.out.annotation,
        file("${projectDir}/scripts/run_deseq2.R", checkIfExists: true)
    )

    // 11. Gene set enrichment analysis on full Wald-ranked gene list
    ch_gsea_script = file("${projectDir}/scripts/run_gsea.R", checkIfExists: true)
    if (params.gmt_file) {
        ch_gmt = Channel.value(file(params.gmt_file, checkIfExists: true))
        GSEA_GMT(
            DESEQ2_DE.out.results,
            ch_gmt,
            ch_gsea_script
        )
        ch_gsea_results = GSEA_GMT.out.results
        ch_gsea_summary = GSEA_GMT.out.summary_json
    } else {
        GSEA_MSIGDB(
            DESEQ2_DE.out.results,
            ch_gsea_script
        )
        ch_gsea_results = GSEA_MSIGDB.out.results
        ch_gsea_summary = GSEA_MSIGDB.out.summary_json
    }

    // 12. Compile final analytical summary report
    FINAL_REPORT(
        DESEQ2_DE.out.qc_metrics,
        DESEQ2_DE.out.summary_json,
        DESEQ2_DE.out.results,
        ch_gsea_summary,
        ch_gsea_results,
        DESEQ2_DE.out.session_info,
        file("${projectDir}/scripts/generate_report.py", checkIfExists: true),
        ch_python_pkg
    )
}
