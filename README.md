# Reproducible Bulk RNA-seq Analysis Pipeline

A modular **Nextflow DSL2**, Python, and R workflow for paired-end bulk RNA sequencing analysis from raw FASTQ quality control through splice-aware genomic alignment, integer fragment quantification, negative binomial differential expression, and ranked gene set enrichment.

---

## 1. Project Overview

`rna-seq-reproducible-pipeline` organises upstream read processing, transcriptomic quantification, statistical inference, and automated reporting into deterministic, container-ready Nextflow DSL2 modules (`modules/*.nf`). The codebase separates input schema validation, raw fragment counting, generalized linear modelling (`DESeq2`), variance-stabilized exploratory visualisation (`vst`), and identifier-audited pathway enrichment (`fgsea`) into distinct analytical layers configured against the human `GRCh38` Ensembl release 112 reference and NCBI GEO dataset `GSE52778`.

---

## 2. Scientific Background and Motivation

Differential expression studies in bulk RNA-seq commonly suffer from unversioned software environments, ad-hoc scripts, invalid statistical inputs, and uncontrolled identifier loss during pathway analysis. Passing normalised expression units (such as TPM or FPKM) into count-based generalized linear models removes library-depth scaling information and violates the mean–variance assumptions of the negative binomial distribution. Similarly, failing to model paired biological subjects across treatments confounds treatment signal with baseline inter-donor variability, while unlogged gene-ID collapses silently bias Gene Set Enrichment Analysis.

This pipeline enforces a paired donor design (`~ cell_line + condition`) over unnormalized integer fragment counts so biological replicate blocking, Benjamini–Hochberg false discovery rate (FDR) control, and fold-change shrinkage behave coherently across contrast runs.

---

## 3. Objectives and Key Capabilities

1. **Pre-Flight Metadata Validation:** Verify samplesheet schema, unique sample identifiers, strand specificity (`unstranded`, `forward`, `reverse`), and biological replicate counts (`>= 2` replicates across `>= 2` conditions) via `scripts/validate_samplesheet.py` before alignment begins.
2. **Read Quality Control and Adapter Trimming:** Assess pre- and post-trimming library metrics with `FastQC` (`0.12.1`) and `fastp` (`0.23.4`), aggregating upstream statistics into a single `MultiQC` (`1.23`) report.
3. **Splice-Aware Alignment and Gene Quantification:** Extract annotated exon junctions from `GRCh38` Ensembl 112 GTF files for `HISAT2` (`2.2.1`) alignment, coordinate-sort BAMs via `SAMtools` (`1.20`), and quantify exonic fragments with Subread `featureCounts` (`2.0.6`).
4. **Statistical Modelling and Enrichment:** Fit single-contrast paired models (`~ cell_line + condition`) in `DESeq2` (`1.42.0`), apply verified `apeglm` (`1.24.0`) log2 fold-change shrinkage, compute blind `vst` matrices for ordination and heatmaps, and execute `fgseaMultilevel` (`1.28.0`) on Wald statistics with explicit Ensembl-to-symbol attrition accounting.

---

## 4. Workflow Architecture

![Nextflow DSL2 Bulk RNA-Seq Workflow Architecture](./examples/synthetic/rna_seq_workflow_architecture.svg)

*Conceptual Nextflow DSL2 dataflow showing upstream QC, splice-aware alignment, integer count matrix construction, paired negative binomial inference, and ranked GSEA.*

---

## 5. Methodology and Technical Stack

| Analytical Layer | Software & Versions | Implementation Role |
| --- | --- | --- |
| **Workflow Orchestration** | Nextflow DSL2 (`>=23.10.0`) | Process isolation (`main.nf`, 12 files in `modules/`) |
| **Read QC & Trimming** | FastQC (`0.12.1`), fastp (`0.23.4`), MultiQC (`1.23`) | Base quality filtering, paired adapter detection, QC aggregation |
| **Alignment & Counting** | HISAT2 (`2.2.1`), SAMtools (`1.20`), Subread (`2.0.6`) | Splice-site-informed genomic alignment and integer exon summarization |
| **Statistical Inference** | R (`4.3.3`), DESeq2 (`1.42.0`), apeglm (`1.24.0`), fgsea (`1.28.0`), msigdbr (`7.5.1`) | Paired negative binomial GLM, MAP LFC shrinkage, ranked pathway enrichment |
| **Supporting Python & Tests** | Python (`3.11.9`), pandas (`2.2.2`), PyYAML (`6.0.2`), Jinja2 (`3.1.4`), pytest (`8.3.2`) | Samplesheet/count validation, GTF annotation mapping, HTML/MD reporting |
| **Environments** | Conda (`environment.yml`), Docker (`Dockerfile`), Singularity/Apptainer | Pinned execution environments |

---

## 6. Key Computational and Statistical Features

- **Strict Raw Count Enforcement:** `scripts/build_count_matrix.py` and `scripts/run_deseq2.R` reject floating-point TPM/FPKM/CPM matrices and require non-negative integer counts for negative binomial dispersion estimation.
- **Separation of Normalised and Count Representations:** Blind variance-stabilizing transformations (`vst(dds, blind = TRUE)`) drive PCA and Euclidean distance clustering without exposing condition labels, while raw integer counts remain dedicated to GLM fitting.
- **Verified `apeglm` Coefficient Matching:** Target coefficient names are verified against the requested contrast prior to shrinkage, preserving raw MLE `log2FoldChange`, shrunken `log2FoldChange_shrunk`, `lfcSE`, and any explicit fallback status.
- **Transparent GSEA Identifier Mapping:** Nextflow separates custom GMT (`GSEA_GMT`) from MSigDB (`GSEA_MSIGDB`) inputs without empty-list workarounds, and `scripts/run_gsea.R` outputs mapped, unmapped, and duplicate-symbol totals to `gsea_id_mapping_summary.tsv`.

---

## 7. Visualisations and Example Outputs

The figures below illustrate the designed visual outputs using statically authored synthetic tables in [`examples/synthetic/`](./examples/synthetic/README.md) (`SYNTH_S01`–`SYNTH_S06`, `SYNTH_G01`–`SYNTH_G10`).

### Quality Control and Alignment Summary
![RNA-Seq QC and Alignment Summary](./examples/synthetic/rna_seq_qc_summary.svg)
*Multi-panel summary depicting (A) raw vs. trimmed paired-read counts, (B) HISAT2 unique and multi-mapped alignment proportions, and (C) `featureCounts` exonic fragment assignment.*

### Ordination and Differential Expression
| Principal Component Analysis (Blind VST) | Differential Expression Volcano (`apeglm`) |
| :---: | :---: |
| ![Blind VST PCA](./examples/synthetic/pca_visualization.svg) | ![Volcano Plot](./examples/synthetic/differential_expression_volcano.svg) |
| *PC1 vs. PC2 ordination showing treatment shift alongside paired donor structure.* | *Shrunken `log2FoldChange` vs. `-log10(BH padj)` with significance cutoffs.* |

### Gene Clustering and Pathway Enrichment
| Row-Centered VST Expression Heatmap | Ranked Gene Set Enrichment (`fgsea`) |
| :---: | :---: |
| ![Expression Heatmap](./examples/synthetic/gene_expression_heatmap.svg) | ![Pathway Enrichment Dot Plot](./examples/synthetic/pathway_enrichment_dotplot.svg) |
| *Clustered Z-scores across control and treated donor pairs.* | *Normalized Enrichment Score (NES) dot plot sized by gene set membership.* |

---

## 8. Repository Structure

```text
rna-seq-reproducible-pipeline/
├── .github/                  # Issue/PR templates and manual workflow_dispatch CI
├── config/                   # Nextflow base configuration and params.example.yaml
├── configuration/            # reference_grch38.yaml and contrasts.example.csv
├── data/                     # GSE52778 and Ensembl GRCh38 retrieval instructions
├── docs/                     # methodology.md, interpretation.md, reproducibility.md
├── examples/
│   ├── gene_counts_synthetic_example.tsv
│   └── synthetic/            # Synthetic tables, metadata JSON, and SVG visualisations
├── figures/                  # Specifications for runtime-exported 300 DPI PNG and PDF plots
├── modules/                  # 12 Nextflow DSL2 process modules
├── results/                  # Target directory for local/HPC pipeline runs
├── scripts/                  # Python and R analytical CLI scripts
├── src/rnaseq_pipeline/      # Reusable validation, count-matrix, GTF, and report library
├── tests/                    # Offline Python unit tests (counts, reporting, validation)
├── Dockerfile
├── environment.yml
├── main.nf
├── nextflow.config
└── samplesheet.csv.example
```

---

## 9. Installation and Usage Instructions

Detailed execution instructions and Docker/Conda commands appear in [`docs/reproducibility.md`](./docs/reproducibility.md).

```bash
# Run offline Python unit tests (uses small synthetic test fixtures)
PYTHONPATH=src pytest -v tests

# Validate samplesheet metadata schema without FASTQ downloads
PYTHONPATH=src python3 scripts/validate_samplesheet.py \
  --input samplesheet.csv.example \
  --output-csv /tmp/validated_samplesheet.csv \
  --output-tsv /tmp/sample_metadata.tsv \
  --skip-file-check

# Execute full Nextflow workflow locally once data/raw and data/reference are populated
nextflow run main.nf -profile docker -params-file config/params.example.yaml -resume
```

---

## 10. Validation, Data Provenance and Scientific Limitations

- **Validation Status:** All Nextflow DSL2 modules, Python/R analytical scripts, and unit tests are authored and statically inspected; end-to-end workflow execution on `GSE52778` and local runtime unit-test execution remain pending. See [`docs/reproducibility.md`](./docs/reproducibility.md) and portfolio [`VALIDATION.md`](../bioinformatics-portfolio/VALIDATION.md) for full provenance classification.
- **Data Provenance:** Reference configuration targets NCBI GEO `GSE52778` (`SRP033351` / `PRJNA229998`; `GRCh38` primary assembly + Ensembl 112 GTF). Visualisations in `examples/synthetic/` use non-empirical synthetic data.
- **Scientific Limitations:** Each workflow execution models a single contrast; `featureCounts` summarises gene-level exonic fragments rather than alternative isoform switching; bulk profiling averages across cell populations; and statistical DE/GSEA outputs represent associations rather than causal regulatory proof.

---

## 11. References and Licence

- **Dataset Reference:** Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* *PLOS ONE* 9(6):e99625. `DOI: 10.1371/journal.pone.0099625`.
- **Citation:** Attribution metadata is formatted in [`CITATION.cff`](./CITATION.cff) with author fields flagged for release confirmation.
- **Licence:** Distributed under the **MIT License** ([`LICENSE`](./LICENSE)). Future extensions include optional `Salmon` + `tximport` isoform quantification, multi-contrast iteration, and `nf-test` module testing.
