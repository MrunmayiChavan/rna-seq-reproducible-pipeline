# Contributing Guidelines

Contributions to `rna-seq-reproducible-pipeline` are welcome, including bug reports, workflow improvements, documentation clarifications, and unit tests.

## Development Standards

1. **Python (`src/` and `scripts/`):**
   - Follow PEP 8 formatting (`ruff` / `flake8` compatible, max line length 100).
   - Provide explicit type hints and docstrings for all public modules, classes, and functions.
   - Use the standard `logging` module rather than bare `print()` statements in library code.
   - Add unit tests under `tests/` for any new validation, parsing, or reporting logic.
2. **R (`scripts/`):**
   - Keep analytical steps modular with explicit CLI flags via `optparse`.
   - Document any added CRAN or Bioconductor packages in `environment.yml` and `Dockerfile`.
   - Preserve raw-count integrity (never pass TPM/FPKM or pre-normalized matrices into DESeq2 count modelling).
3. **Nextflow (`main.nf` and `modules/`):**
   - Use Nextflow DSL2 syntax (`nextflow.enable.dsl = 2`).
   - Emit explicit `versions.yml` or version metadata where appropriate and define `label` directives matching `config/base.config`.
4. **Data Policy:**
   - Never commit FASTQ, BAM, reference FASTA/GTF files, or confidential metadata.

## Commit Message Convention

Use clear, scoped commit messages:

- `feat(deseq2): add apeglm log2 fold-change shrinkage option`
- `fix(validation): reject duplicate sample IDs in samplesheet`
- `docs(methodology): clarify independent filtering and BH FDR`
- `test(counts): add unit test rejecting floating-point TPM input`

## Pull Request Process

1. Create a feature branch from `main`.
2. Update relevant documentation (`docs/`, `README.md`) if parameters or outputs change.
3. Verify offline unit tests and linting locally before opening a pull request.
4. Complete the checklist in `.github/PULL_REQUEST_TEMPLATE.md`.
