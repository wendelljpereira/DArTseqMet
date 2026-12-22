# DArTseqMet

> [!WARNING]
> **Post-publication changes based on AI review**
>
> The code has changed since publication. All updates in this maintenance revision are based on an AI-assisted review. Treat the revised code and its results with caution. Validate them independently before scientific use.
>
> Corrected coordinates, read counts and filtering can change the sites reported. This revision has been tested with synthetic data only. **The published results have not been revalidated with this code.**

<img src="assets/lab_logo.png" width="240px" alt="Laboratory logo">

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

DArTseqMet compares counts from methylation-insensitive (MspI) and methylation-sensitive (HpaII) libraries to identify candidate methylated CpGs in sampled genomic fragments.

## Reproducing published work

The [2023 computational protocol](https://doi.org/10.1007/978-1-0716-3024-2_3) links to this repository. The [September 2022 snapshot](https://github.com/wendelljpereira/DArTseqMet/tree/e271c05e6c1cf89d2c0bd7f8d23fea246ee2a935) preserves the code immediately before this review.

For the two earlier studies, use the corresponding analysis code and data.

| Study | Analysis code | Data |
| --- | --- | --- |
| [MS-DArT-seq method and validation (2020)](https://doi.org/10.1371/journal.pone.0233800) | [ms-dart-seq](https://github.com/wendelljpereira/ms-dart-seq/tree/b95089170a664c9a992655c8e546f441cbff1fdc) | [Figshare](https://doi.org/10.6084/m9.figshare.10305431) |
| [Eucalyptus clones across environments (2020)](https://doi.org/10.1016/j.foreco.2020.118319) | [techs_ms_dart_seq](https://github.com/wendelljpereira/techs_ms_dart_seq/tree/798808c31a7f0b476f8e96a6d6048e84b2a93c70) | [Figshare](https://doi.org/10.6084/m9.figshare.11782203) |

## What changed after publication

Start a new analysis in a clean working directory. Keep the original results and configuration for comparison. Record the Git commit, environment and configuration with each run. Tag IDs are assigned within a run, so compare results by reference, genomic interval and strand.

| Step | Change and consequence |
| --- | --- |
| Mapping | The pool and individual libraries share one Bowtie2 index built from `reference_genome`. Only declared sample files enter each step. |
| Tag discovery | Each strand-specific cluster is evaluated independently. Without a PstI motif, at least ten distinct read records are required to infer the anchor. Enzyme annotations do not count as reads. |
| Counting | BED intervals are zero-based and half-open. SAF uses a one-based inclusive start and end. An alignment that ends exactly at the left boundary no longer overlaps the feature. |
| Overlapping tags | Successive differences in extension counts separate tags from longest to shortest. The shortest receives the remainder of the longest tag's count. Inconsistent intervals or negative counts stop the run with a cluster ID. |
| Site assignment | The nearest restriction site in the read direction must be MspI. Both strand orientations include the whole motif in the fragment BED. The two inner CpG positions are reported separately. |
| Statistical comparison | Group membership comes from the configuration. Each method retains a column for every group. A consensus fragment must pass both methods in the same group before fragments at a shared CpG are combined. |

## Installation

Use a Linux environment with [Conda](https://docs.conda.io/) or [Mamba](https://mamba.readthedocs.io/). From the root of the chosen checkout, create the environment from [dartseqmet.yaml](dartseqmet.yaml).

```sh
conda env create --file dartseqmet.yaml
conda activate dartseqmet
snakemake --version
```

This environment includes Python 3, Snakemake 9, the command-line tools, R and the Bioconductor packages. The old Python 2 environment is obsolete. The helper scripts now receive paths and parameters from Snakemake.

## Inputs

Edit [config.yaml](config.yaml). The example lists the original sample IDs. Sequencing reads and reference inputs are supplied separately.

- Put one single-end `<ID>.FASTQ` per library in the working directory. List the IDs under `fastq`, without extensions. Quote numeric IDs to preserve leading zeroes. Use letters, digits, underscores and internal dots. `all_reads` is reserved.
- Use one comma-separated `ID-group` pair per library in `Grouping_var`. Reserve commas and hyphens for the separators. List the MspI IDs in `samples_from_ms_insenstive` (legacy spelling). All other libraries are HpaII. Each group needs both types and enough replication to estimate dispersion. The workflow rejects fewer than three libraries in total per group. Use independent replicates for each type.
- Supply one or more `barcodes_files` tables. Each library must occur exactly once across the tables. Each whitespace-separated line gives the ID, barcode and number of leading bases to remove, for example `915800 ACGT 4`. Trimmomatic crops by length. It does not verify the barcode sequence.
- Set `reference_genome` to the reference FASTA and `adapters_file` to the adapter FASTA. Use unique chromosome identifiers before the first space in each reference header.
- Set `restriction_site_sequences` to a FASTA file with these two records.

```text
>PstI
CTGCAG
>MspI
CCGG
```

### Minimum read count

For each group in `Grouping_var`, edgeR and DESeq2 apply their own `min_msp` threshold (default 3) to the per-library counts before fitting their models. The top-level `min_msp_mode` setting in [config.yaml](config.yaml) controls which libraries contribute to the mean.

| `min_msp_mode` | Eligibility rule |
| --- | --- |
| `mspi_only` (default) | Keep a tag if the mean of the MspI replicates in that group is at least `min_msp`. This follows the [original minimum-count filter](https://doi.org/10.1371/journal.pone.0233800.s011). |
| `pooled` | Use the mean across all MspI and HpaII replicates in that group, weighting each library equally. This reproduces the September 2022 filtering rule. |

Both modes retain **all MspI and HpaII libraries** in the statistical comparison. The preceding step still requires positive counts in every listed MspI library. The existing key `samples_from_ms_insenstive` identifies the MspI libraries.

Low HpaII counts can be part of the methylation signal. For example, with MspI counts of 4, 4, 4 and HpaII counts of 0, 0, 0, the MspI mean is 4 and the pooled mean is 2. With a minimum of 3, only `mspi_only` passes this tag to the statistical tests. Passing this filter alone does not establish methylation.

Omitting `min_msp_mode` selects `mspi_only`. To use the 2022 coverage rule, set `min_msp_mode: pooled` at the top level. **This changes only the coverage filter.** Other corrections in this revision still apply.

### Run the workflow

```sh
snakemake --cores 7 --dry-run all
snakemake --cores 7 --show-failed-logs all
```

`--cores` limits total parallelism and `available_cores` caps threads per job. Snakemake manages the index directory `mapping/bowtie2_index/`. Keep unrelated files out of that directory. Job diagnostics are under `logs/`. For optional FastQC reports, run `snakemake --cores 7 fastqc fastqc_individual_libraries`.

## Interpreting results

The default thresholds in each model are an adjusted P value of at most 0.05 and a log2 fold change of at least 2 for MspI relative to HpaII. Results are candidate sites and require independent validation.

| Output | Contents |
| --- | --- |
| `counts/msdartseq_counts_fixed.tst` | Tab-separated counts after overlap correction. The original featureCounts table keeps its provenance line. |
| `ms_dartseq_counts.csv` | Counts for tags assigned to MspI sites, before the statistical filters. |
| `edgeR_results/` and `DEseq2_results/` | Significant fragment IDs per group. Empty columns mean no calls. A header-only file means no groups had hits. |
| `compares_edgeR_and_DEseq2/` | Consensus fragments and corresponding merged site IDs. A pipe separates tag IDs at a shared site. |
| `images/compares_edgeR_and_DEseq2/` | Site-level overlap plot. Different tags can reach the same site, so plot overlap can exceed fragment-level consensus. |
| `methylated_sites/methylated_sites.bed` | Union of consensus sites across groups, with both cytosines of each CpG. |
| `methylated_sites/methylated_sites_only_plus.bed` | One plus-strand record per consensus CpG. |

A successful analysis with no consensus calls produces empty final BED files. Missing countable tags, inconsistent input files or a model fitting failure stop the workflow. Review the job logs before interpreting an empty result.

## Testing

Run from the repository root in the activated environment. The integration test generates its own reference and reads in a temporary directory, compares the inferred coordinates and counts to the generated values and forces a second run to check reproducibility.

```sh
snakemake --lint
python -m unittest discover -s tests
Rscript --vanilla tests/test_min_msp.R
Rscript --vanilla tests/test_tables.R
python tests/test_workflow.py
```

## License

Distributed under the [GNU General Public License v3.0](LICENSE).
