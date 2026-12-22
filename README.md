<img src="assets/lab_logo.png" width="300px">

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

# Computational protocol for the analysis of DArTseqMet data.

> [!WARNING]
> **Post-publication changes based on AI review**
>
> The code has changed since publication. All updates in this maintenance revision are based on an AI-assisted review. Treat the revised code and its results with caution. Validate them independently before scientific use.
>
> Changes to filtering can affect which sites are tested and reported. Record the commit and configuration used for each analysis.

This repository contains the source code necessary to analyze DArTseqMet data, a restriction enzyme genome reduction technique capable of identifying the DNA methylations in a sample on a genome-wide scale.

## Reproducing published work

The [2023 computational protocol](https://doi.org/10.1007/978-1-0716-3024-2_3) links to this repository. The [September 2022 snapshot](https://github.com/wendelljpereira/DArTseqMet/tree/e271c05e6c1cf89d2c0bd7f8d23fea246ee2a935) preserves the code immediately before this review.

For the two earlier studies, use the corresponding analysis code and data.

| Study | Analysis code | Data |
| --- | --- | --- |
| [MS-DArT-seq method and validation (2020)](https://doi.org/10.1371/journal.pone.0233800) | [ms-dart-seq](https://github.com/wendelljpereira/ms-dart-seq/tree/b95089170a664c9a992655c8e546f441cbff1fdc) | [Figshare](https://doi.org/10.6084/m9.figshare.10305431) |
| [Eucalyptus clones across environments (2020)](https://doi.org/10.1016/j.foreco.2020.118319) | [techs_ms_dart_seq](https://github.com/wendelljpereira/techs_ms_dart_seq/tree/798808c31a7f0b476f8e96a6d6048e84b2a93c70) | [Figshare](https://doi.org/10.6084/m9.figshare.11782203) |

## Installation

This computational protocol is designed to be executed using the [Snakemake workflow management system](https://snakemake.readthedocs.io/en/stable/).

<!-- ### Simple installation

Here we provide a simplified installation using a few steps.

1. Conda/bioconda

        wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
        bash Miniconda3-latest-Linux-x86_64.sh
        conda config --add channels bioconda
        conda install -c conda-forge mamba

2. DArTseqMet pipeline

        git clone https://github.com/wendelljpereira/DArTseqMet
        cd DArTseqMet
        mamba env create --file dartseqmet.yaml
        conda activate dartseqmet -->
 
### Step wise installation

A step-by-step installation of the major software components is given below.
<!-- , in case the simplified installation procedure does not work. -->

The recommended method for [installing Snakemake](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html) is by using Conda/Mamba, as shown below:

```sh
conda install -n base -c conda-forge mamba
```

Conda/mamba allows you to create different environments containing files, packages, and their dependencies that will not interact with other environments. Therefore, creating a new environment to contain the dependencies to execute this workflow is advantageous. For more information about conda and conda environments, please visit: https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html

Here, we create an environment named DArTseqMet while also installing Snakemake within it. Since the workflow uses bowtie2, which depends on python2.7, we need to create a second environment that can be used by Snakemake to avoid conflicts between software that relies on different versions of Python. 

```sh
conda activate base
mamba create -c conda-forge -c bioconda -n DArTseqMet snakemake r-base -y

# Here, we create a new environment for bowtie two, then export it as a yaml file that can be called in the rules of the workflow that depend on it.
mamba create -c conda-forge -c bioconda -n bowtie2_env python=2.7 bowtie2

conda activate bowtie2_env
conda env export > bowtie2.yaml
conda deactivate
```

Next, we activate the DArTseqMet and install other necessary software for the workflow.

```sh
conda activate DArTseqMet

## Installing Trimmomatic from the bioconda channel
conda install -c bioconda trimmomatic
## Installing samtools from the bioconda channel
conda install -c bioconda samtools
## Installing bedtools from the bioconda channel
conda install -c bioconda bedtools
## Installing subread from the bioconda channel
mamba install -c bioconda subread
## Installing fastqc from the bioconda channel
conda install -c bioconda fastqc
```

We also need to install some R packages.

```sh
mamba install -c conda-forge r-docopt r-tidyverse r-data.table r-gdata r-gridextra  r-essentials 
```

Unfortunately, mamba does not work when installing Bioconductor packages. Therefore, we install the necessary Bioconductor packages directly in R using the command line below. 

```sh
R -e "install.packages('BiocManager', repos='http://cran.us.r-project.org'); library('BiocManager'); BiocManager::install('DESeq2'); BiocManager::install('biostrings'); BiocManager::install('edgeR'); BiocManager::install('VennDiagram')"
```

<!-- **Important**: Notice the different conda environment names created by the simplified installation (`dartseqmet`) and the alternative (`DArTseqMet`) -->

## Executing the analysis

### Adjusting the config.yaml file.

Users need to adjust the config.yaml file to inform samples names and other parameters required for the analyses. Note that some files are required to be in a specific format. Files format and other restrictions are listed on the file config.yaml.

### Minimum read count

For each group in `Grouping_var`, edgeR and DESeq2 apply their own `min_msp` threshold (default 3) to the per-library counts before fitting their models. The top-level `min_msp_mode` setting in [config.yaml](config.yaml) controls which libraries contribute to the mean.

| `min_msp_mode` | Eligibility rule |
| --- | --- |
| `mspi_only` (default) | Keep a tag if the mean of the MspI replicates in that group is at least `min_msp`. This follows the [original minimum-count filter](https://doi.org/10.1371/journal.pone.0233800.s011). |
| `pooled` | Use the mean across all MspI and HpaII replicates in that group, weighting each library equally. This reproduces the September 2022 filtering rule. |

Both modes retain **all MspI and HpaII libraries** in the statistical comparison. The preceding step still requires positive counts in every listed MspI library. The existing key `samples_from_ms_insenstive` identifies the MspI libraries.

Low HpaII counts can be part of the methylation signal. For example, with MspI counts of 4, 4, 4 and HpaII counts of 0, 0, 0, the MspI mean is 4 and the pooled mean is 2. With a minimum of 3, only `mspi_only` passes this tag to the statistical tests. Passing this filter alone does not establish methylation.

**Upgrading an existing configuration**

Omitting `min_msp_mode` selects `mspi_only`. To retain the 2022 filter, add the following at the top level of your configuration.

```yaml
min_msp_mode: pooled
```

To check both modes on synthetic counts, run `Rscript --vanilla tests/test_min_msp.R` from the repository root. The test uses only base R.

### Executing the workflow

After adjusting the config.yaml file, the execution of the workflow is as simple as running one command line.

```sh
snakemake -p -c 7 --use-conda all
```

Note that some parameters are required:

* "-c" control the number of cores to be used. This value must be the same as informed in the configuration file (config.yaml)
* "--use-conda" allows the workflow to take advantage of conda to build the environment for bowtie 2.

<!-- LICENSE -->
## License

Distributed under the GNU General Public License v3.0. See `LICENSE` for more information.