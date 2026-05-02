# **ghga-de/nf-cnvkitcalling**

[![GitHub Actions CI Status](https://github.com/kubranarci/cnvkit/actions/workflows/ci.yml/badge.svg)](https://github.com/kubranarci/cnvkit/actions/workflows/ci.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A524.04.2-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.3.0.dev0-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.3.0.dev0)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**ghga-de/nf-cnvkitcalling**  is a bioinformatics best-practice analysis pipeline is a bioinformatics best-practice analysis pipeline for Copy Number Variation (CNV) calling for Exomes adapted from [ODCF-OTP CnvKitWorkflow](https://github.com/DKFZ-ODCF/CnvKitWorkflow/tree/hg38).

[CNVkit](https://cnvkit.readthedocs.io/en/stable/) is a tool kit to identify copy number variantions from high-throughput DNA sequencing data. In this pipeline, it is used for **whole-exome sequencing** data analysis. 

For now, this workflow is designed and optimal to work in ODCF Cluster. 

The pipeline is built using Nextflow, a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker/Singularity containers making installation trivial and results highly reproducible. The Nextflow DSL2 implementation of this pipeline uses one container per process which makes it much easier to maintain and update software dependencies.

* **Automated Reference Generation**: Builds a flat or pooled reference from control samples.
* **Robust Segmentation**: Uses Circular Binary Segmentation (CBS) or other methods provided by CNVkit.
* **Bias Correction**: Corrects for GC content, repetitive sequences, and target density.
* **Visualization**: Generates scatter plots, diagrams, and heatmaps for called CNVs.
* **QC**: Comprehensive quality control reports.

## Pipeline summary ##

1. **CNVkit processing**:

    * **Coverage**: Calculate coverage in target and antitarget bins.
    * **Reference**: Compile a copy number reference from normal samples (or use a flat reference).
    * **Gender**: Predict gender 
    * **Fix**: Correct coverage biases (GC, mappability).
    * **Segment**: Infer discrete copy number segments.
    * **Gainloss**: Identify gainloss genes
    * **Breaks**: Calculates gene breaks using segments and coverage ratios.
2. **BAF calculations**: BAF calculations are performed using coverages with samtools mpileup (snvcalling results should be used).
3. **Purity-Ploidy estimations**: Uses the same information from aceseq calling pipeline
4. **HRD determination**: Annotate segments with DUP/DEL/LOH/TCNneutral/NA based on full ploidy and CN
5. **Visualizations**
    * **Diagram**: Plots for CNVkit coverage diagrams
    * **BAF plots**: BAF plots per chromosome
    * **MAF plot**: Tumor variant frequency for high confidence somatic SNVs as input for MAF plots
    * **Segments plots**: PSCBS plots

## Usage

1.  **Install Nextflow** (>=22.10.1)

2.  **Install any of Docker, Singularity, or Podman** for full pipeline reproducibility.

3.  **Download the pipeline and test it** on a minimal dataset with a single command:

    ```bash
    nextflow run main.nf -profile test,docker
    ```

    *Note: If you are using Singularity, use `-profile test,singularity`.*

4.  **Run your own analysis**:

    First, prepare a `samplesheet.csv` with your input data that looks as follows:

    ```bash
   sample,snv,tumor,tumor_index,control,control_index
   test,mpileup.snv.vcf.gz,tumor.bam,tumor.bam.bai,control.bam,contol.bam.bai
    ```

    Then run the pipeline:

    ```bash
    nextflow run main.nf \
        --input samplesheet.csv \
        --outdir <OUTDIR> \
        --fasta <GENOME_FASTA> \
        -profile <docker/singularity/institute>
    ```
The nf-cnvkitcalling pipeline comes with documentation about the pipeline [usage](docs/usage.md) and [output](docs/output.md).


> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

## Credits

kubranarci/nf-cnvkitcalling written by kuebra.narci@dkfz-heidelberg.de .

The pipeline is originally written in the workflow management language Roddy part of [DKFZ-ODCF CnvKitWorkflow](https://github.com/DKFZ-ODCF/CnvKitWorkflow/tree/hg38).

We thank the following people for their extensive assistance in the development of this pipeline:

Nagarajan Paramasivam (@NagaComBio) n.paramasivam@dkfz.de


## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

* **CNVkit**: Talevich, E., Shain, A. H., Botton, T., & Bastian, B. C. (2016). CNVkit: Genome-Wide Copy Number Detection and Visualization from Targeted DNA Sequencing. *PLoS Computational Biology*, 12(4), e1004873. doi:10.1371/journal.pcbi.1004873

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
a