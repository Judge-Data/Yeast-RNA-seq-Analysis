# Yeast RNA-seq Analysis: Transcriptional Response to Ethanol Stress

## Project Overview

This project implements an end-to-end RNA-seq analysis pipeline to characterize the transcriptional response of Saccharomyces cerevisiae to ethanol stress using publicly available sequencing data.

The workflow encompasses raw sequencing data acquisition, quality control, genome alignment, gene quantification, differential expression analysis, functional enrichment, and targeted analysis of biologically relevant gene populations.

Particular emphasis is placed on the regulation of ribosomal protein genes, ribosome biogenesis, protein quality control, and cellular stress adaptation.

## Key Findings

- 5,806 genes were analyzed for differential expression.
- 4,048 genes (69.72%) exhibited statistically significant changes in expression.
- 1,097 genes were significantly upregulated by at least twofold.
- 845 genes were significantly downregulated by at least twofold.
- Ribosome biogenesis and cytoplasmic ribosomal protein genes exhibited widespread decreases in expression.
- Protein refolding and trehalose metabolism genes exhibited substantial increases in expression.
- Mitochondrial ribosomal protein gene populations exhibited distinct transcriptional responses compared with their cytoplasmic counterparts.

## Dataset

Publicly available RNA-seq data were obtained from the NCBI Gene Expression Omnibus (GEO).

| Parameter | Description |
|---|---|
| GEO accession | GSE248219 |
| BioProject | PRJNA1042858 |
| Organism | Saccharomyces cerevisiae |
| Strain | DBY8268 |
| Experimental condition | 5% ethanol |
| Exposure duration | 30 minutes |
| Control | Unstressed cells |
| Biological replicates | 3 per condition |
| Sequencing layout | Single-end |
| Read length | 50 bp |
| Reference genome | R64-1-1 |
| Genome annotation | Ensembl Fungi release 60 |

### Sample Metadata

| Sample | GEO accession | SRA accession |
|---|---|---|
| Control_1 | GSM7908506 | SRR26882035 |
| Control_2 | GSM7908507 | SRR26882034 |
| Control_3 | GSM7908508 | SRR26882033 |
| Ethanol_1 | GSM7908503 | SRR26882070 |
| Ethanol_2 | GSM7908504 | SRR26882069 |
| Ethanol_3 | GSM7908505 | SRR26882036 |

Complete sample metadata are available in [metadata/samples.csv](metadata/samples.csv).

## Technologies and Computational Tools

| Tool | Application |
|---|---|
| Linux / Ubuntu / WSL | Computational environment |
| Bash | Pipeline scripting and automation |
| Conda | Environment and dependency management |
| SRA Toolkit | Sequencing data acquisition |
| FastQC | Sequencing quality assessment |
| MultiQC | Aggregated quality control reporting |
| STAR | Splice-aware genome alignment |
| SAMtools | Alignment file processing |
| featureCounts | Gene-level read quantification |
| R | Statistical analysis and visualization |
| DESeq2 | Normalization and differential expression |
| clusterProfiler | Gene ontology enrichment |
| AnnotationDbi | Gene annotation |
| ggplot2 | Data visualization |
| ggrepel | Figure label optimization |
| pheatmap | Heatmap visualization |
| Git / GitHub | Version control and documentation |

## Analytical Workflow

```mermaid
flowchart TD
    A[NCBI SRA sequencing data] --> B[FASTQ acquisition]
    B --> C[FastQC and MultiQC]
    D[Ensembl reference genome] --> E[STAR genome indexing]
    C --> F[STAR alignment]
    E --> F
    F --> G[featureCounts gene quantification]
    G --> H[DESeq2 normalization and quality control]
    H --> I[Differential expression analysis]
    I --> J[Gene ontology enrichment]
    I --> K[Gene annotation]
    K --> L[Targeted gene population analysis]
    J --> M[Final visualization]
    L --> M
```

## 1. Sequencing Quality Control and Alignment

Raw sequencing reads were downloaded using the SRA Toolkit and assessed using FastQC. Individual quality control reports were aggregated using MultiQC.

Reads were aligned to the S. cerevisiae R64-1-1 reference genome using STAR. Gene-level counts were generated using featureCounts with reverse-stranded counting and exon-level assignment grouped by gene identifier.

Quality control reports and alignment statistics are available in the results directory.

## 2. Normalization and Sample Quality Control

Gene counts were imported into DESeq2. Low-expression genes were removed by requiring at least 10 reads in a minimum of three samples.

DESeq2 median-of-ratios normalization was used to account for differences in sequencing depth and library composition.

Variance-stabilizing transformation was applied for exploratory sample-level analysis.

### Principal Component Analysis

![Principal component analysis](figures/PCA.png)

Principal component analysis of the most variable genes demonstrated clear separation between control and ethanol-treated samples. The first principal component accounted for approximately 99% of the variance in the PCA.

### Sample Correlation

![Sample correlation](figures/sample_correlation.png)

Within-condition Pearson correlation coefficients ranged from approximately 0.987 to 0.995, indicating strong agreement among biological replicates.

## 3. Differential Expression Analysis

Differential expression was evaluated using DESeq2 and a negative binomial generalized linear model.

A paired experimental design was implemented to account for replicate-associated variation:

    design = ~ replicate + condition

Ethanol-treated samples were compared with unstressed controls.

Statistical significance was determined using Benjamini-Hochberg adjusted p-values below 0.05. A separate twofold expression-change threshold was applied to identify genes exhibiting substantial changes in expression.

### Differential Expression Summary

| Category | Number of genes | Percentage |
|---|---:|---:|
| Total genes analyzed | 5,806 | 100% |
| Statistically significant | 4,048 | 69.72% |
| Upregulated at least twofold | 1,097 | 18.89% |
| Downregulated at least twofold | 845 | 14.55% |
| Significant but less than twofold | 2,106 | 36.27% |
| Not statistically significant | 1,758 | 30.28% |

### Volcano Plot

![Volcano plot](figures/volcano_plot.png)

The volcano plot illustrates the magnitude and statistical significance of transcriptional changes following ethanol exposure. Adjusted p-value significance is capped at 50 on the negative log10 scale for visualization.

### MA Plot

![MA plot](figures/MA_plot.png)

The MA plot illustrates the relationship between mean normalized gene expression and log2 fold change.

### Differential Expression Heatmap

![Expression heatmap](figures/expression_heatmap.png)

The heatmap displays the 50 statistically significant genes with the largest absolute Wald statistics. Variance-stabilized expression values were standardized by gene to visualize relative expression patterns across samples.

Complete differential expression results are available in [differential_expression.csv](results/deseq2/differential_expression.csv).

## 4. Gene Ontology Enrichment Analysis

Gene ontology enrichment analysis was performed using clusterProfiler and the Saccharomyces cerevisiae organism annotation database.

Biological process enrichment was evaluated independently for significantly upregulated and downregulated genes exhibiting at least twofold expression changes.

The background population consisted of analyzed genes with non-missing adjusted p-values, subject to available GO annotation.

Multiple-testing correction was performed using the Benjamini-Hochberg method.

### Upregulated Biological Processes

![Upregulated GO enrichment](figures/GO_upregulated.png)

Upregulated genes were enriched in biological processes associated with carbohydrate metabolism, energy generation, trehalose metabolism, and protein refolding.

### Downregulated Biological Processes

![Downregulated GO enrichment](figures/GO_downregulated.png)

Downregulated genes were enriched in processes associated with ribosome biogenesis, ribonucleoprotein complex biogenesis, and ribosomal RNA processing.

These findings are consistent with transcriptional reorganization in response to ethanol stress.

## 5. Targeted Gene Population Analysis

To further characterize the biological response to ethanol exposure, seven gene populations were investigated:

- Cytoplasmic large ribosomal subunit proteins
- Cytoplasmic small ribosomal subunit proteins
- Mitochondrial large ribosomal subunit proteins
- Mitochondrial small ribosomal subunit proteins
- Ribosome biogenesis
- Protein refolding
- Trehalose metabolism

Ribosomal protein populations were identified using systematic gene-name patterns. Functional populations were identified using Gene Ontology annotations.

![Targeted gene populations](figures/targeted_gene_populations.png)

### Gene Population Summary

| Population | Genes | Mean log2FC | Upregulated (%) | Downregulated (%) |
|---|---:|---:|---:|---:|
| Cytoplasmic LSU | 76 | -0.732 | 0.0 | 25.0 |
| Cytoplasmic SSU | 56 | -0.924 | 0.0 | 39.3 |
| Mitochondrial LSU | 34 | +0.444 | 11.8 | 0.0 |
| Mitochondrial SSU | 9 | +0.279 | 0.0 | 0.0 |
| Ribosome biogenesis | 406 | -1.080 | 2.5 | 56.4 |
| Protein refolding | 28 | +2.026 | 57.1 | 10.7 |
| Trehalose metabolism | 12 | +2.399 | 83.3 | 0.0 |

Upregulated and downregulated percentages represent genes meeting both the adjusted p-value and twofold expression-change thresholds.

Complete population-level results are available in [population_summary.csv](results/targeted/population_summary.csv).

## 6. Biological Interpretation

Ethanol exposure induced widespread transcriptional remodeling in S. cerevisiae.

The suppression of ribosome biogenesis and cytoplasmic ribosomal protein gene expression is consistent with reduced investment in growth-associated cellular processes during environmental stress.

In contrast, increased expression of protein refolding genes suggests activation of cellular mechanisms involved in maintaining protein homeostasis.

The substantial induction of trehalose metabolism genes is consistent with the established role of trehalose in cellular stress protection.

The distinct expression patterns of cytoplasmic and mitochondrial ribosomal protein gene populations suggest differential transcriptional regulation of these cellular systems during ethanol exposure.

Collectively, these findings are consistent with a shift from growth-associated processes toward cellular stress adaptation.

## 7. Limitations

- The analysis focuses on one yeast strain, one stress condition, and one exposure time.
- Three biological replicates per condition limit statistical power for detecting subtle expression changes.
- The paired statistical model assumes that matching replicate identifiers correspond to the same original cultures.
- Alignment to the S288C-derived reference genome may introduce strain-specific mapping bias.
- Ribosomal protein populations were identified using gene-name patterns and may not include all ribosomal protein genes.
- Targeted population summaries are descriptive and do not constitute independent pathway-level statistical tests.
- RNA-seq measures transcript abundance and does not directly establish changes in protein abundance, ribosome abundance, translation rates, or metabolic activity.

## Repository Structure

```text
Yeast-RNA-seq-Analysis/
├── README.md
├── environment.yml
├── .gitignore
├── metadata/
├── scripts/
├── figures/
└── results/
    ├── counts/
    ├── deseq2/
    ├── enrichment/
    ├── fastqc/
    ├── multiqc/
    ├── star/
    ├── strandedness/
    └── targeted/
```

Raw sequencing reads, reference genome files, genome indexes, and large alignment files are excluded from version control and can be regenerated using the provided scripts.

## Reproducing the Analysis

### Clone the Repository

```bash
git clone https://github.com/Judge-Data/Yeast-RNA-seq-Analysis.git
cd Yeast-RNA-seq-Analysis
```

### Create the Conda Environment

```bash
conda env create -f environment.yml
conda activate yeast-rnaseq
```

### Execute the Analysis Pipeline

Run the following scripts sequentially from the repository root:

```bash
bash scripts/01_download_data.sh
bash scripts/02_download_reference.sh
bash scripts/03_quality_control.sh
bash scripts/04_star_index.sh
bash scripts/05_star_alignment.sh
bash scripts/06_featurecounts.sh

Rscript scripts/07_deseq2_qc.R
Rscript scripts/08_differential_expression.R
Rscript scripts/09_visualization.R
Rscript scripts/10_go_enrichment.R
Rscript scripts/11_gene_annotation.R
Rscript scripts/12_targeted_analysis.R
Rscript scripts/13_finalize_figures.R
```

The full pipeline requires an internet connection and sufficient storage for raw sequencing reads and intermediate alignment files.

## References and Resources

- Original study: [Natural variation in yeast reveals multiple paths for acquiring higher stress resistance](https://doi.org/10.1186/s12915-024-01945-7)
- [NCBI GEO: GSE248219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248219)
- [Ensembl Fungi](https://fungi.ensembl.org/)
- [STAR](https://github.com/alexdobin/STAR)
- [DESeq2](https://bioconductor.org/packages/DESeq2/)
- [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/)
- [Saccharomyces Genome Database](https://www.yeastgenome.org/)

## Author

Daniel Judge, Ph.D.

Research interests include molecular biology, genomics, transcriptomics, bioinformatics, translational regulation, and cellular stress responses.

This project was developed as an independent bioinformatics portfolio project using publicly available experimental data.
## Additional Documentation

- [Complete scientific references](REFERENCES.md)
- [Original data attribution](metadata/data_attribution.md)
- [Software versions](metadata/software_versions.txt)
- [R session information](metadata/R_session_info.txt)
- [Detailed Conda environment](environment_full.yml)
- [Master analysis pipeline](run_pipeline.sh)
- [Repository citation information](CITATION.cff)

The complete analysis can also be executed using `bash run_pipeline.sh` from the repository root with the Conda environment activated. A fresh environment installation and independent end-to-end execution of the master pipeline have not yet been tested.

## License

Original project scripts and documentation are distributed under the [MIT License](LICENSE). Third-party resources remain subject to their respective licensing terms. See [NOTICE.md](NOTICE.md) for additional information.
