# Computational Software Citations

The following software packages were used to process,
assess, align, and quantify RNA-seq sequencing data.

## SRA Toolkit

National Center for Biotechnology Information (NCBI).
(2026). SRA Toolkit (version 3.4.1).

https://github.com/ncbi/sra-tools

Application: Public sequencing data acquisition and
FASTQ file generation.

## FastQC

Andrews, S. (2010).
FastQC: A quality control tool for high throughput
sequence data. Babraham Bioinformatics.

Version used: 0.13.0

https://www.bioinformatics.babraham.ac.uk/projects/fastqc/

Application: Raw sequencing read quality assessment.

## MultiQC

Ewels, P., Magnusson, M., Lundin, S., & Käller, M.
(2016). MultiQC: summarize analysis results for
multiple tools and samples in a single report.
Bioinformatics, 32(19), 3047-3048.

https://doi.org/10.1093/bioinformatics/btw354

Version used: 1.35

Application: Aggregation of sequencing quality
control reports.

## STAR

Dobin, A., Davis, C. A., Schlesinger, F., Drenkow, J.,
Zaleski, C., Jha, S., Batut, P., Chaisson, M.,
& Gingeras, T. R. (2013).

STAR: ultrafast universal RNA-seq aligner.
Bioinformatics, 29(1), 15-21.

https://doi.org/10.1093/bioinformatics/bts635

Version used: 2.7.11b

Application: Reference genome indexing and
splice-aware sequencing read alignment.

## SAMtools

Danecek, P., et al. (2021).
Twelve years of SAMtools and BCFtools.
GigaScience, 10(2), giab008.

https://doi.org/10.1093/gigascience/giab008

Li, H., et al. (2009).
The Sequence Alignment/Map format and SAMtools.
Bioinformatics, 25(16), 2078-2079.

https://doi.org/10.1093/bioinformatics/btp352

Version used: 1.24

Application: BAM alignment file indexing.

## featureCounts

Liao, Y., Smyth, G. K., & Shi, W. (2014).
featureCounts: an efficient general purpose program
for assigning sequence reads to genomic features.
Bioinformatics, 30(7), 923-930.

https://doi.org/10.1093/bioinformatics/btt656

Version used: Subread 2.1.1

Application: Gene-level sequencing read quantification
and representative sample strandedness assessment.

## Additional Computational Infrastructure

The workflow was developed using:

- Ubuntu Linux and Windows Subsystem for Linux
- Bash shell scripting
- Conda environment management
- Git and GitHub version control

Additional software versions are documented in
metadata/software_versions.txt.

R and R package citations are documented separately
in metadata/R_package_citations.txt.

All third-party software remains the intellectual
property of its respective developers and is subject
to its applicable license terms.
