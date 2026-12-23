# References and Acknowledgments

This project relies on publicly available experimental
data, open-source computational software, scientific
databases, and previously published biological research.

All original data producers, software developers,
database contributors, and researchers are acknowledged
below.

## 1. Original Study and Experimental Data

Scholes, A. N., Stuecker, T. N., Hood, S. E.,
Locke, C. J., Stacy, C. L., Zhang, Q., & Lewis, J. A.
(2024). Natural variation in yeast reveals multiple
paths for acquiring higher stress resistance.
*BMC Biology*, 22, 149.

https://doi.org/10.1186/s12915-024-01945-7

- [Original publication](https://pubmed.ncbi.nlm.nih.gov/38965504/)
- [GEO dataset: GSE248219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248219)
- [BioProject: PRJNA1042858](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1042858)
- [Individual sample accessions](metadata/samples.csv)
- [Detailed data attribution](metadata/data_attribution.md)

## 2. Sequencing Data Processing and Quantification

- NCBI. SRA Toolkit, version 3.4.1.
  [Software repository](https://github.com/ncbi/sra-tools).

- Andrews, S. (2010). FastQC: A quality control tool
  for high throughput sequence data. Version 0.13.0.
  [Software website](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).

- Ewels, P., Magnusson, M., Lundin, S., & Käller, M.
  (2016). MultiQC: summarize analysis results for
  multiple tools and samples in a single report.
  *Bioinformatics*, 32, 3047-3048.
  https://doi.org/10.1093/bioinformatics/btw354

- Dobin, A., et al. (2013). STAR: ultrafast universal
  RNA-seq aligner. *Bioinformatics*, 29, 15-21.
  https://doi.org/10.1093/bioinformatics/bts635

- Danecek, P., et al. (2021). Twelve years of SAMtools
  and BCFtools. *GigaScience*, 10, giab008.
  https://doi.org/10.1093/gigascience/giab008

- Li, H., et al. (2009). The Sequence Alignment/Map
  format and SAMtools. *Bioinformatics*, 25, 2078-2079.
  https://doi.org/10.1093/bioinformatics/btp352

- Liao, Y., Smyth, G. K., & Shi, W. (2014).
  featureCounts: an efficient general purpose program
  for assigning sequence reads to genomic features.
  *Bioinformatics*, 30, 923-930.
  https://doi.org/10.1093/bioinformatics/btt656

## 3. Statistical Analysis and Functional Enrichment

- R Core Team. (2026). *R: A Language and Environment
  for Statistical Computing*. R Foundation for
  Statistical Computing, Vienna, Austria.
  https://www.R-project.org/

- Love, M. I., Huber, W., & Anders, S. (2014).
  Moderated estimation of fold change and dispersion
  for RNA-seq data with DESeq2.
  *Genome Biology*, 15, 550.
  https://doi.org/10.1186/s13059-014-0550-8

- Xu, S., et al. (2024). Using clusterProfiler to
  characterize multiomics data.
  *Nature Protocols*, 19, 3292-3320.
  https://doi.org/10.1038/s41596-024-01020-z

- Wu, T., et al. (2021). clusterProfiler 4.0:
  A universal enrichment tool for interpreting
  omics data. *The Innovation*, 2, 100141.
  https://doi.org/10.1016/j.xinn.2021.100141

- Huber, W., et al. (2015). Orchestrating high-throughput
  genomic analysis with Bioconductor.
  *Nature Methods*, 12, 115-121.
  https://doi.org/10.1038/nmeth.3252

## 4. Scientific Databases and Genome Annotation

- Edgar, R., Domrachev, M., & Lash, A. E. (2002).
  Gene Expression Omnibus: NCBI gene expression and
  hybridization array data repository.
  *Nucleic Acids Research*, 30, 207-210.
  https://doi.org/10.1093/nar/30.1.207

- Leinonen, R., Sugawara, H., & Shumway, M. (2011).
  The Sequence Read Archive.
  *Nucleic Acids Research*, 39, D19-D21.
  https://doi.org/10.1093/nar/gkq1019

- Harrison, P. W., et al. (2024). Ensembl 2024.
  *Nucleic Acids Research*, 52, D891-D899.
  https://doi.org/10.1093/nar/gkad1049

- Yates, A. D., et al. (2022). Ensembl Genomes 2022:
  an expanding genome resource for non-vertebrates.
  *Nucleic Acids Research*, 50(D1), D996-D1003.
  https://doi.org/10.1093/nar/gkab1007

- Ensembl Fungi, release 60.
  Saccharomyces cerevisiae reference assembly R64-1-1.
  https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/release-60/

- Cherry, J. M., et al. (2012).
  Saccharomyces Genome Database: the genomics resource
  of budding yeast. *Nucleic Acids Research*, 40,
  D700-D705.
  https://doi.org/10.1093/nar/gkr1029

- The Gene Ontology Consortium. (2023).
  The Gene Ontology knowledgebase in 2023.
  *Genetics*, 224, iyad031.
  https://doi.org/10.1093/genetics/iyad031

- Carlson, M. (2025). org.Sc.sgd.db: Genome wide
  annotation for Yeast. R package version 3.22.0.
  https://bioconductor.org/packages/org.Sc.sgd.db/

- Carlson, M. (2025). GO.db: A set of annotation maps
  describing the entire Gene Ontology.
  R package version 3.22.0.
  https://bioconductor.org/packages/GO.db/

- Pagès, H., Carlson, M., Falcon, S., & Li, N. (2025).
  AnnotationDbi: Manipulation of SQLite-based
  annotations in Bioconductor.
  R package version 1.72.0.
  https://doi.org/10.18129/B9.bioc.AnnotationDbi

## 5. Data Visualization

- Wickham, H. (2016). *ggplot2: Elegant Graphics for
  Data Analysis*. Springer-Verlag New York.
  https://ggplot2.tidyverse.org/

- Slowikowski, K. (2026). ggrepel: Automatically
  Position Non-Overlapping Text Labels with ggplot2.
  R package version 0.9.8.
  https://doi.org/10.32614/CRAN.package.ggrepel

- Kolde, R. (2025). pheatmap: Pretty Heatmaps.
  R package version 1.0.13.
  https://doi.org/10.32614/CRAN.package.pheatmap

- Wickham, H., Pedersen, T. L., & Seidel, D. (2025).
  scales: Scale Functions for Visualization.
  R package version 1.4.0.
  https://doi.org/10.32614/CRAN.package.scales

- Yu, G. (2026). enrichplot: Visualization of
  Functional Enrichment Result.
  R package version 1.30.5.
  https://doi.org/10.18129/B9.bioc.enrichplot

## 6. Supporting Biological Literature

- Gasch, A. P., et al. (2000). Genomic expression
  programs in the response of yeast cells to
  environmental changes.
  *Molecular Biology of the Cell*, 11, 4241-4257.
  https://doi.org/10.1091/mbc.11.12.4241

- Alexandre, H., Ansanay-Galeote, V., Dequin, S.,
  & Blondin, B. (2001). Global gene expression
  during short-term ethanol stress in
  Saccharomyces cerevisiae.
  *FEBS Letters*, 498, 98-103.
  https://doi.org/10.1016/S0014-5793(01)02503-0

- Sanchez, Y., Taulien, J., Borkovich, K. A.,
  & Lindquist, S. (1992). Hsp104 is required for
  tolerance to many forms of stress.
  *The EMBO Journal*, 11, 2357-2364.
  https://doi.org/10.1002/j.1460-2075.1992.tb05295.x

- Piper, P. W. (1995). The heat shock and ethanol
  stress responses of yeast exhibit extensive
  similarity and functional overlap.
  *FEMS Microbiology Letters*, 134, 121-127.
  https://doi.org/10.1111/j.1574-6968.1995.tb07925.x

- Singer, M. A., & Lindquist, S. (1998).
  Multiple effects of trehalose on protein folding
  in vitro and in vivo.
  *Molecular Cell*, 1, 639-648.
  https://doi.org/10.1016/S1097-2765(00)80064-7

- Lucero, P., et al. (2000). Internal trehalose
  protects endocytosis from inhibition by ethanol
  in Saccharomyces cerevisiae.
  *Applied and Environmental Microbiology*,
  66, 4456-4461.
  https://doi.org/10.1128/AEM.66.10.4456-4461.2000

## 7. Detailed Citation and Reproducibility Records

- [Original data attribution](metadata/data_attribution.md)
- [Computational software citations](metadata/software_citations.md)
- [Scientific database citations](metadata/database_citations.md)
- [Supporting biological literature](metadata/biological_references.md)
- [Official R package citations](metadata/R_package_citations.txt)
- [Annotation database versions](metadata/annotation_database_versions.txt)
- [Software versions](metadata/software_versions.txt)
- [R session information](metadata/R_session_info.txt)
- [Conda environment](environment.yml)
- [Detailed Conda environment](environment_full.yml)

## 8. Acknowledgments

The author acknowledges the original researchers
responsible for generating and publicly sharing the
experimental data, as well as the developers and
contributors responsible for the computational tools
and scientific databases used throughout this project.

This repository represents an independent secondary
analysis. It does not claim ownership of the original
experimental data or third-party software.

Third-party data, software, and resources remain
subject to their respective licensing and reuse terms.
