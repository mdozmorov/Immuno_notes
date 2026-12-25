# Notes on Immunology-related tools and databases

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

Mostly cancer-related. Please [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

# Table of contents

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Pipelines](#pipelines)
- [Deconvolution](#deconvolution)
  - [Stand-alone tools](#stand-alone-tools)
  - [Web-based tools](#web-based-tools)
- [Immune markers](#immune-markers)
- [Purity](#purity)
- [Data folder](#data-folder)
- [Misc Notes](#misc-notes)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Pipelines

- <a name="airrflow">[nf-core/airrflow](https://github.com/nf-core/airrflow)</a> - an adaptive immune receptor repertoire (AIRR) analysis workflow, a wrapper around the Immcantation framework. B-cell and T-cell repertoire sequencing data, bulk (FASTQ) and single-cell (cellranger). QC, sequence assembly, VDJ annotation, clonal inference, reporting. Benchmarked on simulated and experimental (COVID) data against MiXCR. <details>
    <summary>Paper</summary>
    Gabernet, Gisela, Susanna Marquez, Robert Bjornson, Alexander Peltzer, Hailong Meng, Edel Aron, Noah Y. Lee, et al. “Nf-Core/Airrflow: An Adaptive Immune Receptor Repertoire Analysis Workflow Employing the Immcantation Framework.” PLOS Computational Biology 20, no. 7 (July 26, 2024): e1012265. https://doi.org/10.1371/journal.pcbi.1012265.
</details>

## Deconvolution

- Review of immune cell deconvolution methods from bulk RNA-seq data. Table 1 - list and links to deconvolution tools (TIminer, [xCell](#xcell), MCP-counter, [DeconRNASeq](#deconrnaseq), PERT, [CIBERSORT](#cibersort), [TIMER](#timer), EPIC, [quanTIseq](#quantiseq), deconf, ssKL, ssFrobenius, DSA, MMAD). Detailed description of each. <details>
    <summary>Paper</summary>
    Finotello, Francesca, and Zlatko Trajanoski. “Quantifying Tumor-Infiltrating Immune Cells from Transcriptomics Data.” Cancer Immunology, Immunotherapy 67, no. 7 (July 2018): 1031–40. https://doi.org/10.1007/s00262-018-2150-z.
</details>

- Benchmarking six cell type-specific differential expression analysis methods (CellDMC, CARseq, TOAST, LRCDE, CeDAR, and TCA), together with two classical methods, csSAM and DESeq2 (Table 1 - summary of methods). Evaluating the effect of baseline expression levels, sample sizes, cell type compositions, expression level alterations, technical noise, and biological dispersion - these parameters strongly affect performance. TOAST and LRCDE share the highest number of cell type-specific consensus differentially expressed genes. CARseq, TOAST, CellDMC, and TCA are the most reliable methods in terms of precision and sensitivity. <details>
    <summary>Paper</summary>
    Meng, Guanqun, Wen Tang, Emina Huang, Ziyi Li, and Hao Feng. “A Comprehensive Assessment of Cell Type-Specific Differential Expression Methods in Bulk Data.” Briefings in Bioinformatics 24, no. 1 (January 2023): bbac516. https://doi.org/10.1093/bib/bbac516.
</details>

- Deconvolution using methylation profiles. Reference-free and reference-based. Table 1 - overview of published methods. Description of Houseman algorithm, [CIBERSORT](#cibersort). Problems with reference signatures. SVA performs well. Methylation is highly tissue-specific. <details>
    <summary>Paper</summary>
    Teschendorff, Andrew E., and Shijie C. Zheng. “Cell-Type Deconvolution in Epigenome-Wide Association Studies: A Review and Recommendations.” Epigenomics 9, no. 5 (May 2017): 757–68. https://doi.org/10.2217/epi-2016-0153.
</details>

- Classical deconvolution paper, estimating cell proportions using cell signatures. [IRIS](#iris) cell signatures. Condition number, selection of biomarkers to minimize (improve) it. <details>
    <summary>Paper</summary>
    Abbas, Alexander R., Kristen Wolslegel, Dhaya Seshasayee, Zora Modrusan, and Hilary F. Clark. “Deconvolution of Blood Microarray Data Identifies Cellular Activation Patterns in Systemic Lupus Erythematosus.” PLoS ONE 4, no. 7 (July 1, 2009): e6098. https://doi.org/10.1371/journal.pone.0006098.
</details>

- Statistical derivation of deconvolution. <details>
    <summary>Paper</summary>
    Venet, D., F. Pecasse, C. Maenhaut, and H. Bersini. “Separation of Samples into Their Constituents Using Gene Expression Data.” Bioinformatics 17, suppl. 1 (June 2001): S279–87. https://doi.org/10.1093/bioinformatics/17.suppl_1.S279.
</details>

### Stand-alone tools

- <a name="mixture">[MIXTURE](https://github.com/elmerfer/MIXTURE.App)</a> - an R package and a Shiny app to deconvolve cell proportions. Based on Support Vector Regression with a noise-constrained recursive feature selection. Compared with ABBAS, [ABIS](#abis), [CIBERSORT](#cibersort), DTANGLE, it detects fewer cell types and avoids overestimation of noisy detections. <details>
    <summary>Paper</summary>
    Fernández, Elmer A., Yamil D. Mahmoud, Florencia Veigas, Darío Rocha, Matías Miranda, Joaquín Merlo, Mónica Balzarini, Hugo D. Lujan, Gabriel A. Rabinovich, and María Romina Girotti. “Unveiling the Immune Infiltrate Modulation in Cancer and Response to Immunotherapy by MIXTURE—an Enhanced Deconvolution Method.” Briefings in Bioinformatics 22, no. 4 (July 2021): bbaa317. https://doi.org/10.1093/bib/bbaa317.
</details>

- <a name="cdseq">[CDSeq](https://github.com/kkang7/CDSeq)</a> - complete deconvolution of cell proportions using bulk RNA-seq only, without prior knowledge of cell type-specific profiles, only the number of cell types is needed. Uses Latent Dirichlet Allocation, extended to account for gene length and differences in RNA per cell if cell sizes differ. Similar to deriving abstract but meaningful topics from text. Compared with [CIBERSORT](#cibersort) and csSAM using synthetic and experimental datasets with known proportions. MATLAB implementation. <details>
    <summary>Paper</summary>
    Kang, Kai, Qian Meng, Igor Shats, David M. Umbach, Melissa Li, Yuanyuan Li, Xiaoling Li, and Leping Li. “CDSeq: A Novel Complete Deconvolution Method for Dissecting Heterogeneous Samples Using Gene Expression Data.” PLOS Computational Biology 15, no. 12 (December 2, 2019): e1007510. https://doi.org/10.1371/journal.pcbi.1007510.
</details>

- <a name="immunedeconv">[immunedeconv](https://github.com/omnideconv/immunedeconv)</a> - an R package, a unified interface to immune deconvolution methods ([CIBERSORT](#cibersort), EPIC, [quanTIseq](#quantiseq), [TIMER](#timer), [xCell](#xcell), MCP-counter), and a review and benchmarking of 7 immune deconvolution tools. Table 1 - overview of deconvolution methods, Table 2 - recommendations for different immune cell types. Benchmarked on the mean expression of single cells mixed in known proportions. [Documentation](https://omnideconv.org/immunedeconv/). <details>
    <summary>Paper</summary>
    Sturm, Gregor, Francesca Finotello, Florent Petitprez, Jitao David Zhang, Jan Baumbach, Wolf H. Fridman, Markus List, and Tatsiana Aneichyk. “Comprehensive Evaluation of Transcriptome-Based Cell-Type Quantification Methods for Immuno-Oncology.” Bioinformatics 35, no. 14 (July 15, 2019): i436–45. https://doi.org/10.1093/bioinformatics/btz363.
</details>

- <a name="dwls">[DWLS](https://bitbucket.org/yuanlab/dwls/src/master/)</a> - dampened weighted least squares approach for cell-type deconvolution of bulk RNA-seq data from scRNA-seq-derived cell-type signatures. Accounts for average gene expression, down-weights lowly expressed genes in deconvolution. More accurate for rare cell types, compared with ν-support vector regression and quadratic programming, on 27 simulated bulk datasets and four real mouse datasets using the Mouse Cell Atlas for scRNA-seq signatures. Two performance evaluation metrics. R package. <details>
    <summary>Paper</summary>
    Tsoucas, Daphne, Rui Dong, Haide Chen, Qian Zhu, Guoji Guo, and Guo-Cheng Yuan. “Accurate Estimation of Cell-Type Composition from Gene Expression Data.” Nature Communications 10, no. 1 (July 5, 2019): 2975. https://doi.org/10.1038/s41467-019-10802-z.
</details>

- <a name="quantiseq">[quanTIseq](https://icbi.i-med.ac.at/software/quantiseq/doc/)</a> - quantifies the fractions of ten immune cell types from bulk RNA-seq data. Validated in blood and tumor samples using simulated, flow cytometry, and immunohistochemistry data. Applied to 8,000 tumor samples. [Signature matrix](data/quanTIseq). <details>
    <summary>Paper</summary>
    Finotello, Francesca, Clemens Mayer, Christina Plattner, Gerhard Laschober, Dietmar Rieder, Hubert Hackl, Anne Krogsdam, et al. “Molecular and Pharmacological Modulators of the Tumor Immune Contexture Revealed by Deconvolution of RNA-Seq Data.” Genome Medicine 11, no. 1 (May 24, 2019): 34. https://doi.org/10.1186/s13073-019-0638-6.
</details>

- <a name="linseed">[Linseed](https://github.com/ctlab/linseed)</a> - a mathematically elegant approach for cell type deconvolution when the number of cell types and cell signatures are unknown (Methods). Based on mutual linearity of cell type-specific genes. Mixed gene expression profiles form a simplex structure in the normalized sample-specific expression space, with corners representing normalized cell proportions. Implemented in R, Linseed (LINear Subspace identification for gene Expression Deconvolution) is a package that provides tools and an interface to explore gene expression datasets in linear space and perform complete gene expression deconvolution. <details>
    <summary>Paper</summary>
    Zaitsev, Konstantin, Monika Bambouskova, Amanda Swain, and Maxim N. Artyomov. “Complete Deconvolution of Cellular Mixtures Based on Linearity of Transcriptional Signatures.” Nature Communications 10, no. 1 (May 17, 2019): 2209. https://doi.org/10.1038/s41467-019-09990-5.
</details>

- <a name="music">[MuSiC](https://github.com/xuranw/MuSiC)</a> - a cell type deconvolution method that uses scRNA-seq data (pre-determined cell types) to deconvolve bulk RNA-seq data. Gene weighting to prioritize stable and reliably expressed genes to build cell signatures. Compared with [CIBERSORT](#cibersort), non-negative least squares (NNLS), and BSEQ-sc. <details>
    <summary>Paper</summary>
    Wang, Xuran, Jihwan Park, Katalin Susztak, Nancy R. Zhang, and Mingyao Li. “Bulk Tissue Cell Type Deconvolution with Multi-Subject Single-Cell Expression Reference.” Nature Communications 10, no. 1 (January 22, 2019): 380. https://doi.org/10.1038/s41467-018-08023-x.
</details>

- <a name="methylcibersort">[MethylCIBERSORT](https://zenodo.org/record/1298968)</a> - methylation-based cell type deconvolution, using the [CIBERSORT](#cibersort) model and reformatting methylation matrices for it. <details>
    <summary>Paper</summary>
    Chakravarthy, Ankur, Andrew Furness, Kroopa Joshi, Ehsan Ghorani, Kirsty Ford, Matthew J. Ward, Emma V. King, et al. “Pan-Cancer Deconvolution of Tumour Composition Using DNA Methylation.” Nature Communications 9, no. 1 (August 13, 2018): 3220. https://doi.org/10.1038/s41467-018-05570-1.
</details>

- <a name="immquant">[ImmQuant](http://csgi.tau.ac.il/ImmQuant/download.html)</a> - deconvolution of human/mouse gene expression, output - immune cell proportions. Run as `java -jar ImmQuant.jar`. [Reference data](data/ImmQuant). <details>
    <summary>Paper</summary>
    Frishberg, Amit, Avital Brodt, Yael Steuerman, and Irit Gat-Viks. “ImmQuant: A User-Friendly Tool for Inferring Immune Cell-Type Composition from Gene-Expression Data.” Bioinformatics 32, no. 24 (December 15, 2016): 3842–43. https://doi.org/10.1093/bioinformatics/btw535.
</details>

- <a name="deconrnaseq">[DeconRNASeq](https://bioconductor.org/packages/3.23/bioc/html/DeconRNASeq.html)</a> - deconvolution of RNA-seq datasets into cell proportions using cell signatures. Non-negative decomposition algorithm (X = AS) solved using quadratic programming. Removed from Bioconductor as of release 3.24; the link is to the last available version. <details>
    <summary>Paper</summary>
    Gong, Ting, and Joseph D. Szustakowski. “DeconRNASeq: A Statistical Framework for Deconvolution of Heterogeneous Tissue Samples Based on mRNA-Seq Data.” Bioinformatics 29, no. 8 (April 15, 2013): 1083–85. https://doi.org/10.1093/bioinformatics/btt090.
</details>

### Web-based tools

- <a name="sctime">[scTIME portal](http://sctime.sklehabc.com/unicellular/home)</a> - Single-cell pan-cancer Tumor-Immune Microenvironments database and analysis portal. Improved cell type classification, ligand-receptor network, correlating gene expression and immune cell fractions, visualization. <details>
    <summary>Paper</summary>
    Hong, Fang, Qianqian Meng, Weiyu Zhang, Ruiqin Zheng, Xiaoyun Li, Tao Cheng, Deqing Hu, and Xin Gao. “Single-Cell Analysis of the Pan-Cancer Immune Microenvironment and scTIME Portal.” Cancer Immunology Research 9, no. 8 (August 2021): 939–51. https://doi.org/10.1158/2326-6066.CIR-20-1026.
</details>

- <a name="cibersortx">[CIBERSORTx](https://cibersortx.stanford.edu/)</a> - cell type deconvolution of bulk RNA-seq using scRNA-seq signatures (minimizing batch effect). Extends the original [CIBERSORT](#cibersort). Robust to platform-specific variation. <details>
    <summary>Paper</summary>
    Newman, Aaron M., Chloé B. Steen, Chih Long Liu, Andrew J. Gentles, Aadel A. Chaudhuri, Florian Scherer, Michael S. Khodadoust, et al. “Determining Cell Type Abundance and Expression from Bulk Tissues with Digital Cytometry.” Nature Biotechnology 37, no. 7 (July 2019): 773–82. https://doi.org/10.1038/s41587-019-0114-2.
</details>

- <a name="abis">[ABIS](https://giannimonaco.shinyapps.io/ABIS/)</a> - ABsolute Immune Signal (ABIS) deconvolution of PBMC transcriptomic data, a Shiny app and [local installation](https://github.com/giannimonaco/ABIS). Expression signatures of 29 immune subsets (FACS sorted). Modules of co-expressed, housekeeping genes (Table S3). Their robust normalization method (RLM) is better suited for normalizing heterogeneous cell populations. RNA-seq (ABIS-seq, 1296 genes) and microarray (ABIS-microarray, 819 genes) deconvolution panels. Outperforms five other methods (LM, non-negative LM, RLM, QP, [CIBERSORT](#cibersort)). [TPM download](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011). <details>
    <summary>Paper</summary>
    Monaco, Gianni, Bernett Lee, Weili Xu, Seri Mustafah, You Yi Hwang, Christophe Carré, Nicolas Burdin, et al. “RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types.” Cell Reports 26, no. 6 (February 2019): 1627-1640.e7. https://doi.org/10.1016/j.celrep.2019.01.041.
</details>

- <a name="xcell">[xCell](https://xcell.ucsf.edu/)</a> - bulk gene expression deconvolution into 64 immune and stromal cell types. Cell signatures (6573 genes) were generated from 1822 pure human cell type transcriptomes (six sources). Single-sample GSEA, spillover compensation between closely related cell types. Precalculated xCell scores are available for 9947 samples from TCGA and TARGET. Input - any length-normalized gene expression (FPKM, TPM, RSEM). [Additional files](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-017-1349-1#Sec24) include gene signatures, TCGA/TARGET xCell scores. <details>
    <summary>Paper</summary>
    Aran, Dvir, Zicheng Hu, and Atul J. Butte. “xCell: Digitally Portraying the Tissue Cellular Heterogeneity Landscape.” Genome Biology 18, no. 1 (November 15, 2017): 220. https://doi.org/10.1186/s13059-017-1349-1.
</details>

- <a name="timer">[TIMER](https://cistrome.shinyapps.io/timer/)</a> - immune cell-oriented exploration of TCGA cancers. A comprehensive resource for the systematic analysis of immune infiltrates across diverse cancer types. Explores the abundances of six immune infiltrates (B cells, CD4+ T cells, CD8+ T cells, neutrophils, macrophages, and dendritic cells) with gene expression, survival, mutations, copy number variants and more. Six analysis modules: gene correlation with immune cell proportions, immune proportions and survival, and mutations, and somatic copy number alterations, simple boxplot expression of a gene across all cancer/normal samples, correlation between two genes adjusted for tumor purity or age, deconvolution of user-provided gene expression, estimation of immune proportions in all TCGA samples. [Video tutorial](https://youtu.be/94v8XboCrXU). <details>
    <summary>Paper</summary>
    Li, Taiwen, Jingyu Fan, Binbin Wang, Nicole Traugh, Qianming Chen, Jun S. Liu, Bo Li, and X. Shirley Liu. “TIMER: A Web Server for Comprehensive Analysis of Tumor-Infiltrating Immune Cells.” Cancer Research 77, no. 21 (November 1, 2017): e108–10. https://doi.org/10.1158/0008-5472.CAN-17-0307.
</details>

- <a name="tcia">[TCIA](https://tcia.at/)</a> - The Cancer Immunome Atlas. Immunophenograms, cell type fraction table of TCGA samples. Survival analysis based on immune cell signatures. All analyses are on TCGA data. <details>
    <summary>Paper</summary>
    Charoentong, Pornpimol, Francesca Finotello, Mihaela Angelova, Clemens Mayer, Mirjana Efremova, Dietmar Rieder, Hubert Hackl, and Zlatko Trajanoski. “Pan-Cancer Immunogenomic Analyses Reveal Genotype-Immunophenotype Relationships and Predictors of Response to Checkpoint Blockade.” Cell Reports 18, no. 1 (January 2017): 248–62. https://doi.org/10.1016/j.celrep.2016.12.019.
</details>

- <a name="cibersort">[CIBERSORT](https://cibersortx.stanford.edu/)</a> - cell type identification. Support Vector Regression. Excellent methods description. Non-log-linear space. p-value for the overall goodness of deconvolution (H0 - no cell types are present in a given gene expression profile), also Pearson and RMSE for estimating goodness of fit. References to datasets for benchmarking. Extended by [CIBERSORTx](#cibersortx). <details>
    <summary>Paper</summary>
    Newman, Aaron M., Chih Long Liu, Michael R. Green, Andrew J. Gentles, Weiguo Feng, Yue Xu, Chuong D. Hoang, Maximilian Diehn, and Ash A. Alizadeh. “Robust Enumeration of Cell Subsets from Tissue Expression Profiles.” Nature Methods 12, no. 5 (May 2015): 453–57. https://doi.org/10.1038/nmeth.3337.
</details>

## Immune markers

- <a name="hla-tutorial">[HLA analysis tutorial](https://github.com/immunogenomics/HLA_analyses_tutorial)</a> - an introduction to the MHC locus structure (three subclasses), location and structure of HLA genes. [International Immunogenomics database](https://www.ebi.ac.uk/ipd/imgt/hla/), HLA 4-field nomenclature. Available HLA imputation panels (Table 2, SNP2HLA, HLA-TAPAS, HIBAG, HLAIMP), a new multi-ancestry reference panel (admixed African, East Asian, European, and Latino populations). Imputation recommendations, from per-individual and per-variant QC to tools (SNP2HLA, [Michigan Imputation Server](https://imputationserver.sph.umich.edu/index.html#!)). Association tests between HLA genotype and human traits. <details>
    <summary>Paper</summary>
    Sakaue, Saori, Saisriram Gurajala, Michelle Curtis, Yang Luo, Wanson Choi, Kazuyoshi Ishigaki, Joyce B. Kang, et al. “Tutorial: A Statistical Genetics Guide to Identifying HLA Alleles Driving Complex Disease.” Nature Protocols 18, no. 9 (September 2023): 2625–41. https://doi.org/10.1038/s41596-023-00853-4.
</details>

- The cytotoxic gene list consists of 12 genes that translate to effector cytotoxic proteins (GZMA, GZMB, GZMH, GZMK, GZMM, GNLY, PRF1, and FASLG) and well-described cytotoxic T cell activation markers (IFNG, TNF, IL2R, and IL2). <details>
    <summary>Paper</summary>
    Wu, Sunny Z., Ghamdan Al-Eryani, Daniel Lee Roden, Simon Junankar, Kate Harvey, Alma Andersson, Aatish Thennavan, et al. “A Single-Cell and Spatially Resolved Atlas of Human Breast Cancers.” Nature Genetics 53, no. 9 (September 2021): 1334–47. https://doi.org/10.1038/s41588-021-00911-1.
</details>

- <a name="dice">[Database of Immune Cell Expression (DICE)](https://dice-database.org/)</a> - cis-interactome project, promoter-interacting eQTLs in five immune cell types, their target genes. H3K27ac HiChIP and promoter-capture Hi-C data (FitHiChIP analysis, two background models). Many eQTLs are long-distance (median distance 120-235kb, better captured by HiChIP), significantly enriched for disease-associated variants. \~40% of promoters interact with other promoters. [Supplementary tables](https://www.nature.com/articles/s41588-020-00745-3#Sec30) - hg19 genomic coordinates of H3K27ac in different cell types, summary of promoter interactions (H3K27ac HiChIP), promoter-interacting eQTLs (pieQTLs) in different cell types. [GitHub](https://github.com/ay-lab/pieQTL_NG). <details>
    <summary>Paper</summary>
    Chandra, Vivek, Sourya Bhattacharyya, Benjamin J. Schmiedel, Ariel Madrigal, Cristian Gonzalez-Colin, Stephanie Fotsing, Austin Crinklaw, et al. “Promoter-Interacting Expression Quantitative Trait Loci Are Enriched for Functional Genetic Variants.” Nature Genetics 53, no. 1 (January 2021): 110–19. https://doi.org/10.1038/s41588-020-00745-3.<br>
    Schmiedel, Benjamin J., Divya Singh, Ariel Madrigal, Alan G. Valdovino-Gonzalez, Brandie M. White, Jose Zapardiel-Gonzalo, Brendan Ha, et al. “Impact of Genetic Polymorphisms on Human Immune Cell Gene Expression.” Cell 175, no. 6 (November 2018): 1701-1715.e16. https://doi.org/10.1016/j.cell.2018.10.022.
</details>

- Tumor-associated macrophage (TAM) gene signature (Breast and Endometrial cancers), associated with poor clinical outcome. SIGLEC1 and CCL8 are markers of TAMs. [Supplementary material](https://www.cell.com/cancer-cell/fulltext/S1535-6108(19)30104-7#supplementaryMaterial), Table S1 - Differentially expressed genes between normal monocytes (Mo) and tumor-educated monocytes (TEMo). Table S2 - Genes between TAMs and residential macrophages (RMs), M1 and M2 macrophage signatures. Table S3 - immune, TAM, macrophage gene lists. <details>
    <summary>Paper</summary>
    Cassetta, Luca, Stamatina Fragkogianni, Andrew H. Sims, Agnieszka Swierczak, Lesley M. Forrester, Hui Zhang, Daniel Y. H. Soong, et al. “Human Tumor-Associated Macrophage and Monocyte Transcriptional Landscapes Reveal Cancer-Specific Reprogramming, Biomarkers, and Therapeutic Targets.” Cancer Cell 35, no. 4 (April 2019): 588-602.e10. https://doi.org/10.1016/j.ccell.2019.02.009.
</details>

- <a name="haemopedia">[Haemopedia](https://www.haemosphere.org)</a> - a database of blood cell gene expression profiles from human (12 types) and mouse (57 types) hematopoietic cells. Includes Immgen and other studies. [Search](https://www.haemosphere.org/searches) for gene expression profiles, correlated genes. Connects cells into a hierarchy using minimum spanning trees. [Download](https://www.haemosphere.org/datasets/show). <details>
    <summary>Paper</summary>
    Choi, Jarny, Tracey M. Baldwin, Mae Wong, Jessica E. Bolden, Kirsten A. Fairfax, Erin C. Lucas, Rebecca Cole, et al. “Haemopedia RNA-Seq: A Database of Gene Expression during Haematopoiesis in Mice and Humans.” Nucleic Acids Research 47, no. D1 (January 8, 2019): D780–85. https://doi.org/10.1093/nar/gky1020.<br>
    Graaf, Carolyn A. de, Jarny Choi, Tracey M. Baldwin, Jessica E. Bolden, Kirsten A. Fairfax, Aaron J. Robinson, Christine Biben, et al. “Haemopedia: An Expression Atlas of Murine Hematopoietic Cells.” Stem Cell Reports 7, no. 3 (September 2016): 571–82. https://doi.org/10.1016/j.stemcr.2016.07.007.
</details>

- <a name="10kimmunomes">[10K immunomes project](https://10kimmunomes.org/)</a> - immunology reference dataset from 83 studies, 10 data types (CyTOF, proteomics, gene expression, others). Formatted (standard units of measurement) and normalized (batch-corrected, ComBat) data for visualization and download. <details>
    <summary>Paper</summary>
    Zalocusky, Kelly A., Matthew J. Kan, Zicheng Hu, Patrick Dunn, Elizabeth Thomson, Jeffrey Wiser, Sanchita Bhattacharya, and Atul J. Butte. “The 10,000 Immunomes Project: Building a Resource for Human Immunology.” Cell Reports 25, no. 2 (October 2018): 513-522.e3. https://doi.org/10.1016/j.celrep.2018.09.021.
</details>

- Markers used to type cells: NCAM1, NCR1, NKG2 (NK-cells), GNLY, PFN1, GZMA, GZMB, GZMM, GZMH (cytotoxic T, NK), FOXP3, CTLA4, TIGIT, TNFRSF4, LAG3, PDCD1 (Exhausted T cell, T-regulatory Cell), CD8, CD3, CD4 (T cells), IL7R (Naive T cells), CD19 (B cells), ENPP3, KIT (Mast cells), IL3RA, LILRA4 (plasmacytoid DC), HLA-DR, FCGR3A, CD68, ANPEP, ITGAX, CD14, ITGAM, CD33 (Monocytic Lineage). <details>
    <summary>Paper</summary>
    Azizi, Elham, Ambrose J. Carr, George Plitas, Andrew E. Cornish, Catherine Konopacki, Sandhya Prabhakaran, Juozas Nainys, et al. “Single-Cell Map of Diverse Immune Phenotypes in the Breast Tumor Microenvironment.” Cell 174, no. 5 (August 2018): 1293-1308.e36. https://doi.org/10.1016/j.cell.2018.05.060.
</details>

- **T cell signature**: CD8A, CCL2, CCL3, CCL4, CXCL9, CXCL10, ICOS, GZMK, IRF1, HLA-DMA, HLA-DMB, HLA-DOA, and HLA-DOB. **CTNNB1 score**: mean expression of TCF1, TCF12, MYC, EFNB3, VEGFA, and APC2, to be correlated with CD8b expression. <details>
    <summary>Paper</summary>
    Spranger, Stefani, Jason J. Luke, Riyue Bao, Yuanyuan Zha, Kyle M. Hernandez, Yan Li, Alexander P. Gajewski, Jorge Andrade, and Thomas F. Gajewski. “Density of Immunogenic Antigens Does Not Explain the Presence or Absence of the T-Cell–Inflamed Tumor Microenvironment in Melanoma.” Proceedings of the National Academy of Sciences 113, no. 48 (November 29, 2016): E7759–68. https://doi.org/10.1073/pnas.1609376113.
</details>

- <a name="63_immune_cells">[63_immune_cells](https://github.com/mdozmorov/63_immune_cells)</a> - gene expression profiles (RNA-seq) of 63 samples from 13 subsets of human T and B lymphocytes. <details>
    <summary>Paper</summary>
    Bonnal, Raoul J. P., Valeria Ranzani, Alberto Arrigoni, Serena Curti, Ilaria Panzeri, Paola Gruarin, Sergio Abrignani, Grazisa Rossetti, and Massimiliano Pagani. “De Novo Transcriptome Profiling of Highly Purified Human Lymphocytes Primary Cells.” Scientific Data 2, no. 1 (September 29, 2015): 150051. https://doi.org/10.1038/sdata.2015.51.
</details>

- <a name="optitype">[OptiType](https://github.com/FRED-2/OptiType)</a> - an HLA genotyping algorithm for any sequencing data. Based on integer linear programming. Based on the assumption that the correct HLA genotype explains the highest number of mapped reads. Reads are mapped against an HLA allele reference, a binary matrix records which alleles each read aligns to with the fewest mismatches, and an integer linear program maximizes the number of mapped reads that can be explained by the predicted genotype. 97% accuracy. Other tools - HLAminer, seq2HLA, ATHLATES, HLAforest. Python implementation. <details>
    <summary>Paper</summary>
    Szolek, András, Benjamin Schubert, Christopher Mohr, Marc Sturm, Magdalena Feldhahn, and Oliver Kohlbacher. “OptiType: Precision HLA Typing from Next-Generation Sequencing Data.” Bioinformatics 30, no. 23 (December 1, 2014): 3310–16. https://doi.org/10.1093/bioinformatics/btu548.
</details>

## Purity

- <a name="isopurer">[ISOpureR](https://cran.r-project.org/web/packages/ISOpureR/index.html)</a> - deconvolution of tumor profiles to purify tumor samples. Regression-based, uses purified tumor profile to estimate the proportion of tumor samples. Discussion of overfitting due to overparametrization. <details>
    <summary>Paper</summary>
    Anghel, Catalina V., Gerald Quon, Syed Haider, Francis Nguyen, Amit G. Deshwar, Quaid D. Morris, and Paul C. Boutros. “ISOpureR: An R Implementation of a Computational Purification Algorithm of Mixed Tumour Profiles.” BMC Bioinformatics 16, no. 1 (May 14, 2015): 156. https://doi.org/10.1186/s12859-015-0597-x.<br>
    Quon, Gerald, Syed Haider, Amit G. Deshwar, Ang Cui, Paul C. Boutros, and Quaid Morris. “Computational Purification of Individual Tumor Gene Expression Profiles Leads to Significant Improvements in Prognostic Prediction.” Genome Medicine 5, no. 3 (March 28, 2013): 29. https://doi.org/10.1186/gm433.
</details>

- <a name="estimate">[ESTIMATE](https://bioinformatics.mdanderson.org/estimate/rpackage.html)</a> - tumor-stroma purity detection. Two signatures, 141 stromal and 141 immune genes. Single-sample GSEA. ESTIMATE score as a combination of immune and stromal scores. R package. <details>
    <summary>Paper</summary>
    Yoshihara, Kosuke, Maria Shahmoradgoli, Emmanuel Martínez, Rahulsimham Vegesna, Hoon Kim, Wandaliz Torres-Garcia, Victor Treviño, et al. “Inferring Tumour Purity and Stromal and Immune Cell Admixture from Expression Data.” Nature Communications 4, no. 1 (October 11, 2013): 2612. https://doi.org/10.1038/ncomms3612.
</details>

- <a name="purityest">[PurityEst](https://odin.mdacc.tmc.edu/~xsu1/PurityEst.html)</a> - proportion of somatic mutations, averaged across all chromosomes, to estimate tumor purity. <details>
    <summary>Paper</summary>
    Su, Xiaoping, Li Zhang, Jianping Zhang, Funda Meric-Bernstam, and John N. Weinstein. “PurityEst: Estimating Purity of Human Tumor Samples Using Next-Generation Sequencing Data.” Bioinformatics 28, no. 17 (September 1, 2012): 2265–66. https://doi.org/10.1093/bioinformatics/bts365.
</details>

- <a name="absolute">[ABSOLUTE](http://archive.broadinstitute.org/cancer/cga/ABSOLUTE)</a> - infers tumor purity, ploidy from SNPs, CNVs. Also detects subclonal heterogeneity. <details>
    <summary>Paper</summary>
    Carter, Scott L., Kristian Cibulskis, Elena Helman, Aaron McKenna, Hui Shen, Travis Zack, Peter W. Laird, et al. “Absolute Quantification of Somatic DNA Alterations in Human Cancer.” Nature Biotechnology 30, no. 5 (May 2012): 413–21. https://doi.org/10.1038/nbt.2203.
</details>

## [Data folder](data)

- [quanTIseq](data/quanTIseq) - data from [quanTIseq](#quantiseq).
    - `223180-4.xlsx` - Immune cell signatures, 170 genes x 10 immune cell types. [Source](https://www.biorxiv.org/highwire/filestream/68173/field_highwire_adjunct_files/3/223180-4.xlsx)

- <a name="brca">[BRCA](data/BRCA)</a> - scRNA-seq of immune cells in BRCA. inDrop single-cell technology. SEQC processing pipeline, Biscuit Bayesian clustering and normalization that removes confounding technical effects. Heterogeneity of immune cell composition, clusters of immune cell subpopulations, covariance among them. [Supplementary material](https://www.biorxiv.org/content/early/2017/11/25/221994.figures-only) (file names and table numbers follow the preprint). <details>
    <summary>Paper</summary>
    Azizi, Elham, Ambrose J. Carr, George Plitas, Andrew E. Cornish, Catherine Konopacki, Sandhya Prabhakaran, Juozas Nainys, et al. “Single-Cell Map of Diverse Immune Phenotypes in the Breast Tumor Microenvironment.” Cell 174, no. 5 (August 2018): 1293-1308.e36. https://doi.org/10.1016/j.cell.2018.05.060.
    </details>

    - `221994-2.xlsx` - Table S2. Annotations of clusters inferred in full breast immune atlas (across all patients and tissues) and their proportions across tissues and patients.
    - `221994-3.xlsx` - Table S3. List of differentially expressed genes in clusters listed in Table S2 (sheet 1); the subset of differentially expressed immune-related genes (sheet 2).
    - `221994-4.xlsx` - Table S4. List of gene signatures (sources listed in STAR Methods)

- [TIMER](data/TIMER) - data from [TIMER](#timer).
    - `ImmuneEstimation.xlsx` - Proportions of six immune cell types in all TCGA samples, downloaded from "Estimates" tab at TIMER web site https://cistrome.shinyapps.io/timer/

- [ImmQuant](data/ImmQuant) - log2-scaled reference data files from [ImmQuant](#immquant). <details>
    <summary>Paper</summary>
    Novershtern, Noa, Aravind Subramanian, Lee N. Lawton, Raymond H. Mak, W. Nicholas Haining, Marie E. McConkey, Naomi Habib, et al. “Densely Interconnected Transcriptional Circuits Control Cell States in Human Hematopoiesis.” Cell 144, no. 2 (January 2011): 296–309. https://doi.org/10.1016/j.cell.2011.01.004.<br>
    Heng, Tracy S. P., Michio W. Painter, and The Immunological Genome Project Consortium. “The Immunological Genome Project: Networks of Gene Expression in Immune Cells.” Nature Immunology 9, no. 10 (October 2008): 1091–94. https://doi.org/10.1038/ni1008-1091.
    </details>

    - `ImmGen.txt` - mouse reference data ([ImmGen](https://doi.org/10.1038/ni1008-1091))
    - `DMAP.txt` - human reference data ([DMAP](https://doi.org/10.1016/j.cell.2011.01.004))
    - `IRIS.txt` - human reference data ([IRIS](#iris))

- [Cibersoft](data/Cibersoft) - data from [CIBERSORT](#cibersort).
    - `LM22.txt` - 547 genes X 22 immune cell types matrix of cell type-specific gene signatures

- [ESTIMATE](data/ESTIMATE) - [supplementary data](https://www.nature.com/articles/ncomms3612#supplementary-information) from [ESTIMATE](#estimate).
    - `ncomms3612-s2.xlsx` - A gene list of stromal and immune signatures
    - `ncomms3612-s3.xlsx` - A list of stromal, immune, and ESTIMATE scores in TCGA data sets. All cancers, all gene expression platforms.

- [immune_cell_signature_genes](https://github.com/caleblareau/immune_cell_signature_genes) - Repository for signature genes from Immune Cell Atlas. Also, R code for [Exploratory data analysis of SCSig collection: Signatures of Single Cell Identities](https://gist.github.com/mdozmorov/50aabcb6f5ada0d9068de3f0904b45f7#file-scsig-collection-eda), by Caleb Lareau.

- `Hong_et_al_2021_TableS2.xlsx` - T/NK and macrophage marker genes, all cell types (clusters) marker genes. From the [scTIME portal](#sctime) paper.

- `29_signatures.xlsx` - Well-Conditioned Signature Matrices for RNA-Seq (ABIS-Seq) and Microarray (ABIS-Microarray) Deconvolution. [Table S5](https://www.cell.com/cell-reports/fulltext/S2211-1247(19)30059-2#secsectitle0260). From [ABIS](#abis).

- `Immune_signatures.xlsx` - List of gene signatures for "Treg", "CD8 T Cell Activation", "Anti-inflammatory", "Anergy", "Pro inflammatory", "Lipid mediators", "Glycolysis", "TCA cycle", "Pentose Phosphate Pathway", "Glycogen Metabolism", "Glucose Deprivation", "M1 Macrophage Polarization", "M2 Macrophage Polarization", "Cytolytics effector pathway", "Type I Interferon response", "Type II Interferon Response", "Hypoxia/HIF regulated", "TCell Terminal Differentiation", "G1/S", "G2/M". Sheets 2 and 3 - macrophage M1 and M2 (suppressive) signatures. Table S4 from the [BRCA](#brca) paper.

- `TCGA_immune_classification.xlsx` - PanImmune Feature Matrix of Immune Characteristics. TCGA sample IDs, clinical characteristics, scores for key immune characteristics, six immune signatures, individual cell types. [Table S1](https://www.cell.com/cms/10.1016/j.immuni.2018.03.023/attachment/49497a4e-cf22-46fe-b33e-27b91efae222/mmc2.xlsx). <details>
    <summary>Paper</summary>
    Thorsson, Vésteinn, David L. Gibbs, Scott D. Brown, Denise Wolf, Dante S. Bortone, Tai-Hsien Ou Yang, Eduard Porta-Pardo, et al. “The Immune Landscape of Cancer.” Immunity 48, no. 4 (April 2018): 812-830.e14. https://doi.org/10.1016/j.immuni.2018.03.023.
</details>

- `EINAV_INTERFERON_SIGNATURE_IN_CANCER.txt` - A gene expression signature found in a subset of cancer patients suggestive of a deregulated immune or inflammatory response. [Source](http://software.broadinstitute.org/gsea/msigdb/geneset_page.jsp?geneSetName=EINAV_INTERFERON_SIGNATURE_IN_CANCER). <details>
    <summary>Paper</summary>
    Einav, Uri, Yuval Tabach, Gad Getz, Assif Yitzhaky, Ugur Ozbek, Ninette Amariglio, Shai Izraeli, Gideon Rechavi, and Eytan Domany. “Gene Expression Analysis Reveals a Strong Signature of an Interferon-Induced Pathway in Childhood Lymphoblastic Leukemia as Well as in Breast and Ovarian Cancer.” Oncogene 24, no. 42 (September 22, 2005): 6367–75. https://doi.org/10.1038/sj.onc.1208797.
</details>

- <a name="iris">`IRIS.xlsx`</a> - Gene signatures of six immune cell types (T-cells, NK cells, B cells, monocytes and macrophages, dendritic cells, neutrophils), microarray data. Latest gene expression data for twelve cell types, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22886. [Table S1](https://www.nature.com/articles/6364173#supplementary-information). <details>
    <summary>Paper</summary>
    Abbas, A. R., D. Baldwin, Y. Ma, W. Ouyang, A. Gurney, F. Martin, S. Fong, et al. “Immune Response in Silico (IRIS): Immune-Specific Genes Identified from a Compendium of Microarray Expression Data.” Genes & Immunity 6, no. 4 (June 2005): 319–31. https://doi.org/10.1038/sj.gene.6364173.
</details>

## Misc Notes

- <a name="immuneatlas">[Immuneatlas.org](https://immuneatlas.org/#/)</a> - differences in immune cell composition and immune responses between humans, mice, and non-human primates. Example - mice have ~10 times fewer neutrophils than all primates, and ~10 times more B cells. [Data](https://flowrepository.org/id/FR-FCM-Z2ZY). <details>
    <summary>Paper</summary>
    Bjornson-Hooper, Zachary B., Gabriela K. Fragiadakis, Matthew H. Spitzer, Han Chen, Deepthi Madhireddy, Kevin Hu, Kelly Lundsten, David R. McIlwain, and Garry P. Nolan. “A Comprehensive Atlas of Immunological Differences Between Humans, Mice, and Non-Human Primates.” Frontiers in Immunology 13 (March 11, 2022): 867015. https://doi.org/10.3389/fimmu.2022.867015.
</details>
