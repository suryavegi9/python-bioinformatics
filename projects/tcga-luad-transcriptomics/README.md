# Differential gene expression in TCGA lung adenocarcinoma

This project compares RNA-seq gene expression in primary lung adenocarcinoma and solid tissue normal samples from the same TCGA-LUAD patients. The matched comparison asks which genes differ between the two tissues after accounting for differences between patients.

## Results overview

The primary analysis used 58 matched tumor–normal pairs. Of 24,318 genes with a BH-adjusted P value, 17,663 met FDR < 0.05 (8,837 higher and 8,826 lower in tumor). Applying an additional descriptive filter of absolute log2 fold change ≥ 1 gave 6,607 genes (2,791 higher and 3,816 lower in tumor). The primary result uses the FDR threshold alone, and the descriptive filter leaves the tests and adjusted P values unchanged. [Primary results](results/de/paired_primary.tsv)

![Matched PCA showing tumor and normal samples connected within each patient pair](results/figures/pca_paired.png)

*Matched PCA of 116 samples. Lines connect the two samples from each patient.*

![Volcano plot of tumor versus normal log2 fold changes and BH-adjusted P values](results/figures/volcano.png)

*Volcano plot of the paired comparison. The dashed horizontal line marks FDR = 0.05.*

## Dataset and sample selection

The input is a fixed set of 601 open-access STAR count files from the NCI Genomic Data Commons (GDC). The GDC workflow used the GRCh38 reference with GENCODE v36 gene annotation. The files contain unstranded and both stranded count columns. The workflow matches each file to the original sample sheet and checks its name, size and MD5 checksum against a saved GDC record. The count matrices retain the versioned Ensembl gene IDs and contain 60,660 rows. [GDC RNA-seq workflow](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/)

| Step | Files | Primary tumors | Normals | Recurrent tumors |
| --- | ---: | ---: | ---: | ---: |
| Downloaded | 601 | 540 | 59 | 2 |
| After recurrent tumor exclusion | 599 | 540 | 59 | 0 |
| After FFPE exclusion | 587 | 528 | 59 | 0 |
| After aliquot selection | 576 | 517 | 59 | 0 |
| Matched analysis | 116 | 58 | 58 | 0 |

The curated cohort represents 518 patients. Of these, 58 had both tissues, 459 had only a primary tumor, and one had only normal tissue. The two recurrent tumors were outside the comparison. The 12 formalin-fixed, paraffin-embedded (FFPE) tumors were excluded from the main cohort to reduce differences in tissue processing. The sample sheet marks 83 curated tumors as embedded in optimal cutting temperature compound (OCT). Preservation is listed as `Unknown` for both tissues in all 58 matched pairs.

After the first two exclusions, 11 sample IDs each had two distinct RNA aliquots. Pearson correlations of log(1 + unstranded count) across all genes ranged from 0.9286 to 0.9717. The GDC aliquot barcodes show that one file in each duplicate group came from plate A278. [TCGA barcode guide](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)

### STAR assignment and strand checks

For each counting mode, the assignment fraction was calculated as the sum of gene counts divided by the sum of those counts and the four STAR summary categories (`N_unmapped`, `N_multimapping`, `N_noFeature` and `N_ambiguous`). The denominator agreed across all three modes for each file. The audit also reports assignment among uniquely mapped units and the four summary counts. The stranded split was measured as the number assigned in `stranded_first` divided by the sum assigned in the two stranded columns. The split and `N_ambiguous` help diagnose strand preference. [STAR GeneCounts manual](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf) · [GDC strandedness guidance](https://gdc.cancer.gov/about-gdc/gdc-faqs?categories=%5B%22Analyze+Data%22%5D)

Among the 11 duplicate groups, A278 unstranded assignment was 27.1–51.8%, compared with 73.6–78.7% in the other aliquots. Only 4.4–5.2% of A278 stranded assignments were in `stranded_first`. The `stranded_second` counts recovered 0.9–1.6 percentage points relative to unstranded counting, so the assignment gap persisted even in the better-performing orientation. The A278 aliquots had higher median fractions of unmapped (17.2% versus 2.7%), multimapping (18.6% versus 7.2%) and `N_noFeature` counts (13.6% versus 4.0%). Strand preference can be inferred from these profiles. The library protocol and the reason for the remaining assignment gap are unresolved.

The primary rule ranks eligible aliquots from the same sample by unstranded assignment fraction, then by gene-assigned count and file UUID to break ties. All 11 alternative aliquots ranked above A278. One other A278 tumor had no eligible duplicate and remained in the curated QC set. It had no paired normal. The 116 matched libraries had balanced strand counts. Their `stranded_first` fractions ranged from 49.88% to 50.33%, and unstranded counting assigned more reads than either stranded column for every matched library. The matched models therefore use unstranded counts throughout, including the sensitivity refits.

## Quality control and statistical analysis

Library size is the total unstranded count assigned to genes, excluding the four STAR summary rows. Median library sizes in the curated cohort were 45.2 million for tumors and 34.4 million for normals. For the full-cohort expression distributions and PCA, counts were divided by median-ratio size factors and displayed on a log2(count + 1) scale. After scaling, the sample median 90th-percentile log counts were 10.47 for tumors and 10.52 for normals. Paired PCA used a variance-stabilizing transformation from the fitted DESeq2 object. Each PCA used the 500 genes with the largest variance in that cohort. Lines in the paired PCA connect samples from the same patient.

The technical assessment used aliquot plate and center, tissue source site, preservation label, library size, assignment fraction and strand balance. For each variable, the QC table reports the change in residual variation in the first five PCs after tissue, with patient included as well in the paired comparison. These are descriptive associations. Sparse plate groups and missing processing information limit their interpretation. All paired samples had aliquot center 07, and 41 of 58 pairs shared a plate. The paired design accounts for patient-level factors shared by the two samples, including tissue source site.

Inference used only the 58 complete patient pairs, with one tumor and one normal per patient. DESeq2 modelled raw integer counts with `~ case_id + tissue_type`, median-ratio size factors and a Wald test for tumor versus normal. The model allows patient-specific expression baselines and estimates a common tissue effect for each gene. Positive log2 fold changes indicate higher expression in the tumor samples. A gene needed at least 10 counts in at least 10% of the libraries, rounded up (12 of 116 in the main fit). This removes rows with too little signal for the model while allowing genes expressed primarily in one tissue to pass. DESeq2 then applied independent filtering and Benjamini–Hochberg correction. The project uses adjusted P < 0.05 without a separate fold-change cutoff. Automatic replacement of extreme counts was disabled. Genes flagged by the coefficient optimizer were retried with a limit of 1,000 iterations, using their original dispersion estimates. The full-rank design used 59 coefficients and had 57 residual degrees of freedom. [DESeq2 paper](https://doi.org/10.1186/s13059-014-0550-8) · [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

The volcano plot uses adjusted P values and unshrunk log2 fold changes. The MA plot shows log2 fold changes against mean normalized counts. Genes with a finite fold-change estimate and no adjusted P value are shown as open circles when present. The saved primary table has no such points. The heatmap shows the 15 highest-ranked significant genes in each direction. Colors show the Row Z-score of each gene's variance-stabilized counts across all 116 samples. Columns are ordered by patient ID, with normal on the left and tumor on the right within each pair. Gaps separate patients, and columns are shown without clustering. The heatmap is a descriptive display of genes selected using the same cohort.

## Results

The paired model retained 24,327 genes after the count filter. 24,318 received BH-adjusted P values. At adjusted P < 0.05, 17,663 genes were differentially expressed. Of these, 8,837 were higher in tumor and 8,826 were lower. Examples from the highest-ranked results by adjusted P include `PYCR1` (log2 fold change +3.59) and `FAM83A` (+6.41) among the higher genes, and `SLC6A4` (-7.83) and `FABP4` (-5.87) among the lower genes.

The first fit flagged 9 primary-model genes for a coefficient retry. After retrying, 9 remained nonconverged.

PC1 and PC2 accounted for 40.4% and 8.8% of the variance among the selected genes in the matched PCA. Tumor and normal samples were visibly separated along PC1. In the curated PCA, those components explained 13.9% and 8.8%, respectively. The different cohort sizes, gene selections and transformations matter when comparing these percentages. In the matched PCA, plate explained 11.8% of the remaining PC1 variation after case and tissue, with four additional estimable coefficients. The plate association is descriptive and may include other processing differences. Two unpaired curated tumors showed a strong strand imbalance and were retained for the descriptive QC.

### Functional enrichment

GO Biological Process and Reactome over-representation tests used the higher and lower gene lists separately. Each background contained genes with a BH-adjusted P value and an annotation in that database. GO used unambiguous Ensembl IDs and included inherited parent terms. Reactome used exact, unambiguous GENCODE gene symbols. Terms needed 15–500 genes in the mapped background. One-sided hypergeometric tests evaluated overlap, with BH correction across both directions within each database. [GO enrichment guidance](https://geneontology.org/docs/go-enrichment-analysis/) · [Reactome downloads](https://reactome.org/download-data)

| Database and direction | Background genes | Terms tested | Terms at adjusted P < 0.05 | Top term |
| --- | ---: | ---: | ---: | --- |
| GO, higher in tumor | 15,233 | 4,465 | 369 | ribonucleoprotein complex biogenesis |
| GO, lower in tumor | 15,233 | 4,465 | 970 | blood circulation |
| Reactome, higher in tumor | 10,050 | 1,391 | 433 | Cell Cycle, Mitotic |
| Reactome, lower in tumor | 10,050 | 1,391 | 113 | Muscle contraction |

Among genes higher in tumor, the mitotic cell cycle pathway contained 338 of its 498 background genes (adjusted P = 1.77 × 10^-31). This is consistent with greater expression of cell division genes in the tumor samples. Terms among genes lower in tumor included blood circulation, angiogenesis and cilium movement. Bulk RNA-seq measures a mixture of cell types. Differences in the proportion of epithelial, vascular, stromal and immune cells could contribute to these patterns.

### Sensitivity and limitations

The sensitivity runs retained all 58 patient pairs and refitted the same DESeq2 model. One run replaced the six selected tumor aliquots that had A278 alternatives in the matched set. The other replaced the six matched tumors for which an FFPE specimen was available from the same patient. Normal samples stayed fixed in both runs. Removing OCT samples left all 58 pairs available because there were no OCT samples in the matched model.

| Alternative input | Tumors replaced | Significant genes in full refit | Shared Wald genes | Shared BH genes | Log2 fold change Spearman correlation | Median absolute log2 fold change difference | Significant gene overlap (Jaccard) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A278 alternative aliquot | 6 | 17,456 | 24,212 | 24,212 | 0.994 | 0.044 | 0.917 |
| FFPE tumor specimen | 6 | 16,788 | 24,221 | 24,221 | 0.977 | 0.121 | 0.821 |

Each refit was matched to the primary result by versioned Ensembl gene ID. Fold-change comparisons used the intersection with a finite Wald P value and finite log2 fold change in both fits. Significance overlap used a separate intersection with a BH-adjusted P value in both fits. Within that shared BH universe, the Jaccard index divides the number of genes at FDR < 0.05 in both fits by the number at FDR < 0.05 in either fit. The two universes happened to be the same size for each refit. The two refits shared 16,707 (A278) and 15,378 (FFPE) significant genes with the primary model. Across all 12 FFPE tumors, median unstranded assignment was 23.5%, compared with 77.1% for the selected tumors from the same patients.

The A278 and FFPE refits retried coefficient fitting for 12 and 18 genes, respectively. After retrying, 12 and 18 remained nonconverged. The per-fit optimizer tables identify the genes retried. Genes that still failed convergence were omitted from the Wald and BH test sets.

Preservation was reported as `Unknown` throughout the matched cohort. A within-case FFPE substitution changes the tissue vial and often the processing plate and strand profile along with the preservation label. It therefore measures sensitivity to the substitution as a whole. The GO and Reactome tests are exploratory. Term overlap, differences in annotation coverage, and the tendency to detect differential expression more readily for some genes can influence enrichment. Solid tissue normal samples came from patients with lung adenocarcinoma. Generalization to cancer-free donors or other cohorts requires separate evidence. Residual technical associations remain. For example, aliquot plate accounted for 11.8% of the remaining matched PC1 variation after accounting for patient and tissue. Sparse plate groups and incomplete processing metadata limit how that association can be interpreted. The bulk tissue findings lack independent validation.

## Reproducing the analysis

Run the commands from the `tcga-luad-transcriptomics` directory. The original sample sheet, the GDC provenance table, the download manifest and the Reactome archive are retained alongside the scripts. The GDC client sidecars are not used in the expression analysis. For a new copy of the project, place the original STAR TSVs at `data/raw/<file_id>/<file_name>`. The saved manifest gives the exact 601 file UUIDs and checksums. If the raw files are absent, download them with the GDC Data Transfer Tool. [GDC download instructions](https://docs.gdc.cancer.gov/Data_Transfer_Tool/Users_Guide/Data_Download_and_Upload/)

```powershell
gdc-client download -m data/metadata/gdc_download_manifest.tsv -d data/raw
```

The analysis used Python 3.12.0, R 4.6.1 and DESeq2 1.52.0 on Windows. Python uses the standard library for provenance retrieval and verification. R needs the following packages. Versions from the completed run are in [the analysis session record](results/session_info.txt) and [the enrichment reference record](results/enrichment/reference_versions.txt).

```r
install.packages(c("BiocManager", "data.table", "R.utils", "matrixStats",
                   "ggplot2", "ggrepel", "pheatmap", "digest"))
BiocManager::install(c("DESeq2", "BiocParallel", "AnnotationDbi", "org.Hs.eg.db", "GO.db"))
```

```powershell
Rscript scripts/02_curate_counts.R
Rscript scripts/03_analyze.R
Rscript scripts/04_enrichment.R
python scripts/05_verify.py
```

Use the frozen inputs for the documented run. The optional `python scripts/00_fetch_provenance.py` command queries public GDC metadata again and refreshes the provenance table and manifest. The archived Reactome release is 98. The enrichment script verifies the ZIP against the saved SHA-256 before using it. The curation script reads the original count TSVs and writes outputs outside `data/raw/`. It also validates the expected cohort totals. Earlier exploratory files are kept locally and excluded from version control. The numbered workflow starts at curation once the frozen inputs are in place.

The completed run used separate R processes for `primary`, `alternative_aliquot` and `ffpe_swap`. To reproduce this execution, pass each stage name to `03_analyze.R` in a separate terminal, then run `Rscript scripts/03_analyze.R without_oct` and `Rscript scripts/03_analyze.R summarize` after the three fits finish. The primary run used two local BiocParallel workers, set with `$env:TCGA_DESEQ_WORKERS = "2"` in PowerShell. With no stage name, the script runs all stages in sequence. The `without_oct` stage checks whether any matched patients require an OCT-related refit.

| Location | Contents |
| --- | --- |
| [data/derived](data/derived) | Curated and paired metadata, gene annotation, exclusion log and local raw-count matrices |
| [results/qc](results/qc) | Cohort flow, STAR assignment and duplicate audit, library metrics, expression distributions, PCA coordinates and technical associations |
| [results/de](results/de) | Paired gene-level results, model and optimizer summaries, heatmap genes and sample substitutions |
| [results/figures](results/figures) | PCA, volcano, MA and heatmap in PDF and 300 dpi PNG, plus two QC PNGs |
| [results/enrichment](results/enrichment) | All tested GO and Reactome terms, mapping summary and reference versions |
| [results/verification.txt](results/verification.txt) | Output checks from the completed run |

The MA plot can be regenerated from the saved results with `Rscript scripts/03_analyze.R ma_plot`.

The project Git ignore rules cover `data/raw/` and the count matrices. The [earlier TCGA-LUAD study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4231481/) provides cohort background. The files and results in this project come from the stated GDC snapshot and matched analysis.
