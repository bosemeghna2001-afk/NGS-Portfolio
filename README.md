# NGS Analysis Portfolio

Three next-generation sequencing analyses on public datasets, covering bulk RNA-seq, single-cell RNA-seq and bacterial whole-genome sequencing.

| Project | Data | Methods | Key finding |
|---|---|---|---|
| [Bulk RNA-seq](airway_analysis) | Airway smooth muscle cells treated with dexamethasone (airway dataset) | Differential expression, volcano and MA plots, GO and Hallmark enrichment, GSEA | Glucocorticoid-response genes and pathways change strongly with treatment |
| [Single-cell RNA-seq](kang_analysis) | Kang et al. PBMCs, control vs IFN-β stimulated | Per-cell-type differential expression, pathway enrichment by cell type | Interferon-response genes rise across all immune cell types, with cell-type differences in strength |
| [Bacterial WGS](wgs_ecoli) | 3 Lenski LTEE E. coli clones (SRR2589044, SRR2584863, SRR2584866), REL606 reference | fastp, BWA, samtools, bcftools (haploid), snpEff | Over 99.9% of reads mapped. 9, 27 and 789 variants; SRR2584866 is a hypermutator. Shared adaptive mutations in topA, pykF and mrdB |

## Tools
Python (pandas, matplotlib), FastQC, MultiQC, fastp, BWA, samtools, bcftools, snpEff, conda

Each folder contains its scripts, result tables and figures.
