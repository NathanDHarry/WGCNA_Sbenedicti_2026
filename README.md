# WGCNA_Sbenedicti_2026
Code and data files associated with "Differential expression of chitin synthase underlies life history evolution in the marine polychaete *Streblospio benedicti*" by Nathan Harry, Olivia Borges, and Christina Zakas

__________________________

**Abstract**

Life-history evolution typically begins through changes in gene expression, however finding the specific genes and mechanisms that alter development and lead to a new life-history strategy remains a challenge. Here we use differential expression data to identify the first effector genes responsible for developmental divergence in the marine polychaete *Streblospio benedicti*, which has two distinct larval morphologies and life-history strategies. A chitin synthase paralog, SbChs2, drives a major morphological shift by altering chaetal development—the namesake trait of polychaetes—during the larval phase. SbChs2, exemplifies how differential expression of conserved genes can be essential to generating divergent morph-specific structures. SbChs2 is expressed in the bristle-forming chaetal sacs of only one larval morph, and pharmacological inhibition of chitin synthesis disrupts bristle development without altering transcript levels. SbChs2 is selectively expressed in larval chaetal sacs and an absence of cis‑regulatory divergence at its locus suggests control by distal regulatory factors, providing the first mechanistic explanation for developmental divergence in this species. Additional co-expressed genes for chitin modification and cirri development support a modular genetic program underlying larval morphological divergence. This study identifies the first genes associated with developmental divergence in S. benedicti and provides a framework for identifying upstream regulators that shape dimorphic development and life-history evolution.

__________________________

Packages required for R script: 
- tidyverse v2.0.0
- ape v5.8
- tximport v1.4.0
- DESeq2 v1.52.0
- WGCNA v1.74
- flashClust v.1.1-4
- topGO v2.64.0

__________________________
Description of data files:

**metadata.txt** - Table of metadata corresponding to each read quantification file in ‘transcripts_sf’. Used as the primary metadata reference in the WGCNA analysis R script.

Column descriptions:

- sampleName: A simple name identifying the family and developmental stage of the sample (for quick reference).
- Replicate: In a few cases, a second sequencing attempt was made for samples.
- crossID: Refers to the family the animal sampled belonged to. 
- populationOrigin: The geographic location of the original population the sample was taken from (animals are now maintained in lab populations).
- Genotype: Refers to the morphotype of the sample (Planktotrophic or Lecithotrophic)
- Generation: Refers to whether the sample is the result of a cross between populations or not. (Not used in this analysis)
- TissueType: The developmental stage of the sample.
- PooledCount: The number of individual embryos pooled to create the RNAseq library. All pooled individuals are full-siblings.
- seq_Run: Refers to the sequencing run the sample came from. A second round of sequencing was necessary for some samples.
- seq_Lane: The lane on the sequencer on which the sample was sequenced. 
- fileName: The name of the Salmon output file (contained in 'transcripts_sf') that contains the read quantifications for the sample. 

**WGCNA_analysis_Streblospio_benedicti.R** - The R script used to perform the WGCNA analysis and generate related figures.

**Genome_assm2.annotated.gff** - Genome annotations file in ‘GFF3’ format. Required to run R script. Available on Zenodo.

**transcripts_sf/** - Expression quantification output from Salmon. Expression quantified at the transcript-feature level. Used with ‘tximport’ R package (in the script included) to summarize to the gene-feature level and provide the expression data for the WGCNA analysis. Format is Salmon’s main output format. For more information on Salmon’s output, see Salmon documentation at https://salmon.readthedocs.io/en/latest/file_formats.html.

