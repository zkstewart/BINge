# Table of Contents
- [Getting started](#getting-started)
- [Installation](#installation)
- [How to use BINge](#how-to-use-binge)
  - [Running an analysis](#running-an-analysis)
  - [Choosing an aligner](#choosing-an-aligner)
  - [Rerunning an analysis](#rerunning-an-analysis)
- [How to cite](#how-to-cite)

# Getting started
```
# Obtain BINge
conda create -n binge bioconda::binge
conda activate binge

# Initialise a directory with query files and target genomes for clustering
BINge initialise -d /location/of/working/directory \
    -i /location/of/genome1.gff3,/location/of/genome1.fasta \ # .gff3 file optional for 'pre-seeding'
    --ix /location/of/transcriptome1.fasta \ # mRNA or CDS
    --ig /location/of/annotation1.gff3,/location/of/annotation1.fasta \ # extracts mRNA/CDS/protein sequences
    --threads 8

# Cluster all sequences within the initialised directory
BINge cluster -d /location/of/working/directory \
    --threads 8

## Further steps for filtering or DGE analysis follow:

# BLAST sequences against a database
BINge_post blast -d /location/of/working/directory \
    -t /location/of/database.fasta \ # ideally a UniRef## sequence file
    -s protein \ # or 'nucleotide' depending on the database molecule type
    --threads 8

# Salmon quantification of sequences
BINge_post salmon -d /location/of/working/directory \
    -r /location/of/reads -s .fq.gz \ # or '.fastq.gz' or '.fq' etc.
    --threads 8

# Filter sequence clusters that are low-quality
BINge_post filter -d /location/of/working/directory \
    --useBLAST \ # optional, only if you ran 'BINge_post blast'
    --useSalmon \ # optional, only if you ran 'BINge_post salmon'
    --readLength 150 # only used if '--useSalmon' is also provided

# Pick representative sequences for each cluster
BINge_post representatives -d /location/of/working/directory \
    --useGFF3 \ # optional, prioritises sequences in a GFF3 given to -i or --ig
    --useBLAST --useSalmon # optional, only if you ran the BINge_post functions

# Generate R script to streamline data loading and subsequent DESeq2 DGE analysis
BINge_post dge -d /location/of/working/directory

# Generate an annotation table for downstream investigations
BINge_post annotate -d /location/of/working/directory \
    -id /location/of/idmapping_selected.tab \ # UniProtKB download file
    -io /location/of/go.obo # gene ontology in OBO format
```

# Installation
It is recommended that you set up an Anaconda or Miniconda environment to run BINge. A conda package is provided through bioconda to simplify the installation of BINge and its prerequisites. To ensure package version compatibility, obtain BINge in its own environment by doing:

```
conda create -n binge bioconda::binge
```

See the [Installing BINge wiki page](https://github.com/zkstewart/BINge/wiki/Installing-BINge) for more details.

# How to use BINge
On the command line, you can always ask BINge to provide help information for its different functions by doing:

```
BINge initialise -h
BINge cluster -h
BINge_post filter -h
... etc ...
```

For the 'cluster' function only, many parameters are hidden since their default values are what most people should use. If you want to see those, try:

`BINge cluster --help-long`

Otherwise, refer to the [BINge wiki](https://github.com/zkstewart/BINge/wiki) for more detailed information on the program. The wiki also contains a tutorial guiding you through a full replication of one part of the BINge study which can be easily applied to your own dataset.

Some short but important details concerning BINge follow below.

## Running an analysis
Each working directory contains one set of results, with a folder for each step that you run (e.g., `analysis` for the clusters, then `filter`, `salmon`, and `dge`). Later steps will use your filtered clusters if you have run `BINge_post filter`, or your original clusters if not.

Use `BINge view -d /location/of/working/directory` to get an overview of your input files and results.

Versions before 1.3.0 put results in folders with names like `run_379df7a68ec7f39d3f02`. These are no longer used; run 'cluster' again if you'd like to continue using an old working directory.

## Performance
The [Performance wiki page](https://github.com/zkstewart/BINge/wiki/Performance) compares the current version of BINge to that used around the time of its publication, and explains how to repeat these evaluations. The scripts for doing so are found in the `utilities` folder.

## Choosing an aligner
As of version 1.3.0, BINge aligns sequences to each genome using minimap2 by default. Previous versions used GMAP, which is still available by specifying `--aligner gmap` during 'initialise'. The two give similar results, and minimap2 is many times faster. If you want to reproduce or add to results from an older version of BINge, use GMAP.

minimap2 needs about 2 GB of memory plus 6.5 GB for every billion bases in your largest genome. It can use several more for each thread if your sequences have large introns, as is the case for human. BINge will warn you if your computer might not have enough.

Each working directory can only contain the alignments of one program. If you want to try the other aligner, initialise a new directory.

## Sequences that don't align to a genome
Sequences which can't be placed in any of your genomes are clustered with each other, and BINge will then find if they belong with sequences that were placed. How similar they need to be is learned from your own data. Previous versions had an `--identity` parameter for this; it is no longer needed, and will be ignored if you specify it.

## How sequences are clustered
Sequences are clustered if they overlap each other by more than half (on average) in the genomes they are placed on. There are no parameters to tune for this; the `--clusterVoteThreshold` of previous versions will be ignored if you specify it.

## Orthologs of distantly related species
Genes from distantly related species often can't be placed on each other's genomes. Some are too different to align at all (e.g., most genes of human and zebrafish), whereas others align but not well enough for BINge to trust their location (e.g., many genes of human and mouse). BINge will hence join clusters if their proteins are the best match of each other among the sequences of each input file. This is only done for clusters that have no genome in common, since the locations of their sequences are otherwise better evidence of whether they are the same gene.

This works best when your annotations are mostly complete. If a gene's true ortholog is missing from your input files, the gene might be joined to a relative of it instead. This is mainly a concern for species that are as different as human and zebrafish.

## Chimeras
Some sequences incorrectly contain more than one gene, which can happen during gene prediction or transcriptome assembly. BINge does not cluster these chimeras, since reads from one gene would be counted towards the other. They're listed in the file `BINge_chimeras.tsv` alongside your clustering results.

Chimeras are also left out when running `BINge_post salmon`, so that their reads are assigned to the genes they belong to. This means that 'cluster' must be run before 'salmon'. If you use salmon results from a previous version of BINge, you will be warned to run it again.

## Rerunning an analysis
BINge will not overwrite existing results. You should move, delete, or rename the relevant folder before repeating a step. If you run 'cluster' or 'filter' again, then any steps which follow should be redone too; BINge will let you know if it finds files that are outdated.

# How to cite
Stewart, Z., Perrin, D., Papanicolaou, A., & Prentis, P. (2026). BINge: Multispecies Ortholog Clustering for Differential Gene Expression Analyses. Molecular Ecology Resources, 26(4), e70137.

You can access the article through its [doi](https://doi.org/10.1111/1755-0998.70137) or through the PubMed ID [42037260](http://www.ncbi.nlm.nih.gov/pubmed/42037260)
