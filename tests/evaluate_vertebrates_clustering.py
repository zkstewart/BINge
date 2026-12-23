#!/usr/bin/env python3
# evaluate_vertebrates_clustering.py

# This script is an adaptation of evaluate_clustering.py specifically for a
# BINge paper analysis. It is intended to facilitate a clustering evaluation
# where the true clusters are derived from the human-mouse-rat-zebrafish
# homolog groups.

import os, argparse, sys, re
import numpy as np
from collections import Counter
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.validation import validate_cluster_file
from modules.parsing import open_text_file
from utilities.evaluate_clustering import validate_cluster_tsv_file, \
    parse_mmseqs_clusters, parse_orthofinder_clusters, parse_sonicparanoid_clusters, \
    parse_binge_clusters, flip_clusters, check_sequence_counts, \
    score_clusters, warn_if_uninformative, write_scores, print_scores

# Define functions
def validate_args(args):
    # Validate input file locations
    if not os.path.isfile(args.geneOrthologsFile):
        print(f'I am unable to locate the orthologs file ({args.geneOrthologsFile})')
        print('Make sure you\'ve typed the file name or location correctly and try again.')
        quit()
    if not os.path.isfile(args.clusterFile):
        print(f'I am unable to locate the cluster file ({args.clusterFile})')
        print('Make sure you\'ve typed the file name or location correctly and try again.')
        quit()
    
    # Make sure FASTA or GFF3 file exists
    for gff3File in args.annotationGFF3:
        if not os.path.isfile(gff3File):
            print(f'I am unable to locate the GFF3 file ({gff3File})')
            print('Make sure you\'ve typed the file name or location correctly and try again.')
            quit()
    
    # Validate output file location
    if os.path.isfile(args.outputFileName):
        print(f'File already exists at output location ({args.outputFileName})')
        print('Make sure you specify a unique file name and try again.')
        quit()
    
    # Validate input file format
    if args.clusterer == "binge":
        isBinge = validate_cluster_file(args.clusterFile)
        if not isBinge:
            raise ValueError("The input file was not validated as a BINge file!")
    elif args.clusterer == "mmseqs":
        isTSV = validate_cluster_tsv_file(args.clusterFile)
    elif args.clusterer == "orthofinder" or args.clusterer == "sonicparanoid":
        if args.orthofinderName is None or args.orthofinderName == []:
            raise ValueError("You must specify --orthofinderName when using '-p orthofinder' or '-p sonicparanoid'")
    else:
        raise NotImplementedError()
    if args.sequenceFile != None and args.clusterer != "binge":
        raise ValueError("--sequenceFile is only applicable when using '-p binge'")

def parse_gff3_geneids(refseqGFF3Files):
    '''
    Parses a RefSeq annotations GFF3 from NCBI to a dictionary structure.
    
    Parameters:
        refseqGFF3Files -- a list containing strings that indicate the
                           location of  GFF3 files(s).
    Returns:
        idMappingDict -- a dictionary with structure like:
                    {
                        'seqID1': 1234, # Entrez gene ID
                        'seqID2': 5678,
                        ...
                    }
    '''
    geneIDRegex = re.compile(r"GeneID:(\d+)")
    
    idMappingDict = {}
    for refseqGFF3File in refseqGFF3Files:
        with open_text_file(refseqGFF3File) as fileIn:
            for line in fileIn:
                if "\tmRNA\t" in line and not line.startswith("#"): # quickly skip most lines
                    sl = line.rstrip("\r\n ").split("\t")
                    annotType, attributes = sl[2], sl[8]
                    if annotType == "mRNA":
                        seqID = attributes.split("ID=")[1].split(";")[0]
                        geneID = int(geneIDRegex.search(attributes).group(1))
                        
                        idMappingDict[seqID] = geneID
    return idMappingDict

def parse_orthologs(orthologsFile):
    '''
    Parses a gene_orthologs file from NCBI to find the groups of genes that are connected
    to each other by one or more orthology relationships.
    
    Parameters:
        orthologsFile -- a string indicating the location of the gene_orthologs file.
    Returns:
        geneIDs -- a sorted numpy array of the Entrez gene IDs in the file.
        groups -- a numpy array with the group number of each gene in geneIDs.
        numGroups -- an integer representing the number of groups in the file.
    '''
    with open_text_file(orthologsFile) as fileIn:
        # Check file format
        if not next(fileIn, "").startswith("#tax_id\tGeneID"):
            raise ValueError("The input file does not appear to be a gene_orthologs file!")
        
        # Parse the GeneID and Other_GeneID columns
        pairs = np.loadtxt(fileIn, delimiter="\t", usecols=(1, 4), dtype=np.int64, ndmin=2)
    
    # Find groups of connected genes
    geneIDs, indices = np.unique(pairs, return_inverse=True)
    indices = indices.reshape(pairs.shape)
    graph = coo_matrix((np.ones(len(pairs), dtype=bool), (indices[:, 0], indices[:, 1])),
                       shape=(len(geneIDs), len(geneIDs)))
    numGroups, groups = connected_components(graph, directed=False)
    return geneIDs, groups, numGroups

## Main
def main():
    # User input
    usage = """%(prog)s is a modified evaluate_clustering.py script designed to receive not a
    reference annotation file, but the gene_orthologs file from https://ftp.ncbi.nih.gov/gene/DATA.
    """
    p = argparse.ArgumentParser(description=usage)
    # Required
    p.add_argument("-g", dest="geneOrthologsFile",
                   required=True,
                   help="Input gene_orthologs file")
    p.add_argument("-c", dest="clusterFile",
                   required=True,
                   help="Input the CD-HIT or BINge cluster file")
    p.add_argument("-a", dest="annotationGFF3",
                   required=True,
                   nargs="+",
                   help="Input the RefSeq GFF3 file(s)")
    p.add_argument("-o", dest="outputFileName",
                   required=True,
                   help="Output file name for text results")
    p.add_argument("-p", dest="clusterer",
                   required=True,
                   choices=["binge", "mmseqs", "orthofinder", "sonicparanoid"],
                   help="Specify which clusterer's results you are providing.")
    # Optional
    p.add_argument("--beTolerant", dest="beTolerant",
                   required=False,
                   action="store_true",
                   help="""Optionally, if you are finding that this script errors out when 
                   comparing the number of sequences in your GFF3 to your cluster file, you
                   can provide this flag to prevent the error and make this program tolerant
                   to differences between the GFF3 and cluster file. You should only do this
                   if you find that the errors are not significant!""",
                   default=False)
    p.add_argument("--orthofinderName", dest="orthofinderName",
                   required=False,
                   nargs="+",
                   help="""Optionally, if you are using OrthoFinder or SonicParanoid2,
                   specify one or more names of the species you are evaluating;
                   these should be column headers in the OrthoFinder.tsv file.""")
    p.add_argument("--sequenceFile", dest="sequenceFile",
                   required=False,
                   nargs="+",
                   help="""Optionally, if you are using BINge, limit the evaluation to sequences
                   from one or more input files; these should be values in the 'sequence_file'
                   column e.g., 'annotations1'. This is only needed if several of your input
                   files contain the same sequence IDs.""",
                   default=None)
    
    args = p.parse_args()
    validate_args(args)
    
    # Parse the RefSeq GFF3 files
    idMappingDict = parse_gff3_geneids(args.annotationGFF3)
    
    # Parse the cluster file
    """Any sequences that aren't in our idMappingDict are dropped. This can enable us to
    perform pairwise comparison of species by choosing which files to include with annotationGFF3"""
    if args.clusterer == "binge":
        testDict, _ = parse_binge_clusters(args.clusterFile, idMappingDict, args.sequenceFile)
    else:
        if args.clusterer == "mmseqs":
            clusterDict = parse_mmseqs_clusters(args.clusterFile)
        elif args.clusterer == "orthofinder":
            clusterDict = parse_orthofinder_clusters(args.clusterFile, args.orthofinderName)
        elif args.clusterer == "sonicparanoid":
            clusterDict = parse_sonicparanoid_clusters(args.clusterFile, args.orthofinderName)
        else:
            raise NotImplementedError()
        testDict, _ = flip_clusters(clusterDict, idMappingDict)
    
    # Parse the orthologs file
    geneIDs, groups, numGeneClusters = parse_orthologs(args.geneOrthologsFile)
    groupDict = dict(zip(geneIDs.tolist(), groups.tolist()))
    
    # Derive clustering labels for sequences with known orthologs
    """Each sequence is labelled by its gene's ortholog group; hence, where a gene
    has multiple sequences, they are all expected to cluster together"""
    trueList, testList = [], []
    seqsPerGene = Counter()
    for seqID, clustNum in testDict.items():
        geneID = idMappingDict[seqID]
        if geneID in groupDict:
            trueList.append(groupDict[geneID])
            testList.append(clustNum)
            seqsPerGene[geneID] += 1
    
    # Ensure that things are okay, exiting if they are not
    "Genes in the orthologs file are expected to have at least one sequence in the cluster file"
    numExpected = len(testList) + len(groupDict) - len(seqsPerGene)
    check_sequence_counts(numExpected, len(testList), args.beTolerant)
    warn_if_uninformative(trueList)
    
    # Score the clustering result
    scores = score_clusters(trueList, testList)
    
    # Write and print output
    with open(args.outputFileName, "w") as fileOut:
        # Write header
        fileOut.write("#evaluate_vertebrates_clustering.py clustering comparison results\n")
        
        # Write details
        gff3Files = ",".join(args.annotationGFF3)
        
        fileOut.write(f"Orthologs file\t{args.geneOrthologsFile}\n")
        fileOut.write(f"GFF3 file(s)\t{gff3Files}\n")
        fileOut.write(f"Cluster file\t{args.clusterFile}\n")
        fileOut.write(f"Number of testable mRNAs in annotation\t{len(trueList)}\n")
        fileOut.write(f"Number of testable genes in annotation\t{numGeneClusters}\n")
        fileOut.write(f"Number of predicted clusters\t{len(set(testList))}\n")
        write_scores(fileOut, scores)
    print_scores(scores)
    
    print("Program completed successfully!")

if __name__ == "__main__":
    main()
