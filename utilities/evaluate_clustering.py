#!/usr/bin/env python3
# evaluate_clustering.py

# Utility program to evaluate a clustering solution of
# a reference genome against the selfsame reference genome.
# It is intended to allow for the tuning of CD-HIT parameters
# prior to clustering of unbinned sequences. However, it is
# equally useful for merely assessing a clustering solution
# from BINge as well, which makes it useful for program benchmarking.

import os, argparse, sys, gzip
import numpy as np
from contextlib import contextmanager
from scipy.special import gammaln

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.cdhit import CDHIT
from modules.gff3 import GFF3Graph, DuplicateFeatureError
from modules.validation import validate_cluster_file
from modules.parsing import BINge_Results, read_gz_file

# Define functions
def validate_args(args):
    # Validate input file locations
    if not os.path.isfile(args.gff3File):
        print(f'I am unable to locate the GFF3 annotation file ({args.gff3File})')
        print('Make sure you\'ve typed the file name or location correctly and try again.')
        quit()
    if not os.path.isfile(args.clusterFile):
        print(f'I am unable to locate the cluster file ({args.clusterFile})')
        print('Make sure you\'ve typed the file name or location correctly and try again.')
        quit()
    
    # Validate input file format
    if args.clusterer == "binge":
        isBinge = validate_cluster_file(args.clusterFile)
        if not isBinge:
            raise ValueError("The input file was not validated as a BINge file!")
    elif args.clusterer == "cdhit":
        isBinge = validate_cluster_file(args.clusterFile)
        if isBinge:
            raise ValueError("The input file was not validated as a CD-HIT file!")
    elif args.clusterer == "corset" or args.clusterer == "mmseqs":
        isTSV = validate_cluster_tsv_file(args.clusterFile)
    elif args.clusterer == "orthofinder" or args.clusterer == "sonicparanoid":
        if args.orthofinderName is None or args.orthofinderName == []:
            raise ValueError("You must specify --orthofinderName when using '-p orthofinder' or '-p sonicparanoid'")
    elif args.clusterer == "pantools":
        pass # do nothing, hopefully the file is valid
    else:
        raise NotImplementedError()
    
    if args.sequenceFile != None and args.clusterer != "binge":
        raise ValueError("--sequenceFile is only applicable when using '-p binge'")
    
    # Validate output file location
    if os.path.isfile(args.outputFileName):
        print(f'File already exists at output location ({args.outputFileName})')
        print('Make sure you specify a unique file name and try again.')
        quit()

def validate_cluster_tsv_file(fileName):
    '''
    Validation function specifically for handling Corset-like or MMseqs2 cluster results.
    The file is expected to strictly conform to there being only two columns.
    
    Parameters:
        fileName -- a string indicating the location of the TSV file for validation.
    Returns:
        isValid -- a boolean that will be True; the alternative is quit() being called.
    '''
    with open(fileName, "r") as fileIn:
        for line in fileIn:
            l = line.rstrip("\r\n ")
            if l != "":
                sl = l.split("\t")
                if len(sl) != 2:
                    errorMsg = (f"The input file '{fileName}' does not appear to be a TSV (e.g., Corset) " +
                        "cluster file.\nYou should check your inputs and try again.")
                    raise ValueError(errorMsg)
    return True

def parse_corset_clusters(fileName):
    '''
    After a corset TSV has been validated, this function will parse it to a dictionary
    structure. The left column of the TSV must be the sequence ID, with the right
    column being the cluster ID.
    
    Parameters:
        fileName -- a string indicating the location of the Corset TSV file for parsing.
    Returns:
        clusterDict -- a dictionary with structure like:
                       {
                           0: ['seqID1', 'seqID2'],
                           1: ['seqID3'],
                           ...
                       }
    '''
    clusterDict = {}
    clusterNum = -1
    lastCluster = None
    with open(fileName, "r") as fileIn:
        for line in fileIn:
            l = line.rstrip("\r\n ")
            if l != "":
                seqID, clustID = l.split("\t")
                if clustID != lastCluster:
                    clusterNum += 1
                lastCluster = clustID
                
                clusterDict.setdefault(clusterNum, [])
                clusterDict[clusterNum].append(seqID)
    return clusterDict

def parse_mmseqs_clusters(fileName):
    '''
    After a MMseqs2 TSV has been validated, this function will parse it to a dictionary
    structure. The left column of the TSV must be the cluster representative ID, with the
    right column being the member sequence ID.
    
    Parameters:
        fileName -- a string indicating the location of the MMseqs TSV file for parsing.
    Returns:
        clusterDict -- a dictionary with structure like:
                       {
                           0: ['seqID1', 'seqID2'],
                           1: ['seqID3'],
                           ...
                       }
    '''
    clusterDict = {}
    clusterNum = -1
    lastCluster = None
    with open(fileName, "r") as fileIn:
        for line in fileIn:
            l = line.rstrip("\r\n ")
            if l != "":
                clustID, seqID = l.split("\t")
                if clustID != lastCluster:
                    clusterNum += 1
                lastCluster = clustID
                
                clusterDict.setdefault(clusterNum, [])
                clusterDict[clusterNum].append(seqID)
    return clusterDict

def parse_orthofinder_clusters(fileName, columnNames):
    '''
    Parameters:
        fileName -- a string indicating the location of the Corset TSV file for parsing.
        columnNames -- a list of strings indicating the name of the species to parse
                       from the OrthoFinder file.
    Returns:
        clusterDict -- a dictionary with structure like:
                       {
                           0: ['seqID1', 'seqID2'],
                           1: ['seqID3'],
                           ...
                       }
    '''
    clusterDict = {}
    clusterNum = 0
    with open(fileName, "r") as fileIn:
        firstLine = True
        for line in fileIn:
            sl = line.rstrip("\r\n ").split("\t")
            if firstLine:
                columnIndices = [ sl.index(x) for x in columnNames ]
                firstLine = False
            else:
                clustID = sl[0]
                seqIDs = [ x for i in columnIndices for x in sl[i].split(", ") if x != "" ]
                if seqIDs != [] and seqIDs != [""]:
                    clusterDict[clusterNum] = []
                    for seqID in seqIDs:
                        clusterDict[clusterNum].append(seqID)
                    clusterNum += 1
    return clusterDict

def parse_sonicparanoid_clusters(fileName, columnNames):
    '''
    Parameters:
        fileName -- a string indicating the location of the SonicParanoid2
                    TSV file for parsing.
        columnNames -- a list of strings indicating the name of the species
                       to parse from the OrthoFinder file.
    Returns:
        clusterDict -- a dictionary with structure like:
                       {
                           0: ['seqID1', 'seqID2'],
                           1: ['seqID3'],
                           ...
                       }
    '''
    clusterDict = {}
    clusterNum = 0
    with open(fileName, "r") as fileIn:
        firstLine = True
        for line in fileIn:
            sl = line.rstrip("\r\n ").split("\t")
            if firstLine:
                columnIndices = [ sl.index(x) for x in columnNames ]
                firstLine = False
            else:
                clustID = sl[0]
                seqIDs = [ x for i in columnIndices for x in sl[i].split(",") if x != "" ]
                if seqIDs != [] and seqIDs != [""]:
                    clusterDict[clusterNum] = []
                    for seqID in seqIDs:
                        clusterDict[clusterNum].append(seqID)
                    clusterNum += 1
    return clusterDict

def parse_pantools_clusters(fileName):
    '''
    Parameters:
        fileName -- a string indicating the location of the Corset TSV file for parsing.
    Returns:
        clusterDict -- a dictionary with structure like:
                       {
                           0: ['seqID1', 'seqID2'],
                           1: ['seqID3'],
                           ...
                       }
    '''
    clusterDict = {}
    clusterNum = 0
    with open(fileName, "r") as fileIn:
        firstLine = True
        for line in fileIn:
            l = line.rstrip("\r\n ")
            if firstLine:
                firstLine = False
            elif l != "":
                clustID, seqIDs = line.rstrip("\r\n ").split(": ")
                clusterDict[clusterNum] = [ x.rsplit("#", maxsplit=1)[0] for x in seqIDs.split(" ") if x != "" ]
                clusterNum += 1
    return clusterDict

@contextmanager
def open_text_file(fileName):
    '''
    Opens a file for reading, detecting gzip compression by the file's contents since
    downloaded annotations are sometimes gzipped without having a .gz suffix.
    '''
    with open(fileName, "rb") as fileIn:
        isGzip = fileIn.read(2) == b"\x1f\x8b"
    
    if isGzip:
        with gzip.open(fileName, "rt") as fileIn:
            yield fileIn
    else:
        with read_gz_file(fileName) as fileIn:
            yield fileIn

def parse_gff3_gene_clusters(gff3File, noMRNA=False):
    '''
    Obtains the 'true' clusters from a GFF3 i.e., the mRNAs which belong to each gene. This
    gives the same result as walking through the genes of a GFF3Graph object, but it is much
    faster since it does not need to model any exon, CDS, or UTR features.
    
    Parameters:
        gff3File -- a string indicating the location of the GFF3 file for parsing.
        noMRNA -- a boolean indicating whether genes that lack mRNA features should
                  be included as clusters containing just the gene ID.
    Returns:
        trueDict -- a dictionary with structure like:
                    {
                        'mrnaID1': 0, # number represents the gene cluster
                        'mrnaID2': 0,
                        'mrnaID3': 1,
                        ...
                    }
        numGeneClusters -- an integer of the number of gene clusters in the file.
        numFeatures -- an integer of the number of mRNA (or gene, if noMRNA) features in the file.
    '''
    SKIP = {"exon", "cds", "five_prime_utr", "three_prime_utr", "start_codon", "stop_codon", "intron"}
    
    genes = {} # geneID : [mrnaIDs]; dict order gives the cluster numbering
    mrnaParents = {} # mrnaID : [parentIDs]
    otherIDs = set() # features which could be the parent of an mRNA, but which are not a gene
    
    with open_text_file(gff3File) as fileIn:
        for line in fileIn:
            # Skip irrelevant lines with minimal processing
            sl = line.split("\t", maxsplit=3)
            if len(sl) != 4 or line.startswith("#"):
                continue
            ftype = sl[2].lower()
            if ftype in SKIP:
                continue
            
            # Parse the remaining lines in full
            sl = line.strip("\r\n\t;'\" ").split("\t")
            if len(sl) != 9:
                continue
            attributes = GFF3Graph.format_attributes(sl[8])
            
            if ftype == "gene":
                geneID = attributes.get("ID", f"gene.{len(genes) + 1}")
                if geneID in genes:
                    raise DuplicateFeatureError(f"Feature ID '{geneID}' occurs more than once in file '{gff3File}'")
                genes[geneID] = []
            elif ftype == "mrna":
                mrnaID = attributes.get("ID", f"mRNA.{len(mrnaParents) + 1}")
                if mrnaID in mrnaParents:
                    raise DuplicateFeatureError(f"Feature ID '{mrnaID}' occurs more than once in file '{gff3File}'")
                mrnaParents[mrnaID] = [ x.strip() for x in attributes["Parent"].split(",") ] \
                    if "Parent" in attributes else []
            elif "ID" in attributes:
                otherIDs.add(attributes["ID"])
    
    if len(genes) == 0 and len(mrnaParents) == 0:
        raise ValueError(f"'{gff3File}' does not contain any gene or mRNA features; is it empty or improperly formatted?")
    numFeatures = len(genes) if noMRNA else len(mrnaParents)
    
    # Associate mRNAs to their genes
    for mrnaID, parentIDs in mrnaParents.items():
        for parentID in parentIDs:
            if parentID in genes:
                genes[parentID].append(mrnaID)
            elif not parentID in otherIDs and not parentID in mrnaParents:
                genes[parentID] = [mrnaID] # infer genes which are referred to but do not have their own line
    
    # Number the gene clusters
    trueDict = {}
    numGeneClusters = 0
    for geneID, mrnaIDs in genes.items():
        if len(mrnaIDs) == 0:
            if not noMRNA:
                continue
            mrnaIDs = [geneID]
        for mrnaID in mrnaIDs:
            trueDict[mrnaID] = numGeneClusters
        numGeneClusters += 1
    
    return trueDict, numGeneClusters, numFeatures

def parse_binge_clusters(fileName, validIDs, sequenceFiles=None, seqPrefix=""):
    '''
    Parses a BINge clustering result of either the current format, or the older format that
    lacks the 'sequence_file' column, and obtains the cluster number for sequences of interest.
    
    Evaluations refer to sequences by their bare ID. The current format allows different input
    files to contain the same ID, so an ID can be ambiguous; that is fine if BINge put
    all its copies in the same cluster, but otherwise we need to be told which one to evaluate.
    
    Parameters:
        fileName -- a string indicating the location of the BINge TSV file for parsing.
        validIDs -- a dictionary or set containing the sequence IDs to retain.
        sequenceFiles -- (OPTIONAL) a list of strings indicating which 'sequence_file' values
                         to retain, or None to retain sequences from all files.
        seqPrefix -- (OPTIONAL) a string to add at the start of the file's sequence IDs.
    Returns:
        testDict -- a dictionary with structure like:
                    {
                        'seqID1': 0, # number represents cluster ID
                        'seqID2': 1,
                        ...
                    }
        numDropped -- an integer of the number of sequences not found in validIDs.
    '''
    bingeResults = BINge_Results()
    bingeResults.parse(fileName, allowLegacy=True)
    
    # Validate that the requested sequence files exist
    if sequenceFiles != None:
        foundFiles = { prefix for _, seqKeys in bingeResults for prefix, _ in seqKeys }
        if None in foundFiles:
            raise ValueError(f"--sequenceFile cannot be used since '{fileName}' was produced by an older version " +
                             "of BINge which lacks the 'sequence_file' column")
        missingFiles = set(sequenceFiles).difference(foundFiles)
        if missingFiles != set():
            raise ValueError(f"--sequenceFile value(s) {sorted(missingFiles)} not found in '{fileName}'; " +
                             f"available values are {sorted(foundFiles)}")
        sequenceFiles = set(sequenceFiles)
    
    # Obtain the cluster of each sequence
    testDict = {}
    seqSources = {}
    numDropped = 0
    for clustNum, seqKeys in bingeResults:
        for prefix, seqID in seqKeys:
            if sequenceFiles != None and not prefix in sequenceFiles:
                continue
            seqID = f"{seqPrefix}{seqID}"
            if not seqID in validIDs:
                numDropped += 1
                continue
            
            if testDict.get(seqID, clustNum) != clustNum and seqSources[seqID] != prefix:
                raise ValueError(f"Sequence '{seqID}' is from more than one input file ('{seqSources[seqID]}' and " +
                                 f"'{prefix}') and was placed in different clusters. Use --sequenceFile to specify " +
                                 "which file(s) should be evaluated.")
            testDict[seqID] = clustNum
            seqSources[seqID] = prefix
    return testDict, numDropped

def flip_clusters(clusterDict, validIDs, seqPrefix=""):
    '''
    Converts a dictionary of clusterNum:[seqIDs] into one of seqID:clusterNum for
    sequences of interest. See parse_binge_clusters() for details of the parameters
    and returned values.
    '''
    testDict = {}
    numDropped = 0
    for clustNum, seqIDs in clusterDict.items():
        for seqID in seqIDs:
            seqID = f"{seqPrefix}{seqID}"
            if seqID in validIDs:
                testDict[seqID] = clustNum
            else:
                numDropped += 1
    return testDict, numDropped

def check_sequence_counts(numTrue, numTest, beTolerant):
    '''
    Checks that the true and test clusters contain the same sequences. As test sequences are
    always limited to those with true labels, equal numbers mean equal sequences. The program
    will exit if an evaluation cannot occur.
    
    Parameters:
        numTrue -- an integer of the number of sequences with true labels.
        numTest -- an integer of the number of those sequences which also have test labels.
        beTolerant -- a boolean indicating whether true sequences without a test
                      label can be ignored.
    '''
    if numTest != numTrue:
        print("I wasn't able to make the cluster and annotation files match each other.")
        print(f"Specifically, I see {numTrue} testable sequences in the annotation")
        print(f"I see {numTest} sequences in the cluster file (after pruning to match the annotation)")
        if not beTolerant:
            print("--beTolerant was not specified; hence, unless these numbers are identical, " +
                  "an evaluation cannot occur.")
            print("This might be a problem with your input files, or maybe I have a bug...")
            print("If the former, fix things and try again. If the latter - sorry.")
            quit()
        print(f"--beTolerant was specified, which means the {numTrue-numTest} sequences missing " +
              "from the cluster file will be ignored.")
        print("If these numbers look odd, then something may have gone wrong.")
    if numTest == 0:
        print("I've found zero (0) sequences to test.")
        print("Either the annotation is unusual, or your cluster file doesn't match?")
        print("Unable to continue from this point, so program will exit now.")
        quit()

def expected_mutual_information(a, b):
    '''
    Calculates the expected mutual information of two clusterings, with the same formula as
    scikit-learn. The value for a pair of clusters depends only on their sizes, so rather than
    assess every pair of clusters (hundreds of millions for a typical genome) we assess
    every pair of unique cluster sizes and multiply by how often that pair occurs.
    
    Parameters:
        a / b -- numpy integer arrays giving the size of each cluster in the two clusterings.
    Returns:
        emi -- a float of the expected mutual information.
    '''
    n = int(a.sum())
    aSizes, aCounts = np.unique(a, return_counts=True)
    bSizes, bCounts = np.unique(b, return_counts=True)
    if len(aSizes) > len(bSizes): # loop over whichever has the fewest sizes
        aSizes, aCounts, bSizes, bCounts = bSizes, bCounts, aSizes, aCounts
    
    emi = 0.0
    glnB = gammaln(bSizes + 1) + gammaln(n - bSizes + 1) - gammaln(n + 1)
    for size, count in zip(aSizes.tolist(), aCounts.tolist()):
        # Tabulate every possible overlap (rows) against each size in b (columns)
        overlap = np.arange(1, min(size, int(bSizes[-1])) + 1)[:, None]
        possible = (overlap <= bSizes) & (overlap >= size + bSizes - n)
        rows, cols = np.nonzero(possible)
        nij, bSize = overlap[rows, 0], bSizes[cols]
        
        # Weight the mutual information of each overlap by its hypergeometric probability
        logProb = gammaln(size + 1) + gammaln(n - size + 1) + glnB[cols] \
            - gammaln(nij + 1) - gammaln(size - nij + 1) \
            - gammaln(bSize - nij + 1) - gammaln(n - size - bSize + nij + 1)
        information = (nij / n) * (np.log(n) + np.log(nij) - np.log(size) - np.log(bSize))
        emi += count * float(np.sum(bCounts[cols] * information * np.exp(logProb)))
    return emi

def score_clusters(trueLabels, testLabels):
    '''
    Scores a clustering result against the true clusters. These are the same metrics as
    scikit-learn's rand_score, adjusted_rand_score, normalized_mutual_info_score, and
    adjusted_mutual_info_score, but calculated all together since they are derived from the
    same counts.
    
    Parameters:
        trueLabels / testLabels -- lists of integers giving the cluster number of each
                                   sequence, with sequences being in the same order.
    Returns:
        scores -- a dictionary with keys 'RI', 'ARI', 'NMI', and 'AMI' and float values.
    '''
    n = len(trueLabels)
    if n == 0 or n != len(testLabels):
        raise ValueError("True and test labels must be the same length, and must not be empty")
    
    # Count the size of each cluster and of the overlaps between true and test clusters
    _, trueIndex, a = np.unique(trueLabels, return_inverse=True, return_counts=True)
    _, testIndex, b = np.unique(testLabels, return_inverse=True, return_counts=True)
    _, nij = np.unique(trueIndex.astype(np.int64) * len(b) + testIndex, return_counts=True)
    
    # Handle identical clusterings
    if len(nij) == len(a) == len(b):
        return { "RI": 1.0, "ARI": 1.0, "NMI": 1.0, "AMI": 1.0 }
    
    # Calculate Rand scores from the number of sequence pairs that are clustered together
    count_pairs = lambda sizes: int(np.sum(sizes * (sizes - 1) // 2))
    allPairs = n * (n - 1) // 2
    truePairs, testPairs, bothPairs = count_pairs(a), count_pairs(b), count_pairs(nij)
    ri = (allPairs + 2*bothPairs - truePairs - testPairs) / allPairs
    
    expectedPairs = truePairs * testPairs / allPairs
    ari = (bothPairs - expectedPairs) / ((truePairs + testPairs) / 2 - expectedPairs)
    
    # Calculate mutual information scores
    entropy = lambda sizes: float(np.log(n) - np.sum(sizes * np.log(sizes)) / n)
    trueEntropy, testEntropy = entropy(a), entropy(b)
    meanEntropy = (trueEntropy + testEntropy) / 2
    mi = max(trueEntropy + testEntropy - entropy(nij), 0.0)
    nmi = mi / meanEntropy
    
    # Handle cases where any clustering is expected to be equally good
    "AMI is exactly zero here, but calculating it would give floating point noise"
    if 1 in (len(a), len(b)) or n in (len(a), len(b)):
        ami = 0.0
    else:
        emi = expected_mutual_information(a, b)
        ami = (mi - emi) / (meanEntropy - emi)
    
    return { "RI": ri, "ARI": ari, "NMI": nmi, "AMI": ami }

def warn_if_uninformative(trueLabels):
    '''
    Prints a warning if no true cluster has multiple sequences, as ARI and AMI
    are then unable to tell a good clustering from a bad one.
    '''
    if len(set(trueLabels)) == len(trueLabels):
        print("WARNING: every true cluster contains just one sequence. ARI and AMI will be zero for any " +
              "result that isn't perfect, and hence should not be used to compare results with this annotation.")

def write_scores(fileOut, scores):
    fileOut.write(f"Rand Index Score\t{scores['RI']}\n")
    fileOut.write(f"Adjusted Rand Index Score\t{scores['ARI']}\n")
    fileOut.write(f"NMI Score\t{scores['NMI']}\n")
    fileOut.write(f"AMI Score\t{scores['AMI']}\n")

def print_scores(scores):
    print(f"Rand Index Score = {scores['RI']}; Adjusted Rand Index Score = {scores['ARI']}; " + 
          f"NMI score = {scores['NMI']}; AMI score = {scores['AMI']}; see output file for more details")

## Main
def main():
    # User input
    usage = """%(prog)s is a utility program intended for two primary purposes.
    
    Firstly, it can be used to test CD-HIT's, BINge's, or Corset's clustering on an existing 
    genome annotation. Provide a GFF3 file for a species with a high-quality annotation inclusive
    of alternatively spliced isoforms. Additionally, provide the .clstr of CD-HIT, the .tsv
    output of BINge, or the Corset results-clusters.txt that you've run beforehand on the 
    isoform transcripts for that same genome. This script will then assess how well the 
    clusterer was able to re-discover the gene groupings.
    
    Secondly, it can be used to fine-tune CD-HIT's parameters prior to BINge's clustering.
    Specifically, the final step of BINge clustering can use CD-HIT to cluster any
    unbinned sequences de novo, without using the genome. Having CD-HIT correctly tuned
    to render good results is important for the reliability of its results.
    
    Note that (for the second purpose) the identity value may be difficult to assess when
    performing multi-subspecies clustering as that will necessitate a lower identity threshold
    than what would provide optimal results when clustering same species genes. But the remaining
    parameters should hold true.
    
    Note: you must specify which program generaed the clustering output file. The Corset file format
    is a TSV without header with two columns; the first contains sequence IDs, and the second contains
    the cluster labels. This can be hackily coopted if needed.
    """
    p = argparse.ArgumentParser(description=usage)
    # Required
    p.add_argument("-g", dest="gff3File",
                   required=True,
                   help="Input the GFF3 annotation file")
    p.add_argument("-c", dest="clusterFile",
                   required=True,
                   help="Input the CD-HIT or BINge cluster file")
    p.add_argument("-o", dest="outputFileName",
                   required=True,
                   help="Output file name for text results")
    p.add_argument("-p", dest="clusterer",
                   required=True,
                   choices=["binge", "cdhit", "corset", "pantools",
                            "mmseqs", "orthofinder", "sonicparanoid"],
                   help="Specify which clusterer's results you are providing.")
    # Optional
    p.add_argument("--seq_prefix", dest="seqPrefix",
                   required=False,
                   help="""Optionally, if your GFF3 has a prefix before all its sequence
                   IDs that is not seen in your FASTA file of transcripts, specify that here.
                   For example, with NCBI GenBank genomes, it's not uncommon for the transcript
                   FASTA file to have IDs like 'XM_009121514.3' but the GFF3 would index that
                   as 'rna-XM_009121514.3'. So you would specify 'rna-' here to address that.""",
                   default="")
    p.add_argument("--beTolerant", dest="beTolerant",
                   required=False,
                   action="store_true",
                   help="""Optionally, if you are finding that this script errors out when 
                   comparing the number of sequences in your GFF3 to your cluster file, you
                   can provide this flag to prevent the error and make this program tolerant
                   to differences between the GFF3 and cluster file. You should only do this
                   if you find that the errors are not significant!""",
                   default=False)
    p.add_argument("--noMRNA", dest="noMRNA",
                   required=False,
                   action="store_true",
                   help="""Optionally, if your genome is bacterial or archaeal, then your GFF3
                   likely does not have mRNA features; it lists CDS directly under the gene
                   feature. Specify this flag to allow for that behaviour ONLY if you are
                   looking at one of these organisms.""",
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
    
    # Parse the GFF3 file to use its genes as our true labels
    trueDict, numGeneClusters, numFeatures = parse_gff3_gene_clusters(args.gff3File, args.noMRNA)
    print(f"I see {numFeatures} {'gene' if args.noMRNA else 'mRNA'} features in the GFF3")
    print(f"From that, I've found {len(trueDict)} testable features")
    
    # Parse the cluster file to get our test labels
    "Any sequences that aren't in our trueDict are dropped, as we need the same sequences for comparison"
    if args.clusterer == "binge":
        testDict, numDropped = parse_binge_clusters(args.clusterFile, trueDict, args.sequenceFile, args.seqPrefix)
    else:
        if args.clusterer == "cdhit":
            clusterDict = CDHIT.parse_clstr_file(args.clusterFile)
        elif args.clusterer == "corset":
            clusterDict = parse_corset_clusters(args.clusterFile)
        elif args.clusterer == "mmseqs":
            clusterDict = parse_mmseqs_clusters(args.clusterFile)
        elif args.clusterer == "orthofinder":
            clusterDict = parse_orthofinder_clusters(args.clusterFile, args.orthofinderName)
        elif args.clusterer == "sonicparanoid":
            clusterDict = parse_sonicparanoid_clusters(args.clusterFile, args.orthofinderName)
        elif args.clusterer == "pantools":
            clusterDict = parse_pantools_clusters(args.clusterFile)
        else:
            raise NotImplementedError()
        testDict, numDropped = flip_clusters(clusterDict, trueDict, args.seqPrefix)
    print(f"Dropped {numDropped} sequences from the cluster file as they have no match in the GFF3")
    
    # Ensure that things are okay, exiting if they are not
    check_sequence_counts(len(trueDict), len(testDict), args.beTolerant)
    
    # Derive clustering labels for comparison
    testList = list(testDict.values())
    trueList = [ trueDict[seqID] for seqID in testDict ]
    warn_if_uninformative(trueList)
    
    # Score the clustering result
    scores = score_clusters(trueList, testList)
    
    # Write and print output
    with open(args.outputFileName, "w") as fileOut:
        # Write header
        fileOut.write("#evaluate_clustering.py clustering comparison results\n")
        
        # Write details
        fileOut.write(f"Annotation file\t{args.gff3File}\n")
        fileOut.write(f"Cluster file\t{args.clusterFile}\n")
        fileOut.write(f"Number of testable mRNAs in annotation\t{len(trueList)}\n")
        fileOut.write(f"Number of testable genes in annotation\t{numGeneClusters}\n")
        fileOut.write(f"Number of predicted clusters\t{len(set(testList))}\n")
        write_scores(fileOut, scores)
    print_scores(scores)
    
    print("Program completed successfully!")

if __name__ == "__main__":
    main()
