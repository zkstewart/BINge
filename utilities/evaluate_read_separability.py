#!/usr/bin/env python3
# evaluate_read_separability.py

# Utility program to evaluate a clustering solution according to
# whether reads can be mapped uniquely to each cluster. This is
# an alternative to evaluate_clustering.py, which penalises programs
# for clustering genes that are too similar to be distinguished.

import os, argparse, sys
import numpy as np
from scipy.sparse import csr_matrix, triu
from scipy.sparse.csgraph import connected_components

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.gff3 import parse_gff3_gene_clusters
from modules.parsing import open_text_file
from utilities.evaluate_clustering import add_shared_arguments, parse_clusters, \
    print_scores, score_clusters, validate_args, warn_if_uninformative, write_scores

"Used to give each stretch of sequence a (practically) unique number"
HASH_BASE = np.uint64(0x9E3779B97F4A7C15)
HASH_BASE_INVERSE = np.uint64(pow(int(HASH_BASE), -1, 2**64))
BASE_VALUES = np.zeros(256, dtype=np.uint64) # 0 is for anything other than ACGT
for _base, _value in zip("ACGT", [0xA24BAED4963EE407, 0x9FB21C651E98DF25, 0xD6E8FEB86659FD93, 0xC2B2AE3D27D4EB4F]):
    BASE_VALUES[ord(_base)] = BASE_VALUES[ord(_base.lower())] = _value

# Define functions
def validate_separability_args(args):
    validate_args(args)
    for fastaFile in args.fastaFiles:
        if not os.path.isfile(fastaFile):
            raise FileNotFoundError(f"Unable to locate the FASTA file '{fastaFile}'")
    if args.readLength < 1:
        raise ValueError("--readLength must be a positive integer value >= 1")
    if not 0 < args.shared <= 1:
        raise ValueError("--shared must be a value greater than 0, and less than or equal to 1")

def parse_fasta(fastaFiles):
    "Yields each sequence's ID and the sequence itself as bytes"
    for fastaFile in fastaFiles:
        seqID, lines = None, []
        with open_text_file(fastaFile) as fileIn:
            for line in fileIn:
                if line.startswith(">"):
                    if seqID != None:
                        yield seqID, "".join(lines).encode()
                    seqID, lines = line[1:].split(None, 1)[0], []
                else:
                    lines.append(line.strip())
        if seqID != None:
            yield seqID, "".join(lines).encode()

def hash_reads(sequence, readLength):
    '''
    Obtains a number for every possible read from a sequence, wherein two reads
    have the same number if they are identical.
    
    Parameters:
        sequence -- a bytes object of the sequence.
        readLength -- an integer for the length of reads.
    Returns:
        hashes -- a numpy array with a unique integer for each distinct read; reads with
                  ambiguous bases are left out.
    '''
    values = BASE_VALUES[np.frombuffer(sequence, dtype=np.uint8)]
    numReads = len(values) - readLength + 1
    if numReads < 1:
        return np.empty(0, dtype=np.uint64)
    
    # Calculate a rolling hash; these calculations intentionally overflow
    powers = np.cumprod(np.full(len(values), HASH_BASE), dtype=np.uint64)
    totals = np.r_[np.uint64(0), np.cumsum(values * powers, dtype=np.uint64)]
    inversePowers = np.cumprod(np.full(numReads, HASH_BASE_INVERSE), dtype=np.uint64)
    hashes = (totals[readLength:] - totals[:-readLength]) * inversePowers
    
    # Leave out reads with ambiguous bases
    ambiguous = np.r_[0, np.cumsum(values == 0)]
    return np.unique(hashes[ambiguous[readLength:] == ambiguous[:-readLength]])

def find_shared_reads(sequences, geneDict, readLength):
    '''
    Finds how many reads are identical between genes. Only reads from the same strand as
    the gene are considered.
    
    Parameters:
        sequences -- an iterable of (seqID, sequence) pairs.
        geneDict -- a dictionary where keys are sequence IDs and values are gene numbers.
        readLength -- an integer for the length of reads.
    Returns:
        geneI / geneJ -- numpy arrays indicating pairs of genes that share reads.
        shared -- a numpy array with the number of distinct reads that each pair shares, as a proportion
                  of those from whichever gene has the fewest.
        numFound -- an integer for the number of sequences that were in geneDict.
    '''
    # Get all distinct reads from each gene
    geneReads = {}
    numFound = 0
    for seqID, sequence in sequences:
        if seqID in geneDict:
            numFound += 1
            theseReads = geneReads.setdefault(geneDict[seqID], [])
            theseReads.append(hash_reads(sequence, readLength))
            if len(theseReads) > 4: # limit memory use for genes with many isoforms
                theseReads[:] = [np.unique(np.concatenate(theseReads))]
    
    # Locate reads that are found in multiple genes
    numGenes = max(geneDict.values()) + 1
    numReads = np.zeros(numGenes, dtype=np.int64)
    for gene in geneReads:
        geneReads[gene] = np.unique(np.concatenate(geneReads[gene]))
        numReads[gene] = len(geneReads[gene])
    genes = np.repeat(np.fromiter(geneReads, dtype=np.int32, count=len(geneReads)),
                      [ len(x) for x in geneReads.values() ])
    reads = np.concatenate([*geneReads.values(), np.empty(0, dtype=np.uint64)])
    del geneReads
    
    order = np.argsort(reads, kind="stable")
    genes, reads = genes[order], reads[order]
    isNew = np.r_[True, reads[1:] != reads[:-1]] if len(reads) > 0 else np.empty(0, dtype=bool)
    readNumber = np.cumsum(isNew) - 1
    isShared = np.bincount(readNumber)[readNumber] > 1 if len(reads) > 0 else isNew
    
    # Count how many are shared by each pair of genes
    genes, readNumber = genes[isShared], np.unique(readNumber[isShared], return_inverse=True)[1]
    matrix = csr_matrix((np.ones(len(genes), dtype=np.int64), (genes, readNumber)),
                        shape=(numGenes, max(readNumber, default=0) + 1))
    counts = triu(matrix @ matrix.T, k=1).tocoo()
    return counts.row, counts.col, counts.data / np.minimum(numReads[counts.row], numReads[counts.col]), numFound

def group_genes(numGenes, geneI, geneJ, shared, threshold):
    '''
    Groups any genes that share enough reads with each other, whether directly or through
    another gene.
    
    Parameters:
        numGenes -- an integer for the number of genes.
        geneI / geneJ / shared -- see find_shared_reads().
        threshold -- a float for the proportion of reads that must be shared.
    Returns:
        groups -- a numpy array with the group number of each gene.
    '''
    isEnough = shared >= threshold
    graph = csr_matrix((np.ones(isEnough.sum(), dtype=bool), (geneI[isEnough], geneJ[isEnough])), shape=(numGenes, numGenes))
    return connected_components(graph, directed=False)[1]

## Main
def main():
    # User input
    usage = """%(prog)s can be used to assess if a clustering result is suitable for differential
    gene expression analysis. Genes should be in separate clusters if their expression can be measured
    in isolation, and in the same cluster if they are so similar that reads can't be mapped
    uniquely to one or the other.
    
    Provide a GFF3 file with a high-quality annotation, a FASTA file with its transcripts or CDS, and
    a clustering result which includes these sequences. This script finds how many of
    the possible reads from each gene are identical to those from other genes. Genes which share enough of
    their reads are treated as being the same gene, then the clustering result is scored
    in the same way as by evaluate_clustering.py.
    
    If you've used BINge, you will find FASTA files in the 'sequences' folder of your working
    directory e.g., 'annotations1.cds'. BINge_post maps reads to CDS, so this is recommended.
    
    Note that a large genome like that of human needs several gigabytes of memory.
    """
    p = argparse.ArgumentParser(description=usage)
    p.add_argument("-f", dest="fastaFiles",
                   required=True,
                   nargs="+",
                   help="Input one or more FASTA files with sequences of the mRNAs in the GFF3")
    add_shared_arguments(p)
    p.add_argument("--readLength", dest="readLength",
                   required=False,
                   type=int,
                   help="Optionally, specify the length of reads in base pairs (default=150)",
                   default=150)
    p.add_argument("--shared", dest="shared",
                   required=False,
                   type=float,
                   help="""Optionally, specify the proportion of a gene's reads which must be shared
                   with another gene for them to be treated as the same (default=0.75); this is
                   relative to the gene with the fewest possible reads""",
                   default=0.75)
    
    args = p.parse_args()
    validate_separability_args(args)
    
    # Parse the GFF3 and cluster files
    geneDict, numGenes, numFeatures = parse_gff3_gene_clusters(args.gff3File, args.noMRNA)
    print(f"I see {numFeatures} {'gene' if args.noMRNA else 'mRNA'} features in the GFF3")
    testDict, numDropped = parse_clusters(args, geneDict)
    print(f"Dropped {numDropped} sequences from the cluster file as they have no match in the GFF3")
    if len(testDict) == 0:
        raise ValueError("None of the sequences in the cluster file are found in the GFF3")
    
    # Find genes that can't be distinguished by reads
    sequences = ( (f"{args.seqPrefix}{seqID}", sequence) for seqID, sequence in parse_fasta(args.fastaFiles) )
    geneI, geneJ, shared, numFound = find_shared_reads(sequences, geneDict, args.readLength)
    print(f"Found {numFound} of these in the FASTA file(s)")
    if numFound == 0:
        raise ValueError("None of the sequences in the FASTA file(s) are found in the GFF3")
    groups = group_genes(numGenes, geneI, geneJ, shared, args.shared)
    
    # Score the clustering result
    testList = list(testDict.values())
    trueList = [ int(groups[geneDict[seqID]]) for seqID in testDict ]
    warn_if_uninformative(trueList)
    scores = score_clusters(trueList, testList)
    
    # Count genes that are absent from the clustering result
    "Scores are based on whichever sequences were clustered, so it's important to know if many weren't"
    numMissing = numGenes - len({ geneDict[seqID] for seqID in testDict })
    
    # Write and print output
    with open(args.outputFileName, "w") as fileOut:
        fileOut.write("#evaluate_read_separability.py clustering comparison results\n")
        fileOut.write(f"Annotation file\t{args.gff3File}\n")
        fileOut.write(f"FASTA file(s)\t{','.join(args.fastaFiles)}\n")
        fileOut.write(f"Cluster file\t{args.clusterFile}\n")
        fileOut.write(f"Read length\t{args.readLength}\n")
        fileOut.write(f"Proportion of reads shared to be the same gene\t{args.shared}\n")
        fileOut.write(f"Number of testable mRNAs in annotation\t{len(testList)}\n")
        fileOut.write(f"Number of genes in annotation\t{numGenes}\n")
        fileOut.write(f"Number of genes after grouping those with shared reads\t{len(set(groups.tolist()))}\n")
        fileOut.write(f"Number of genes missing from clusters\t{numMissing}\n")
        fileOut.write(f"Number of predicted clusters\t{len(set(testList))}\n")
        write_scores(fileOut, scores)
    print(f"Number of genes missing from clusters: {numMissing} of {numGenes}")
    print_scores(scores)
    
    print("Program completed successfully!")

if __name__ == "__main__":
    main()
