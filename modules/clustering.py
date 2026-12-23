import os, sys, random, time
from collections import Counter
from hashlib import sha256

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from mmseqs import MM_Cascade, MM_Linclust, MM_DB
from external import run_program
from overlaps import MAJORITY, MAX_CHIMERA_OVERLAP

UNBINNED_IDENTITY = 0.98 # groups isoforms and near-identical copies of a gene, but not much else
JOIN_COVERAGE = 0.5 # this much of an unbinned sequence must align to a binned one for them to be clustered together

def get_hash_for_input_sequences(inObject, randomHash=True, maxLength=20):
    '''
    The function can be guaranteed to produce a truly random hash, or produce something
    consistent. Randomness is good for truly temporary files; consistency can be useful
    for dealing with files that might persist.
    
    Function has been copied from the original in ZS_SeqIO.Conversion to avoid importing
    ZS_SeqIO just for this function.
    
    Parameters:
        inObject -- a FASTA, FastASeq, SeqRecord, or string pointing to an existing FASTA format file
        randomHash -- a boolean indicating whether we want the hash to be consistent when
                    qt is the same (True), or produce truly randomised results always (False)
        maxLength -- an integer for the maximum length of the hash string you want returned
    '''
    assert isinstance(randomHash, bool), \
        "randomHash value must be True or False"
    assert isinstance(maxLength, int) and maxLength > 0, \
        "maxLength must be an integer greater than zero"
    
    # Get a string for hash building
    if isinstance(inObject, str):
        strForHash = inObject
    elif type(inObject).__name__ == "SeqRecord":
        strForHash = inObject.id + str(inObject.seq)[0:1000]
    elif hasattr(inObject, "isFASTA") and inObject.isFASTA is True:
        strForHash = ""
        for FastASeq_obj in inObject:
            strForHash += FastASeq_obj.id
            strForHash += FastASeq_obj.seq[0:1000]
            strForHash = sha256(bytes(strForHash, 'utf-8')).hexdigest()
    elif hasattr(inObject, "isFastASeq") and inObject.isFastASeq is True:
        strForHash = inObject.id + inObject.seq[0:1000]
    else:
        raise ValueError("get_hash_for_input_sequences can't handle the given object type")
    
    # Get the hash in a randomised or non-randomised way
    if randomHash is True:
        tmpHash = sha256(bytes(strForHash + str(time.time()) + str(random.randint(0, 100000)), 'utf-8') ).hexdigest()
    else:
        tmpHash = sha256(bytes(strForHash, 'utf-8')).hexdigest()
    
    return tmpHash[0:maxLength]

def write_unbinned_fasta(unbinnedIDs, transcriptRecords, tmpDir):
    '''
    A helper function which creates a temporary FASTA file containing all unbinned
    sequences. This file will be used for clustering, after which it can be deleted.
    
    Sequences are written with temporary IDs, since sequence IDs are only unique within
    each input file (and so could collide here), and external clusterers may alter IDs
    with unusual characters.

    Parameters:
        unbinnedIDs -- a set containing sequence keys that exist in transcriptRecords
                       which should be clustered with an external algorithm.
        transcriptRecords -- a FastaCollection for instant lookup of sequences.
        tmpDir -- a string location for where this script should write temp files.
    Returns:
        tmpFileName -- a string indicating the location of the written FASTA file.
        tmpIDs -- a dictionary linking temporary IDs (keys) to sequence keys (values).
    '''
    # Generate a temporary FASTA file containing unbinned transcripts
    tmpFileName = os.path.join(tmpDir, "tmp_BINge_unbinned_{0}.fasta".format(
        get_hash_for_input_sequences(str(transcriptRecords))
        )
    )
    tmpIDs = {}
    with open(tmpFileName, "w") as fileOut:
        for index, seqKey in enumerate(sorted(unbinnedIDs)): # sort for consistent results
            tmpID = f"seq{index}"
            tmpIDs[tmpID] = seqKey

            record = transcriptRecords[seqKey]
            fileOut.write(f">{tmpID}\n{str(record)}\n")

    return tmpFileName, tmpIDs

def cluster_unbinned_sequences(unbinnedIDs, transcriptRecords, args, tmpDir, bingeTmpDir):
    '''
    Runs MMseqs2 on the unbinned sequences in order to assign them to a cluster.
    It's not ideal, but the alternative is to exclude these sequences which may
    not be in line with the user's aims. By noting the source of clustering in
    the output file, they can decide if they'd like to exclude these or not.
    
    Parameters:
        unbinnedIDs -- a set containg sequence keys that exist in transcriptRecords
                       which should be clustered with an external algorithm.
        transcriptRecords -- a FastaCollection for instant lookup of sequences.
        args -- an argparse ArgumentParser object with attributes as set by BINge's
                main argument parsing process.
        tmpDir -- a string location for where MMseqs2 should write temp files.
        bingeTmpDir -- a string location for where the main BINge run is happening
                       and its temporary files should be written.
    Returns:
        resultClusters -- a dictionary where keys are integers from 0 -> n, and values
                          are lists of sequence keys.
    '''
    # Generate a temporary FASTA file containing unbinned transcripts
    tmpFileName, tmpIDs = write_unbinned_fasta(unbinnedIDs, transcriptRecords, bingeTmpDir)
    
    # Cluster the unbinned transcripts depending on BINge parameters
    resultClusters = mmseqs_clustering(tmpFileName, args.unbinnedClusterer, 
                                       args.mmseqsDir, tmpDir,
                                       args.threads, args.mmseqsEvalue, UNBINNED_IDENTITY,
                                       args.mmseqsCoverage, args.mmseqsMode,
                                       args.mmseqsSensitivity, args.mmseqsSteps)
    
    # Clean up temporary file
    os.unlink(tmpFileName)

    # Convert temporary IDs back into sequence keys
    resultClusters = {
        clusterNum: [ tmpIDs[tmpID] for tmpID in clusterIDs ]
        for clusterNum, clusterIDs in resultClusters.items()
    }

    # Return cluster dictionary results
    return resultClusters

def search_binned_sequences(unbinnedIDs, binnedClusters, transcriptRecords, mmseqsDir, threads,
                            tmpDir, bingeTmpDir):
    '''
    Finds which binned clusters are similar to each unbinned sequence.
    
    Parameters:
        unbinnedIDs -- a set containing sequence keys that BINge was unable to bin.
        binnedClusters -- a dictionary where keys are integers, and values are sets of
                          sequence keys that BINge has binned.
        transcriptRecords -- a FastaCollection for instant lookup of sequences.
        mmseqsDir -- a string indicating the location where the mmseqs executable is found.
        threads -- a positive integer for how many threads to use when running MMseqs2.
        tmpDir -- a string location for where MMseqs2 should write temp files.
        bingeTmpDir -- a string location for where the main BINge run is happening
                       and its temporary files should be written.
    Returns:
        matches -- a dictionary linking sequence keys to a list of dictionaries, one for each
                   binned cluster that it matched, ordered from best to worst with details of:
                       cluster -- an integer, being a key in binnedClusters.
                       identity -- a float of the percentage identity.
                       start / end -- integers for where the match occurs in the unbinned sequence.
                       coverage -- a float for the proportion of the unbinned sequence that matched.
                       clusterCoverage -- a float for the proportion of the cluster's sequence that matched.
    '''
    if len(unbinnedIDs) == 0 or len(binnedClusters) == 0:
        return {}
    
    queryFile, tmpIDs = write_unbinned_fasta(unbinnedIDs, transcriptRecords, bingeTmpDir)
    targetFile = f"{queryFile}.binned"
    searchFile = f"{queryFile}.search"
    os.makedirs(tmpDir, exist_ok=True)
    try:
        # Write the longest sequence that each input file has in each binned cluster
        with open(targetFile, "w") as fileOut:
            for clusterNum, seqKeys in binnedClusters.items():
                longest = {}
                for seqKey in sorted(seqKeys):
                    record = transcriptRecords[seqKey]
                    if seqKey[0] not in longest or len(record) > len(longest[seqKey[0]]):
                        longest[seqKey[0]] = record
                for index, record in enumerate(longest.values()):
                    fileOut.write(f">{clusterNum}_{index}\n{str(record)}\n")
        
        # Search for matches
        cmd = [
            os.path.join(mmseqsDir, "mmseqs"), "easy-search", queryFile, targetFile, searchFile, tmpDir,
            "--search-type", "3", "--strand", "1", # sequences are all CDS in their sense orientation
            "-s", "5.7", "-e", "1e-10", "--max-seqs", "50", "--threads", threads,
            "--format-output", "query,target,fident,bits,qstart,qend,qcov,tcov", "--remove-tmp-files", "1"
        ]
        print("# MMseqs2 searching for binned relatives of unbinned sequences with: " + " ".join(map(str, cmd)))
        run_program(cmd, "MMseqs2 search of unbinned sequences")
        
        # Get the best match to each cluster
        bestMatches = {}
        with open(searchFile, "r") as fileIn:
            for line in fileIn:
                query, target, identity, bitscore, start, end, coverage, clusterCoverage = line.rstrip("\r\n").split("\t")
                match = (float(bitscore), float(identity), int(target.split("_")[0]), int(start), int(end),
                         float(coverage), float(clusterCoverage))
                theseMatches = bestMatches.setdefault(tmpIDs[query], {})
                theseMatches[match[2]] = max(match, theseMatches.get(match[2], match))
    finally:
        for fileName in [queryFile, targetFile, searchFile]:
            if os.path.exists(fileName):
                os.unlink(fileName)
    
    return {
        seqKey: [
            { "cluster": cluster, "identity": identity * 100, "start": start, "end": end,
              "coverage": coverage, "clusterCoverage": clusterCoverage }
            for _, identity, cluster, start, end, coverage, clusterCoverage in sorted(theseMatches.values(), reverse=True)
        ]
        for seqKey, theseMatches in bestMatches.items()
    }

def find_unbinned_chimeras(matches, minIdentity):
    '''
    Finds unbinned sequences that contain more than one gene. Chimeras made from genes that are
    distant to each other can't be placed in a genome, so are not found when clustering
    binned sequences.
    
    As for binned sequences, a chimera contains more than half of the sequence from
    two different clusters, with these being in separate parts of the chimera.
    
    Parameters:
        matches -- a dictionary as obtained from search_binned_sequences().
        minIdentity -- a float in the range 0.0 -> 100.0 with the lowest percentage identity to
                       consider two sequences as being the same gene.
    Returns:
        chimeras -- a set containing the sequence keys of chimeras.
    '''
    chimeras = set()
    for seqKey, theseMatches in matches.items():
        genes = [ x for x in theseMatches if x["identity"] >= minIdentity and x["clusterCoverage"] > MAJORITY ]
        for match in genes[1:]:
            best = genes[0]
            overlap = min(best["end"], match["end"]) - max(best["start"], match["start"]) + 1
            shortest = min( x["end"] - x["start"] + 1 for x in [best, match] )
            if overlap < (MAX_CHIMERA_OVERLAP * shortest):
                chimeras.add(seqKey)
                break
    return chimeras

def join_unbinned_clusters(unbinnedClusters, matches, minIdentity):
    '''
    Finds clusters of unbinned sequences that belong with an existing binned cluster. This
    occurs when a sequence's gene is missing from the genome(s) or is too different to be placed,
    but its orthologs or other isoforms were placed successfully.
    
    Unbinned clusters are joined as a whole. At least half of the sequences must have their best
    match with the same binned cluster.
    
    Parameters:
        unbinnedClusters -- a dictionary where keys are integers, and values are lists of
                            sequence keys, as obtained from cluster_unbinned_sequences().
        matches -- a dictionary as obtained from search_binned_sequences().
        minIdentity -- a float in the range 0.0 -> 100.0 with the lowest percentage identity to
                       consider two sequences as belonging to the same cluster.
    Returns:
        joinedClusters -- a dictionary linking the keys of unbinnedClusters to the number of the
                          binned cluster they belong with; unbinned clusters are not included
                          if they do not belong with any.
    '''
    joinedClusters = {}
    for unbinnedNum, seqKeys in unbinnedClusters.items():
        votes = Counter()
        for seqKey in seqKeys:
            if seqKey in matches:
                best = matches[seqKey][0]
                if best["identity"] >= minIdentity and best["coverage"] >= JOIN_COVERAGE:
                    votes[best["cluster"]] += 1
        if len(votes) > 0:
            binnedNum = max(votes, key = lambda x: (votes[x], -x)) # break ties consistently
            if votes[binnedNum] >= (len(seqKeys) / 2):
                joinedClusters[unbinnedNum] = binnedNum
    return joinedClusters

def mmseqs_clustering(fastaFile, algorithm, mmseqsDir, tmpDir, threads, evalue, identity,
                      coverage, mode, sensitivity, steps):
    '''
    Parameters:
        fastaFile -- a FASTA file containing nucleotide sequences for clustering.
        algorithm -- a string in the list ["mmseqs-cascade", "mmseqs-linclust"] indicating
                     which clustering algorithm should be used.
        mmseqsDir -- a string indicating the location where the mmseqs executable is found.
        tmpDir -- a string location for where MMseqs2 should keep temp files.
        threads -- a positive integer for how many threads to use when running MMseqs2
                   clustering.
        evalue -- a positive float with a minimum of 0.0 controlling the E-value threshold
                  for clustering.
        identity -- a positive float in the range 0.0 -> 1.0 controlling the sequence identity
                    threshold for clustering.
        coverage -- a positive float in the range 0.0 -> 1.0 controlling the amount of aligned
                    residues in both shorter and longer sequences.
        mode -- a string in the list ["set-cover", "connected-component", "greedy"],
                corresponding to modes 0, 1, and 2,3 of MMseqs2.
    '''
    # Generate the MMseqs2 sequence database
    mmDB = MM_DB(fastaFile, mmseqsDir, tmpDir, "nucleotide", threads)
    mmDB.generate()
    mmDB.index()
    
    # Cluster the unbinned transcripts
    if algorithm == "mmseqs-cascade":
        clusterer = MM_Cascade(
            mmDB, evalue, identity, coverage,
            mode, threads, tmpDir,
            sensitivity, steps
        )
    else:
        clusterer = MM_Linclust(
            mmDB, evalue, identity, coverage,
            mode, threads, tmpDir
        )
    clusterer.cluster()
    
    # Generate the tabular output
    tableOutputDir = os.path.dirname(fastaFile) # derives the bingeTmpDir value from cluster_unbinned_sequences() without needing to pass it in
    tmpFileName = os.path.join(tableOutputDir, f"tmp_BINge_mms2clusttable_{get_hash_for_input_sequences(fastaFile)}.tsv")
    tmpOkFileName = f"{tmpFileName}.ok"
    clusterer.tabulate(tmpFileName)
    if not os.path.exists(tmpOkFileName):
        raise FileNotFoundError(f"Cluster result tabulation appears to have failed as the '.ok' file was not found for '{tmpFileName}'")
    
    # Parse it into a form that BINge can use
    resultClusters = clusterer.parse_tsv(tmpFileName)
    
    # Clean up temporary files
    os.unlink(tmpFileName) # clean up tabular output
    os.unlink(tmpOkFileName) # clean up tabular output
    mmDB.clean_all() # clean up sequence database generation and indexing
    clusterer.clean_all() # clean up clustering outputs
    
    # Return cluster dictionary results
    return resultClusters
