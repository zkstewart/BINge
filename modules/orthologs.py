import os, sys

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from external import run_program

ORTHOLOG_COVERAGE = 0.5 # this much of both proteins must align for them to be considered as orthologs

def get_placed_genomes(placementsList):
    '''
    Finds which genomes each sequence has been placed on.
    
    Parameters:
        placementsList -- a list containing a GenomePlacements object for each genome.
    Returns:
        placedGenomes -- a dictionary where keys are sequence keys i.e., (prefix, seqID) tuples, and
                         values are integers in which each bit indicates placement on a genome. This
                         means that sequences have a genome in common if 'x & y' is not 0.
    '''
    placedGenomes = {}
    for index, placements in enumerate(placementsList):
        for seqKey in placements.seqKeys:
            placedGenomes[seqKey] = placedGenomes.get(seqKey, 0) | (1 << index)
    return placedGenomes

def get_cluster_genomes(clusters, placedGenomes):
    '''
    Finds which genomes were used for placing any of the sequences in each cluster.
    
    Parameters:
        clusters -- a dictionary where keys are integers, and values contain sequence keys.
        placedGenomes -- a dictionary as obtained from get_placed_genomes().
    Returns:
        clusterGenomes -- a dictionary where keys are the same as in clusters, and values are
                          integers of the same format as in placedGenomes.
    '''
    clusterGenomes = {}
    for clusterNum, seqKeys in clusters.items():
        genomes = 0
        for seqKey in seqKeys:
            genomes |= placedGenomes.get(seqKey, 0)
        clusterGenomes[clusterNum] = genomes
    return clusterGenomes

def find_orthologous_clusters(clusters, clusterGenomes, proteinRecords, mmseqsDir, threads, tmpDir, bingeTmpDir):
    '''
    Finds clusters that contain orthologous sequences according to their proteins being
    reciprocal best matches i.e., the best match for sequence A among another input file's sequences is
    sequence B, and the best match for B among the sequences of A's file is A.
    
    Parameters:
        clusters -- a dictionary where keys are integers, and values contain sequence keys.
        clusterGenomes -- a dictionary as obtained from get_cluster_genomes().
        proteinRecords -- a FastaCollection for instant lookup of protein sequences.
        mmseqsDir -- a string indicating the location where the mmseqs executable is found.
        threads -- a positive integer for how many threads to use when running MMseqs2.
        tmpDir -- a string location for where MMseqs2 should write temp files.
        bingeTmpDir -- a string location for where the main BINge run is happening
                       and its temporary files should be written.
    Returns:
        orthologs -- a dictionary where keys are pairs of cluster numbers as tuples (lowest number first),
                     and values are the highest bitscore of any orthologs that they contain.
    '''
    # Find the longest protein that each input file has in each cluster
    representatives = [] # list of (cluster number, input file, sequence key) tuples
    for clusterNum, seqKeys in sorted(clusters.items()):
        longest = {}
        for seqKey in sorted(seqKeys):
            length = len(proteinRecords[seqKey])
            if length > longest.get(seqKey[0], (-1, None))[0]:
                longest[seqKey[0]] = (length, seqKey)
        representatives.extend( (clusterNum, prefix, seqKey) for prefix, (_, seqKey) in longest.items() )
    if len({ prefix for _, prefix, _ in representatives }) < 2:
        return {} # there are no other input files to have orthologs in
    
    # Limit our search to clusters that have the potential to join another
    """If two clusters have a genome in common, then we already know that they belong in different places.
    Hence, those with sequences on every genome can only join with a cluster that has none. They don't need to
    be searched for unless we find that they're the best match of such a cluster."""
    combinations = set(clusterGenomes.values())
    allGenomes = 0
    for genomes in combinations:
        allGenomes |= genomes
    canJoin = { x for x in combinations if x != allGenomes and any( x & y == 0 for y in combinations ) }
    queries = [ index for index, (clusterNum, _, _) in enumerate(representatives) if clusterGenomes[clusterNum] in canJoin ]
    
    # Search for matches
    os.makedirs(tmpDir, exist_ok=True)
    targetFile = os.path.join(bingeTmpDir, "tmp_BINge_ortholog_targets.fasta")
    try:
        _write_proteins(targetFile, range(len(representatives)), representatives, proteinRecords)
        bestMatches = _find_best_matches(queries, targetFile, representatives, proteinRecords, mmseqsDir, threads,
                                         tmpDir, bingeTmpDir)
        
        isUnplaced = lambda index: clusterGenomes[representatives[index][0]] == 0
        otherQueries = { -target for (query, _), (_, target, _) in bestMatches.items() if isUnplaced(query) }.difference(queries)
        bestMatches.update(_find_best_matches(sorted(otherQueries), targetFile, representatives, proteinRecords, mmseqsDir,
                                              threads, tmpDir, bingeTmpDir))
    finally:
        if os.path.exists(targetFile):
            os.unlink(targetFile)
    
    # Find which are reciprocal
    orthologs = {}
    for (query, _), (bitscore, target, coverage) in bestMatches.items():
        queryCluster, queryPrefix, _ = representatives[query]
        targetCluster = representatives[-target][0]
        reciprocal = bestMatches.get((-target, queryPrefix))
        if reciprocal != None and -reciprocal[1] == query and coverage >= ORTHOLOG_COVERAGE and queryCluster != targetCluster:
            pair = (min(queryCluster, targetCluster), max(queryCluster, targetCluster))
            orthologs[pair] = max(bitscore, orthologs.get(pair, 0))
    return orthologs

def _write_proteins(fastaFile, indices, representatives, proteinRecords):
    with open(fastaFile, "w") as fileOut:
        for index in indices:
            fileOut.write(f">{index}\n{str(proteinRecords[representatives[index][2]])}\n")

def _find_best_matches(queries, targetFile, representatives, proteinRecords, mmseqsDir, threads, tmpDir, bingeTmpDir):
    '''
    Parameters:
        queries -- a list of integers indicating which of the representatives to search with.
        targetFile -- a string indicating the location of a FASTA file with all representatives.
        representatives -- a list of (cluster number, input file, sequence key) tuples.
        (others) -- see find_orthologous_clusters()
    Returns:
        bestMatches -- a dictionary where keys are tuples of (query index, input file), and values
                       are tuples describing the best match for this query among the sequences of this
                       input file as (bitscore, negative of the target's index, coverage).
    '''
    if len(queries) == 0:
        return {}
    
    queryFile = os.path.join(bingeTmpDir, "tmp_BINge_ortholog_queries.fasta")
    searchFile = os.path.join(bingeTmpDir, "tmp_BINge_ortholog_search.tsv")
    try:
        _write_proteins(queryFile, queries, representatives, proteinRecords)
        cmd = [
            os.path.join(mmseqsDir, "mmseqs"), "easy-search", queryFile, targetFile, searchFile, tmpDir,
            "--search-type", "1", "-s", "4", "-e", "1e-10", "--max-seqs", "50", "--threads", threads,
            "--format-output", "query,target,bits,qcov,tcov", "--remove-tmp-files", "1"
        ]
        print("# MMseqs2 searching for orthologs with: " + " ".join(map(str, cmd)))
        run_program(cmd, "MMseqs2 search of orthologs")
        
        bestMatches = {}
        with open(searchFile, "r") as fileIn:
            for line in fileIn:
                query, target, bitscore, queryCoverage, targetCoverage = line.rstrip("\r\n").split("\t")
                query, target = int(query), int(target)
                prefix = representatives[target][1]
                if prefix != representatives[query][1]:
                    "The target is negative so that ties are broken in favour of the lowest number"
                    match = (float(bitscore), -target, min(float(queryCoverage), float(targetCoverage)))
                    if match > bestMatches.get((query, prefix), (-1,)):
                        bestMatches[query, prefix] = match
        return bestMatches
    finally:
        for fileName in [queryFile, searchFile]:
            if os.path.exists(fileName):
                os.unlink(fileName)

def join_orthologous_clusters(clusterGenomes, orthologs):
    '''
    Decides which clusters should be joined. This occurs only if none of their sequences were placed
    on the same genome. If they were, then their locations are better evidence of whether
    they are the same gene, and the clusters have been kept apart because of it.
    
    Parameters:
        clusterGenomes -- a dictionary as obtained from get_cluster_genomes().
        orthologs -- a dictionary as obtained from find_orthologous_clusters().
    Returns:
        joinedClusters -- a dictionary where keys and values are both cluster numbers, indicating which
                          cluster each should be joined into; clusters that aren't joined, or which
                          others are being joined into, are not included.
    '''
    joinedClusters = {}
    genomes = dict(clusterGenomes)
    def find(clusterNum):
        while clusterNum in joinedClusters:
            clusterNum = joinedClusters[clusterNum]
        return clusterNum
    
    "Begin with the most similar, since each join limits what is able to join afterwards"
    for pair, _ in sorted(orthologs.items(), key = lambda x: (-x[1], x[0])):
        keep, remove = sorted(map(find, pair))
        if keep != remove and genomes[keep] & genomes[remove] == 0:
            joinedClusters[remove] = keep
            genomes[keep] |= genomes[remove]
    return { clusterNum: find(clusterNum) for clusterNum in joinedClusters }
