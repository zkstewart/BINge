import numpy as np
from scipy.sparse import bmat, csr_matrix, diags, triu
from scipy.sparse.csgraph import connected_components

"""Settings for clustering. These follow from a simple idea: sequences belong together if
they agree with each other more than they disagree."""
MAJORITY = 0.5 # groups are joined if their sequences overlap by more than this on average
MAX_CHIMERA_OVERLAP = 0.05 # two genes in a chimera should not overlap; this tolerates minor alignment differences
##
"These only limit memory use, and have no effect on results outside of extreme cases"
BLOCK_SIZE = 20000 # how many sequences to handle at a time
MAX_GROUP_SIZE = 15000 # groups with more overlapping sequences than this are made smaller before clustering
##
TOLERANCE = 1e-9

def cluster_by_overlap(placementsList):
    '''
    Clusters sequences according to how much they overlap in the genome(s) they're placed on.
    
    The overlap of two sequences is the number of bases where they overlap on the same strand, as
    a fraction of the shorter sequence. It's measured only within genomes that both sequences are
    placed on, since absence from a genome says nothing of how similar two sequences are.
    
    Average linkage clustering is used, wherein groups of sequences are joined if they overlap by
    more than half on average. This means that a few unusual sequences aren't enough to
    join two genes. Chimeras are then found and removed, see _find_chimeras().
    
    Results do not depend on the order of the inputs.
    
    Parameters:
        placementsList -- a list containing a GenomePlacements object for each genome.
    Returns:
        clusterDict -- a dictionary where keys are integers from 0 -> n, and values
                       are sets of sequence keys i.e., (prefix, seqID) tuples.
        chimeras -- a set of sequence keys for sequences that contain more than one gene.
    '''
    # Index sequences
    seqKeys = sorted(set( seqKey for placements in placementsList for seqKey in placements.seqKeys ))
    if len(seqKeys) == 0:
        return {}, set()
    seqIndex = { seqKey: index for index, seqKey in enumerate(seqKeys) }
    
    # Model how each placement, and each sequence, covers the genome
    placementCoverage, segmentLengths, segmentGenomes, owners = _get_coverage(placementsList, seqIndex)
    placementGenomes = np.repeat(np.arange(len(placementsList)), [ len(x) for x in placementsList ])
    seqCoverage = _binary(csr_matrix((np.ones(len(owners)), (owners, np.arange(len(owners)))),
                                     shape=(len(seqKeys), len(owners))) @ placementCoverage)
    
    # Divide sequences into groups which don't overlap each other at all, and order by these
    _, components = connected_components(bmat([[None, seqCoverage], [seqCoverage.T, None]]), directed=False)
    components = components[:len(seqKeys)]
    seqOrder = np.argsort(components, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(components[seqOrder]) != 0])
    
    # Cluster blocks of sequences to limit memory use, without dividing any group
    placementOrder = np.argsort(owners, kind="stable")
    placementStarts = np.searchsorted(owners[placementOrder], np.arange(len(seqKeys) + 1))
    
    clusterDict, chimeras = {}, set()
    blockStart = 0
    while blockStart < len(seqOrder):
        "End the block at the last group which fits, or after the first group if none fit"
        ends = np.r_[starts[starts > blockStart], len(seqOrder)]
        fits = ends[ends <= blockStart + BLOCK_SIZE]
        blockEnd = fits[-1] if len(fits) > 0 else ends[0]
        block = seqOrder[blockStart:blockEnd]
        blockStart = blockEnd
        
        # Extract the data relevant to this block
        blockPlacements = np.concatenate([ placementOrder[placementStarts[i]:placementStarts[i+1]] for i in block ])
        blockOwners = np.repeat(np.arange(len(block)), placementStarts[block+1] - placementStarts[block])
        blockCoverage = placementCoverage[blockPlacements]
        segments = np.unique(blockCoverage.indices)
        
        # Cluster these sequences
        labels, isChimera = _cluster_block(
            seqCoverage[block][:, segments], blockCoverage[:, segments], blockOwners,
            placementGenomes[blockPlacements], segmentLengths[segments], segmentGenomes[segments]
        )
        
        # Store results
        blockClusters = {}
        for seqNum, label, chimeric in zip(block.tolist(), labels.tolist(), isChimera.tolist()):
            if chimeric:
                chimeras.add(seqKeys[seqNum])
            else:
                blockClusters.setdefault(label, set()).add(seqKeys[seqNum])
        for cluster in blockClusters.values():
            clusterDict[len(clusterDict)] = cluster
    
    return clusterDict, chimeras

def _binary(matrix):
    "Sets all stored values to 1"
    matrix = matrix.tocsr()
    matrix.sum_duplicates()
    matrix.data = np.ones(len(matrix.data), dtype=np.float64)
    return matrix

def _get_coverage(placementsList, seqIndex):
    '''
    Divides each genome into segments, with a new segment beginning wherever any exon starts or
    ends. Each exon hence covers one or more whole segments, which lets us find the exact number of
    overlapping bases by simply adding up the lengths of the segments that are shared.
    
    Returns:
        coverage -- a sparse matrix with a row for each placement and a column for each segment.
        segmentLengths -- a numpy array with the length of each segment.
        segmentGenomes -- a numpy array with the genome that each segment is on.
        owners -- a numpy array with the index of the sequence that each placement belongs to.
    '''
    rows, columns, lengths, genomes, owners = [], [], [], [], []
    numPlacements, numSegments = 0, 0
    for genomeNum, placements in enumerate(placementsList):
        owners.extend( seqIndex[seqKey] for seqKey in placements.seqKeys )
        if len(placements.exons) > 0:
            # Convert exons to positions along a line containing both strands of every contig
            contig, strand, start, end, placementNum = placements.exons.T
            offset = (contig * 2 + strand) << 40
            start, end = offset + start, offset + end + 1
            
            # Find the segments covered by each exon
            boundaries = np.unique(np.r_[start, end])
            first, last = np.searchsorted(boundaries, start), np.searchsorted(boundaries, end)
            count = last - first
            rows.append(np.repeat(placementNum, count) + numPlacements)
            columns.append(np.repeat(first - np.r_[0, np.cumsum(count)[:-1]], count) + np.arange(count.sum()) + numSegments)
            lengths.append(np.diff(boundaries))
            
            "The space between contigs isn't covered by anything, but it's simpler to keep it as a segment"
            genomes.append(np.full(len(boundaries) - 1, genomeNum))
            numSegments += len(boundaries) - 1
        numPlacements += len(placements)
    
    coverage = _binary(csr_matrix((np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(columns))),
                                  shape=(numPlacements, numSegments)))
    return coverage, np.concatenate(lengths).astype(np.float64), np.concatenate(genomes), np.array(owners)

def _cluster_block(seqCoverage, placementCoverage, owners, placementGenomes, segmentLengths, segmentGenomes):
    '''
    Performs clustering for a manageable number of sequences.
    
    Parameters:
        seqCoverage / placementCoverage -- sparse matrices with a row for each sequence / placement and
                                           a column for each segment.
        owners -- a numpy array with the row of seqCoverage that each placement belongs to.
        placementGenomes / segmentGenomes -- numpy arrays with the genome of each placement / segment.
        segmentLengths -- a numpy array with the length of each segment.
    Returns:
        labels -- a numpy array with a cluster number for each sequence.
        isChimera -- a numpy array of booleans indicating if each sequence is a chimera.
    '''
    numSeqs = seqCoverage.shape[0]
    
    # Find how much of each sequence is placed on each genome
    genomes = np.unique(placementGenomes)
    lengths = np.stack([ seqCoverage @ np.where(segmentGenomes == genome, segmentLengths, 0) for genome in genomes ], axis=1)
    
    # Find how much sequences overlap
    weightedCoverage = (seqCoverage @ diags(segmentLengths)).tocsr()
    shared = triu(weightedCoverage @ seqCoverage.T, k=1).tocoo()
    i, j = shared.row, shared.col
    shorter = np.zeros(len(i))
    for column in range(len(genomes)):
        shorter += np.minimum(lengths[i, column], lengths[j, column]) # is 0 if either isn't on this genome
    overlap = shared.data / shorter
    
    # Cluster sequences, then find any chimeras
    labels = _average_linkage(numSeqs, i, j, overlap, lengths > 0)
    isChimera = _find_chimeras(labels, seqCoverage, placementCoverage, owners,
                               np.searchsorted(genomes, placementGenomes), segmentLengths, lengths)
    return labels, isChimera

def _average_linkage(numSeqs, i, j, overlap, isPlaced):
    '''
    Parameters:
        numSeqs -- an integer giving the number of sequences.
        i / j / overlap -- numpy arrays indicating pairs of sequences which overlap, and by how much.
        isPlaced -- a numpy array of booleans with a row for each sequence and column for each genome.
    Returns:
        labels -- a numpy array with a cluster number for each sequence.
    '''
    # Groups can only be joined if at least one pair overlaps enough
    cutoff = MAJORITY + TOLERANCE
    while True:
        enough = overlap > cutoff
        _, labels = connected_components(csr_matrix((np.ones(enough.sum()), (i[enough], j[enough])),
                                                    shape=(numSeqs, numSeqs)), directed=False)
        sizes = np.bincount(labels)
        if sizes.max() <= MAX_GROUP_SIZE or cutoff >= 1:
            break
        cutoff += 0.1 # only occurs with an extreme number of overlapping sequences
    
    # If all pairs overlap enough then there's nothing more to do
    within = labels[i] == labels[j]
    i, j, overlap = i[within], j[within], overlap[within]
    numEnough = np.bincount(labels[i[overlap > cutoff]], minlength=len(sizes))
    isMixed = (numEnough < sizes * (sizes - 1) // 2) & (sizes <= MAX_GROUP_SIZE)
    
    # Otherwise, resolve the group
    pairOrder = np.flatnonzero(isMixed[labels[i]])
    pairOrder = pairOrder[np.argsort(labels[i[pairOrder]], kind="stable")]
    boundaries = np.flatnonzero(np.r_[True, np.diff(labels[i[pairOrder]]) != 0, True]) if len(pairOrder) > 0 else []
    
    newLabels = labels.copy()
    nextLabel = len(sizes)
    position = np.zeros(numSeqs, dtype=np.int64)
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        pairs = pairOrder[start:end]
        members = np.unique(np.r_[i[pairs], j[pairs]])
        position[members] = np.arange(len(members))
        
        totals = np.zeros((len(members), len(members)))
        totals[position[i[pairs]], position[j[pairs]]] = overlap[pairs]
        totals += totals.T
        
        "Sequences that aren't on any of the same genomes can't be compared, and are left out of averages"
        placed = isPlaced[members].astype(np.float64)
        counts = (placed @ placed.T > 0).astype(np.float64)
        
        newLabels[members] = nextLabel + _join_groups(totals, counts, cutoff)
        nextLabel += len(members)
    return np.unique(newLabels, return_inverse=True)[1]

def _join_groups(totals, counts, cutoff):
    '''
    Repeatedly joins the two groups with the highest average overlap until none exceed the cutoff.
    
    Parameters:
        totals -- a square numpy array with the overlap of each pair of sequences.
        counts -- a square numpy array with 1 if a pair of sequences can be compared, else 0.
        cutoff -- a float of the average which must be exceeded for groups to join.
    Returns:
        groups -- a numpy array with a group number for each sequence.
    '''
    numSeqs = len(totals)
    groups = np.arange(numSeqs)
    isActive = np.ones(numSeqs, dtype=bool)
    np.fill_diagonal(totals, 0)
    np.fill_diagonal(counts, 0)
    
    # Track the best partner of each group
    averages = np.where(counts > 0, totals / np.maximum(counts, 1), -1)
    partner = averages.argmax(axis=1)
    partnerAverage = averages[np.arange(numSeqs), partner]
    while True:
        # Find the best pair
        keep = int(partnerAverage.argmax())
        if partnerAverage[keep] <= cutoff:
            return groups
        remove = int(partner[keep])
        
        # Combine these groups
        for array in [totals, counts]:
            array[keep] += array[remove]
            array[:, keep] = array[keep]
            array[keep, keep] = 0
            array[remove] = array[:, remove] = 0
        isActive[remove] = False
        groups[groups == remove] = keep
        
        # Update averages for this new group
        row = np.where(isActive & (counts[keep] > 0), totals[keep] / np.maximum(counts[keep], 1), -1)
        averages[keep] = averages[:, keep] = row
        averages[remove] = averages[:, remove] = -1
        partnerAverage[remove] = -1
        partner[keep] = row.argmax()
        partnerAverage[keep] = row[partner[keep]]
        
        # Update the partner of any other groups which this affects
        isBetter = isActive & (row > partnerAverage)
        isBetter[keep] = False
        partner[isBetter] = keep
        partnerAverage[isBetter] = row[isBetter]
        
        isOutdated = isActive & ~isBetter & ((partner == keep) | (partner == remove))
        isOutdated[keep] = False
        outdated = np.flatnonzero(isOutdated)
        partner[outdated] = averages[outdated].argmax(axis=1)
        partnerAverage[outdated] = averages[outdated, partner[outdated]]

def _find_chimeras(labels, seqCoverage, placementCoverage, owners, placementGenomes, segmentLengths, lengths):
    '''
    Finds sequences that contain more than one gene, such as from two genes being fused during gene
    prediction or transcriptome assembly. These should not be clustered, since reads from both
    genes would be counted towards one.
    
    A chimera has a single placement which contains more than half of the average sequence from two
    clusters, where these clusters do not overlap each other. The sequence itself is ignored when
    assessing the cluster it is in.
    
    Parameters:
        labels -- a numpy array with a cluster number for each sequence.
        placementGenomes -- a numpy array with the column of lengths that each placement is relevant to.
        lengths -- a numpy array with a row for each sequence and column for each genome, giving the
                   number of bases that are placed.
        (others) -- see _cluster_block()
    Returns:
        isChimera -- a numpy array of booleans indicating if each sequence is a chimera.
    '''
    numSeqs, numLabels = len(labels), labels.max() + 1
    isChimera = np.zeros(numSeqs, dtype=bool)
    
    # Find how much of each other sequence is contained within each placement
    contained = ((placementCoverage @ diags(segmentLengths)) @ seqCoverage.T).tocoo()
    isOther = owners[contained.row] != contained.col
    placement, other, bases = contained.row[isOther], contained.col[isOther], contained.data[isOther]
    if len(placement) == 0:
        return isChimera
    
    "If a sequence is placed several times on a genome, then compare against the length of just one"
    numPlacements = np.zeros(lengths.shape)
    np.add.at(numPlacements, (owners, placementGenomes), 1)
    genome = placementGenomes[placement]
    fraction = np.minimum(bases * numPlacements[other, genome] / lengths[other, genome], 1)
    
    # Average this for each cluster
    pairKey, inverse = np.unique(placement.astype(np.int64) * numLabels + labels[other], return_inverse=True)
    placement, label = pairKey // numLabels, pairKey % numLabels
    clusterSizes = np.zeros((numLabels, lengths.shape[1]))
    np.add.at(clusterSizes, labels, lengths > 0) # sequences in each cluster on each genome
    isOwn = labels[owners[placement]] == label
    average = np.bincount(inverse, fraction) / (clusterSizes[label, placementGenomes[placement]] - isOwn)
    
    # Limit to placements that contain most of two or more clusters
    isMost = average > MAJORITY + TOLERANCE
    placement, label, isOwn = placement[isMost], label[isMost], isOwn[isMost]
    isMultiple = np.bincount(placement, minlength=len(owners))[placement] > 1
    placement, label, isOwn = placement[isMultiple], label[isMultiple], isOwn[isMultiple] # is ordered by placement
    if len(placement) == 0:
        return isChimera
    
    # Find what proportion of the cluster covers each segment of the placement
    uniqueLabels, labelRow = np.unique(label, return_inverse=True)
    isRelevant = np.isin(labels, uniqueLabels)
    members = csr_matrix((np.ones(isRelevant.sum()), (np.searchsorted(uniqueLabels, labels[isRelevant]), np.flatnonzero(isRelevant))),
                         shape=(len(uniqueLabels), numSeqs))
    clusterCoverage = members @ seqCoverage
    covers = placementCoverage[placement]
    covers = covers.multiply(clusterCoverage[labelRow]) - diags(isOwn.astype(np.float64)) @ covers
    covers = (diags(1 / (clusterSizes[label, placementGenomes[placement]] - isOwn)) @ covers).tocsr()
    
    # See if any of the clusters don't overlap each other
    boundaries = np.flatnonzero(np.r_[True, np.diff(placement) != 0, True])
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        segments = np.unique(covers[start:end].indices)
        coverage = covers[start:end][:, segments].toarray()
        coveredBases = coverage @ segmentLengths[segments]
        for x in range(len(coverage) - 1):
            overlap = np.minimum(coverage[x], coverage[x+1:]) @ segmentLengths[segments]
            if np.any(overlap < MAX_CHIMERA_OVERLAP * np.minimum(coveredBases[x], coveredBases[x+1:])):
                isChimera[owners[placement[start]]] = True
                break
    return isChimera
