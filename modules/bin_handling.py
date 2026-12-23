import os, sys
from itertools import groupby

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from thread_workers import ReturningProcess
from parsing import load_sequence_length_index
from bins import Bin, BinCollection
from gff3 import GFF3Graph, GmapGFF3

# Multithreaded functions and classes
class CollectionSeedProcess(ReturningProcess):
    '''
    Allows for generate_bin_collections() to be run in parallel for multiple genomes.
    
    Parameters:
        gff3File -- a string pointing to a GFF3 file giving annotations for a genome,
                    or None if no pre-seeding is to occur.
        isMicrobial -- a boolean indicating whether the genomes are microbial or not which,
                       in turn, determines whether we will parse mRNA features (False) or
                       gene features (True).
        prefix -- a string indicating the prefix of the genome this GFF3 belongs to
                  (e.g., 'genome1'), which forms part of each sequence's key.
    '''
    def task(self, gff3File, isMicrobial, prefix):
        binCollection = BinCollection()

        # Seed bin collection if GFF3 is available
        if gff3File != None:
            gff3Obj = GFF3Graph(gff3File, typesToParse=GFF3Graph.BINGE_TYPES)

            for mrnaID, contig, strand, exon, cds in gff3Obj.binge_iterator(isMicrobial):
                # Create a bin for each exon feature
                exonBins = []
                for exonStart, exonEnd, frame in exon: # uninterested in frame
                    exonBin = Bin(contig, exonStart, exonEnd)
                    exonBin.add((prefix, mrnaID))
                    exonBins.append(exonBin)
                
                # Iteratively handle exon bins
                for exonBin in exonBins:
                    binOverlap = find_overlapping_bins(binCollection, exonBin)
                    add_bin_to_collection(binCollection, binOverlap, exonBin)
        
        return binCollection

class GmapBinProcess(ReturningProcess):
    '''
    Bins GMAP alignments into each genome's BinCollection object.
    
    Parameters:
        gmapFiles -- a list of [queryPrefix, gmapFile] pairs, where gmapFile is a string
                     indicating the location of a GMAP GFF3 for parsing, and queryPrefix
                     is the prefix of the sequence file that was aligned (e.g., 'transcriptome1').
        binCollection -- an existing BinCollection object to add GMAP alignments to.
        indexFileName -- a string indicating the location of a pickled dictionary
                         linking sequence IDs (key) to lengths (value).
    '''
    # Static behavioural parameters (hand tuned based on test data)
    "These statics are for filtering alignments that are poor quality"
    OKAY_COVERAGE = 96.5 # an orthologous alignment should be > 95% coverage
    OKAY_INDEL_PROPORTION = 0.01 # an orthologous alignment should have < 1% indels
    LENIENT_BOUNDARY_LENGTH = 1000 # coverage can be lower if the alignment is this close to the contig's edge
    ##
    "These statics allow a sequence to be placed at multiple locations that reads can't tell apart"
    NEAR_PERFECT_IDENTITY = 99.9 # near-ties are only kept if the best alignment is at least this good
    ALLOWED_COV_DIFF = 1 # this is the difference in coverage between the best and near-tied alignments
    ALLOWED_IDENT_DIFF = 0.1 # this is the difference in identity between the best and near-tied alignments
    ##
    "These statics are for finding placements with unusually low identity compared to others in the same file"
    OUTLIER_IQR_MULTIPLIER = 3
    MINIMUM_IQR = 0.5 # prevents overly strict cutoffs when almost all sequences align perfectly
    ##
    ROUNDING_TOLERANCE = 1e-9 # e.g., 99.8 + 0.1 is slightly less than 99.9 with floating point numbers
    
    @staticmethod
    def is_good_alignment(dataDict, seqLenDict):
        '''
        Determines if an alignment has enough coverage and few enough indels to be binned.
        
        Parameters:
            dataDict -- a dictionary describing an alignment as produced by GmapGFF3.
            seqLenDict -- a dictionary linking contig IDs (key) to lengths (value).
        Returns:
            isGoodAlignment -- a boolean indicating if the alignment is good.
        '''
        exonLength = sum([ end - start + 1 for start, end in dataDict["exons"] ])
        if (dataDict["indels"] / exonLength) > GmapBinProcess.OKAY_INDEL_PROPORTION:
            return False
        if dataDict["coverage"] >= GmapBinProcess.OKAY_COVERAGE:
            return True
        
        # Apply leniency if the alignment is close to the contig's boundaries
        """This helps to deal with fragmented genes aligning well to a contig's
        edge, but the full length model not being binned because its coverage is
        too low."""
        alignmentStart = min([ start for start, end in dataDict["exons"] ])
        alignmentEnd = max([ end for start, end in dataDict["exons"] ])
        contigLength = seqLenDict[dataDict["contig"]]
        return (alignmentStart < GmapBinProcess.LENIENT_BOUNDARY_LENGTH) \
            or (alignmentEnd + GmapBinProcess.LENIENT_BOUNDARY_LENGTH) > contigLength
    
    @staticmethod
    def select_placements(thisBlockData, seqLenDict):
        '''
        Decides which of a sequence's alignments ("block") indicate where it belongs in
        the genome.
        
        The best alignment is that with the most matching sequence (coverage * identity). It is
        found before poor alignments are filtered out, so that a sequence isn't placed at a worse
        location just because its best location was unsuitable. Alignments that tie with the best
        are also kept.
        
        Near-ties are kept only if the best alignment is near-perfect. When that's the case, the
        locations must be almost identical to each other, which means that reads can't be
        uniquely mapped to one or the other and they should be clustered together. This isn't true
        for sequences that align with lower identity (e.g., to a different species' genome) since
        their locations could each differ from the sequence in their own way.
        
        Parameters:
            thisBlockData -- a list of dictionaries, one for each alignment of a sequence.
            seqLenDict -- a dictionary linking contig IDs (key) to lengths (value).
        Returns:
            placements -- a list of the dictionaries in thisBlockData that should be binned,
                          ordered from best to worst; can be empty.
        '''
        TOLERANCE = GmapBinProcess.ROUNDING_TOLERANCE
        
        def quality(x):
            return x["coverage"] * x["identity"] / 100
        
        ranked = sorted(thisBlockData, key = lambda x: (-quality(x), -x["identity"], x["indels"]))
        best = ranked[0]
        allowNearTies = best["identity"] + TOLERANCE >= GmapBinProcess.NEAR_PERFECT_IDENTITY
        
        placements = []
        for dataDict in ranked:
            isTie = quality(dataDict) + TOLERANCE >= quality(best)
            isNearTie = allowNearTies \
                and dataDict["coverage"] + GmapBinProcess.ALLOWED_COV_DIFF + TOLERANCE >= best["coverage"] \
                and dataDict["identity"] + GmapBinProcess.ALLOWED_IDENT_DIFF + TOLERANCE >= best["identity"]
            
            if (isTie or isNearTie) and GmapBinProcess.is_good_alignment(dataDict, seqLenDict):
                placements.append(dataDict)
        return placements
    
    @staticmethod
    def get_identity_cutoff(identities):
        '''
        Learns the lowest identity that's normal when aligning these sequences to this genome. A
        sequence with a lower identity probably comes from a gene that is missing in the genome, and
        has aligned to a relative of that gene instead.
        
        Parameters:
            identities -- a list of floats giving the identity of each sequence's best placement.
        Returns:
            cutoff -- a float of the identity below which a placement is an outlier.
        '''
        if len(identities) == 0:
            return 0
        identities = sorted(identities)
        q1 = identities[len(identities) // 4]
        q3 = identities[(3 * len(identities)) // 4]
        iqr = max(q3 - q1, GmapBinProcess.MINIMUM_IQR)
        return q1 - (GmapBinProcess.OUTLIER_IQR_MULTIPLIER * iqr)
    
    @staticmethod
    def get_join_cutoff(identitiesPerFile):
        '''
        Learns how similar a sequence should be to a placed sequence to be considered the same
        gene, for use with sequences that could not be placed in any genome.
        
        Sequences align near-perfectly to the genome they come from, which says nothing about how
        much genes differ between species. Hence, only files that were aligned to a different
        genome are considered, if there are any.
        
        Parameters:
            identitiesPerFile -- a list with one list of floats per alignment file, giving the
                                 identity of each sequence's best placement.
        Returns:
            cutoff -- a float of the lowest identity which is normal for these sequences.
        '''
        differentGenome = []
        for identities in identitiesPerFile:
            if len(identities) > 0:
                median = sorted(identities)[len(identities) // 2]
                if median + GmapBinProcess.ROUNDING_TOLERANCE < GmapBinProcess.NEAR_PERFECT_IDENTITY:
                    differentGenome.extend(identities)
        return GmapBinProcess.get_identity_cutoff(differentGenome if differentGenome != [] else [100.0])
    
    @staticmethod
    def bin_placement(dataDict, binCollection, queryPrefix):
        '''
        Adds each exon of an alignment into the bin collection.
        
        Parameters:
            dataDict -- a dictionary describing an alignment as produced by GmapGFF3.
            binCollection -- an existing BinCollection object to add sequence keys to
                             as new bins or added into existing bins.
            queryPrefix -- a string indicating the prefix of the sequence file that
                           was aligned, used to form each sequence's key.
        '''
        for exonStart, exonEnd in dataDict["exons"]:
            # Create a bin for each exon feature
            exonBin = Bin(dataDict["contig"], exonStart, exonEnd)
            exonBin.add((queryPrefix, dataDict["Name"]))
            
            # See if this overlaps an existing bin
            binOverlap = find_overlapping_bins(binCollection, exonBin)
            
            # Add a new bin, or merge any bins as appropriate
            add_bin_to_collection(binCollection, binOverlap, exonBin)
    
    def task(self, gmapFiles, binCollection, indexFileName):
        # Load in the lengths index
        seqLenDict = load_sequence_length_index(indexFileName)
        
        # Iterate through GMAP files
        identitiesPerFile = []
        for queryPrefix, gmapFile in gmapFiles:
            # Find the location(s) where each sequence belongs
            "Alignments for each sequence are guaranteed to be together, but not ordered by quality"
            placements, bestIdentities = [], []
            for _, thisBlockData in groupby(GmapGFF3(gmapFile), key = lambda x: x["Name"]):
                thisPlacements = GmapBinProcess.select_placements(list(thisBlockData), seqLenDict)
                if thisPlacements != []:
                    placements.extend(thisPlacements)
                    bestIdentities.append(thisPlacements[0]["identity"])
            identitiesPerFile.append(bestIdentities)
            
            # Bin placements that aren't of unusually low identity
            identityCutoff = GmapBinProcess.get_identity_cutoff(bestIdentities)
            for dataDict in placements:
                if dataDict["identity"] >= identityCutoff:
                    GmapBinProcess.bin_placement(dataDict, binCollection, queryPrefix)
        
        return binCollection, identitiesPerFile

def add_bin_to_collection(binCollection, binOverlap, newBin):
    '''
    Assistant function to add a new bin on the basis of whatever bins it is
    overlapping. Modifies the binCollection input in place.
    
    Parameters:
        binCollection -- a BinCollection() object from which binOverlap was generated,
                         and the newBin is intended to be added to.
        binOverlap -- a list containing zero or more Bin() objects that the newBin
                      is overlapping.
        newBin -- a Bin() for addition to the binCollection input.
    '''
    # If the newBin does not overlap anything, add it in as-is
    if len(binOverlap) == 0:
        binCollection.add(newBin)
    
    # If it overlaps only one exon, merge it in normally
    elif len(binOverlap) == 1:
        overlappingBin = binOverlap[0]
        
        newBin.merge(overlappingBin)
        binCollection.delete(overlappingBin)
        binCollection.add(newBin)
    
    # It it has multiple overlaps, add its ID in without a true merge
    else:
        for overlappingBin in binOverlap:
            overlappingBin.union(newBin.ids)

def find_overlapping_bins(binCollection, binQuery):
    '''
    Assistant function to help with taking the bins found to overlap a query region
    via the IntervalTree underlying a BinCollection, and then filtering those bins
    to only those that share a substantial proportion of overlap.
    
    Parameters:
        binCollection -- a BinCollection() object to use the .find() method on.
        binQuery -- a Bin() which we want to find overlapping bins from the binCollection
                    from.
    Returns:
        binOverlap -- a list of Bin() objects that overlap the binQuery, and share a
                      substantial proportion of overlap.
    '''
    foundBins = binCollection.find(binQuery.contig, binQuery.start, binQuery.end)
    
    binOverlap = []
    for bin in foundBins:
        if binQuery.is_overlapping(bin):
            binOverlap.append(bin)
    return binOverlap

# Other functions
def generate_bin_collections(targetGenomes, threads, isMicrobial):
    '''
    Receives a list of TargetGenome objects and generates bin collections for each of these
    stored into BinCollection structures which are stored in the returned list.
    
    Parameters:
        targetGenomes -- a list of TargetGenome objects, which have attributes indicating:
            .prefix -- a string with format 'genome*' where the ending is an integer
            .gff3 -- a string pointing to the GFF3 annotation of this reference genome; can
                     be None in which case no pre-seeding occurs.
        genomesDir -- a string indicating an existing directory with genome GFF3
                      and/or FASTA files in it.
        threads -- an integer indicating how many threads to run.
        isMicrobial -- a boolean indicating whether the genomes are microbial or not which,
                       in turn, determines whether we will parse mRNA features (False) or
                       gene features (True).
    Returns:
        collectionList -- a list containing BinCollections in numerical order of the genome
                          files.
    '''
    FILE_PREFIX = "genome"
    
    # Obtain GFF3 files from the targetGenomes
    filePairs = []
    for targetGenome in targetGenomes:
        index = int(targetGenome.prefix.split("genome")[-1])
        filePairs.append([index, targetGenome.gff3])
    
    # Sort the list for consistency of ordering
    """This probably is unnecessary, but it doesn't hurt either. Using sorted indices ensures that any lists
    used later in the program that are similarly ordered by the index number of a genome will match up correctly"""
    filePairs.sort(key = lambda x: x[0])
    indices = [ x[0] for x in filePairs ]
    isConsecutive = ( indices == list(range(1, len(indices)+1)) )
    if not isConsecutive:
        raise ValueError(f"generate_bin_collections failed because genome files are not " + 
                         "consecutively numbered, which is important for later program logic! " + 
                         "This should not happen unless you have deleted or manually modified files " + 
                         "within the genomes subdirectory of the BINge working directory...?")
    
    # Start up threads
    collectionList = []
    for i in range(0, len(filePairs), threads): # only process n (threads) at a time
        processing = []
        for x in range(threads): # begin processing n collections
            if i+x < len(filePairs): # parent loop may excess if n > the number of GMAP files
                index, gff3File = filePairs[i+x]

                seedWorkerThread = CollectionSeedProcess(gff3File, isMicrobial, f"{FILE_PREFIX}{index}") # returns empty BinCollection if GFF3 is None
                seedWorkerThread.start()
                processing.append(seedWorkerThread)
        
        # Wait on processes to end
        for seedWorkerThread in processing:
            binCollection = seedWorkerThread.get_result()
            seedWorkerThread.join()
            seedWorkerThread.check_errors()
            
            collectionList.append(binCollection)
    
    return collectionList

def populate_bin_collections(genomesDir, collectionList, gmapFiles,
                             threads):
    '''
    Receives a list of BinCollection objects, alongside a list of GMAP GFF3 file
    locations, and uses multiple threads to parse the GMAP files and add them into
    an existing bin, or into a novel bin collection which is returned.
    
    Parameters:
        genomesDir -- a string indicating an existing directory with genome GFF3
                      and/or FASTA files in it.
        collectionList -- a list of BinCollection objects as resulting from
                          generate_bin_collections().
        gmapFiles -- a list of strings pointing to GMAP GFF3 files for population.
        threads -- an integer indicating how many threads to run at a time; this code is
                   parallelised in terms of processing multiple GMAP files at a time,
                   if you have only 1 GMAP file then only 1 thread can be used.
    Returns:
        collectionList -- a list of BinCollections, each BinCollection containing
                          Bins populated with GMAP alignments.
        identitiesPerFile -- a list with one list of floats per GMAP file, giving the
                             identity of each sequence's best placement.
    '''
    # Establish lists for feeding data into threads
    threadData = []
    for suffixNum in range(1, len(collectionList) + 1):
        # Figure out which genome we're looking at
        genomePrefix = f"genome{suffixNum}"
        genomeIndex = int(suffixNum) - 1
        
        # Get the location of the genome length index
        thisGenomeIndex = os.path.join(genomesDir, f"{genomePrefix}.lengths.pkl")
        if not os.path.exists(thisGenomeIndex + ".ok"):
            raise FileNotFoundError(f"The genome length index '{thisGenomeIndex}' lacks a .ok flag; " +
                                    "rerun initialise before attempting to cluster!")
        
        # Get all GMAP files associated with this genome
        "auto_gmapping() names files as '{queryPrefix}_to_{genomePrefix}_gmap.gff3'; auto_minimapping() is similar"
        thisGmapFiles = [
            [os.path.basename(gmFile).split("_to_")[0], gmFile]
            for gmFile in gmapFiles if f"to_{genomePrefix}_" in gmFile # .ok flags were checked by BINge.py
        ]
        
        # Get other data structures for this genome
        thisBinCollection = collectionList[genomeIndex] # generate_bin_collections sorted the list by the index value
        
        # Store for threading
        threadData.append([thisGmapFiles, thisBinCollection, thisGenomeIndex])
    
    # Start up threads
    collectionList, identitiesPerFile = [], []
    for i in range(0, len(threadData), threads): # only process n (threads) collections at a time
        processing = []
        for x in range(threads): # begin processing n collections
            if i+x < len(threadData): # parent loop may excess if n > the number of GMAP files
                thisGmapFiles, thisBinCollection, thisGenomeIndex = threadData[i+x]
                
                populateWorkerThread = GmapBinProcess(thisGmapFiles, thisBinCollection,
                                                      thisGenomeIndex)
                populateWorkerThread.start()
                processing.append(populateWorkerThread)
        
        # Wait on processes to end
        for populateWorkerThread in processing:
            result = populateWorkerThread.get_result()
            populateWorkerThread.join()
            populateWorkerThread.check_errors()
            
            binCollection, identities = result
            collectionList.append(binCollection)
            identitiesPerFile.extend(identities)
        
    return collectionList, identitiesPerFile
