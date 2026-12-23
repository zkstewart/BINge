import os, sys
import numpy as np
from itertools import groupby

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from thread_workers import ReturningProcess
from parsing import load_sequence_length_index
from gff3 import GFF3Graph, GmapGFF3

class GenomePlacements:
    '''
    Stores where sequences have been placed along a genome. A sequence can be placed at more than
    one location.
    
    Attributes:
        seqKeys -- a list with the sequence key i.e., (prefix, seqID) tuple of each placement.
        exons -- a numpy array with one row for each exon, and columns which indicate the:
                     0) number of the contig,
                     1) strand (0 == forward, 1 == reverse),
                     2) start position (1-based),
                     3) end position (inclusive), and
                     4) index in seqKeys of the placement it is part of.
    '''
    def __init__(self):
        self.seqKeys = []
        self.exons = []
        self._contigs = {}
    
    def add(self, seqKey, contig, strand, exons):
        contigNum = self._contigs.setdefault(contig, len(self._contigs))
        placementNum = len(self.seqKeys)
        self.seqKeys.append(seqKey)
        for exonStart, exonEnd in exons:
            self.exons.append((contigNum, int(strand == "-"), exonStart, exonEnd, placementNum))
    
    def finalise(self):
        "Call once all placements have been added"
        self.exons = np.array(self.exons, dtype=np.int64).reshape(-1, 5)
    
    def __len__(self):
        return len(self.seqKeys)
    
    def __repr__(self):
        return f"<GenomePlacements object;num_placements={len(self)}>"

class PlacementProcess(ReturningProcess):
    '''
    Finds where sequences belong in a genome, using their alignments and (optionally) the
    genome's own annotation. Allows multiple genomes to be handled in parallel.
    
    Parameters:
        genomePrefix -- a string indicating the prefix of the genome (e.g., 'genome1').
        gff3File -- a string pointing to a GFF3 file giving annotations for the genome,
                    or None if no pre-seeding is to occur.
        isMicrobial -- a boolean indicating whether the genomes are microbial or not which,
                       in turn, determines whether we will parse mRNA features (False) or
                       gene features (True).
        alignmentFiles -- a list of [queryPrefix, alignmentFile] pairs, where alignmentFile is a
                          string indicating the location of a GMAP or minimap2 GFF3 for parsing, and
                          queryPrefix is the prefix of the sequence file that was aligned (e.g.,
                          'transcriptome1').
        lengthsFile -- a string indicating the location of a pickled dictionary
                       linking contig IDs (key) to lengths (value).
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
        Determines if an alignment has enough coverage and few enough indels to be placed.
        
        Parameters:
            dataDict -- a dictionary describing an alignment as produced by GmapGFF3.
            seqLenDict -- a dictionary linking contig IDs (key) to lengths (value).
        Returns:
            isGoodAlignment -- a boolean indicating if the alignment is good.
        '''
        exonLength = sum([ end - start + 1 for start, end in dataDict["exons"] ])
        if (dataDict["indels"] / exonLength) > PlacementProcess.OKAY_INDEL_PROPORTION:
            return False
        if dataDict["coverage"] >= PlacementProcess.OKAY_COVERAGE:
            return True
        
        # Apply leniency if the alignment is close to the contig's boundaries
        """This helps to deal with fragmented genes aligning well to a contig's
        edge, but the full length model not being placed because its coverage is
        too low."""
        alignmentStart = min([ start for start, end in dataDict["exons"] ])
        alignmentEnd = max([ end for start, end in dataDict["exons"] ])
        contigLength = seqLenDict[dataDict["contig"]]
        return (alignmentStart < PlacementProcess.LENIENT_BOUNDARY_LENGTH) \
            or (alignmentEnd + PlacementProcess.LENIENT_BOUNDARY_LENGTH) > contigLength
    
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
            placements -- a list of the dictionaries in thisBlockData that should be used,
                          ordered from best to worst; can be empty.
        '''
        TOLERANCE = PlacementProcess.ROUNDING_TOLERANCE
        
        def quality(x):
            return x["coverage"] * x["identity"] / 100
        
        ranked = sorted(thisBlockData, key = lambda x: (-quality(x), -x["identity"], x["indels"]))
        best = ranked[0]
        allowNearTies = best["identity"] + TOLERANCE >= PlacementProcess.NEAR_PERFECT_IDENTITY
        
        placements = []
        for dataDict in ranked:
            isTie = quality(dataDict) + TOLERANCE >= quality(best)
            isNearTie = allowNearTies \
                and dataDict["coverage"] + PlacementProcess.ALLOWED_COV_DIFF + TOLERANCE >= best["coverage"] \
                and dataDict["identity"] + PlacementProcess.ALLOWED_IDENT_DIFF + TOLERANCE >= best["identity"]
            
            if (isTie or isNearTie) and PlacementProcess.is_good_alignment(dataDict, seqLenDict):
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
        iqr = max(q3 - q1, PlacementProcess.MINIMUM_IQR)
        return q1 - (PlacementProcess.OUTLIER_IQR_MULTIPLIER * iqr)
    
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
                if median + PlacementProcess.ROUNDING_TOLERANCE < PlacementProcess.NEAR_PERFECT_IDENTITY:
                    differentGenome.extend(identities)
        return PlacementProcess.get_identity_cutoff(differentGenome if differentGenome != [] else [100.0])
    
    def task(self, genomePrefix, gff3File, isMicrobial, alignmentFiles, lengthsFile):
        '''
        Returns:
            placements -- a GenomePlacements object.
            identitiesPerFile -- a list with one list of floats per alignment file, giving the
                                 identity of each sequence's best placement.
        '''
        placements = GenomePlacements()
        
        # Pre-seed with the genome's annotation if available
        if gff3File != None:
            gff3Obj = GFF3Graph(gff3File, typesToParse=GFF3Graph.BINGE_TYPES)
            for mrnaID, contig, strand, exon, cds in gff3Obj.binge_iterator(isMicrobial):
                "CDS are used since these are what we align for all other sequences"
                placements.add((genomePrefix, mrnaID), contig, strand, [ (start, end) for start, end, frame in cds ])
        
        # Iterate through alignment files
        seqLenDict = load_sequence_length_index(lengthsFile) if len(alignmentFiles) > 0 else {}
        identitiesPerFile = []
        for queryPrefix, alignmentFile in alignmentFiles:
            # Find the location(s) where each sequence belongs
            "Alignments for each sequence are guaranteed to be together, but not ordered by quality"
            selected, bestIdentities = [], []
            for _, thisBlockData in groupby(GmapGFF3(alignmentFile), key = lambda x: x["Name"]):
                thisPlacements = PlacementProcess.select_placements(list(thisBlockData), seqLenDict)
                if thisPlacements != []:
                    selected.extend(thisPlacements)
                    bestIdentities.append(thisPlacements[0]["identity"])
            identitiesPerFile.append(bestIdentities)
            
            # Store placements that aren't of unusually low identity
            identityCutoff = PlacementProcess.get_identity_cutoff(bestIdentities)
            for dataDict in selected:
                if dataDict["identity"] >= identityCutoff:
                    placements.add((queryPrefix, dataDict["Name"]), dataDict["contig"],
                                   dataDict["strand"], dataDict["exons"])
        
        placements.finalise()
        return placements, identitiesPerFile

def get_placements(targetGenomes, alignmentFiles, genomesDir, isMicrobial, threads):
    '''
    Finds where sequences belong in each genome, using multiple threads to handle several
    genomes at a time.
    
    Parameters:
        targetGenomes -- a list of TargetGenome objects, which have attributes indicating:
            .prefix -- a string with format 'genome*' where the ending is an integer
            .gff3 -- a string pointing to the GFF3 annotation of this reference genome; can
                     be None in which case no pre-seeding occurs.
        alignmentFiles -- a list of strings pointing to GMAP or minimap2 GFF3 files.
        genomesDir -- a string indicating an existing directory with genome length indices in it.
        isMicrobial -- a boolean indicating whether the genomes are microbial or not.
        threads -- an integer indicating how many genomes to handle at a time.
    Returns:
        placementsList -- a list containing a GenomePlacements object for each genome.
        identitiesPerFile -- a list with one list of floats per alignment file, giving the
                             identity of each sequence's best placement.
    '''
    # Gather the inputs for each genome
    threadData = []
    for targetGenome in targetGenomes:
        lengthsFile = os.path.join(genomesDir, f"{targetGenome.prefix}.lengths.pkl")
        if not os.path.exists(lengthsFile + ".ok"):
            raise FileNotFoundError(f"The genome length index '{lengthsFile}' lacks a .ok flag; " +
                                    "rerun initialise before attempting to cluster!")
        
        "Files are named like '{queryPrefix}_to_{genomePrefix}_{aligner}.gff3'"
        theseFiles = [
            [os.path.basename(f).split("_to_")[0], f]
            for f in alignmentFiles if f"_to_{targetGenome.prefix}_" in os.path.basename(f)
        ]
        threadData.append([targetGenome.prefix, targetGenome.gff3, isMicrobial, theseFiles, lengthsFile])
    
    # Process n (threads) genomes at a time
    placementsList, identitiesPerFile = [], []
    for i in range(0, len(threadData), threads):
        processing = []
        for data in threadData[i:i+threads]:
            placementWorkerThread = PlacementProcess(*data)
            placementWorkerThread.start()
            processing.append(placementWorkerThread)
        
        for placementWorkerThread in processing:
            result = placementWorkerThread.get_result()
            placementWorkerThread.join()
            placementWorkerThread.check_errors()
            
            placements, identities = result
            placementsList.append(placements)
            identitiesPerFile.extend(identities)
    return placementsList, identitiesPerFile
