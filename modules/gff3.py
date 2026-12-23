#! python3

import gc, os, re, sys
from collections import Counter

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from parsing import open_text_file, read_gz_file
from gff3fasta import Sequence

class GFF3Feature:
    IMMUTABLE = ["ID", "ftype"] # these attributes should never change once set
    HEADER_FORMAT = ["contig", "source", "ftype", "start", "end", "score", "strand", "frame", "attributes"]
    CONTROLLED_ATTRIBUTES = ["ID", "Parent"] # these attributes are controlled by the GFF3Feature class
    PART_REGEX = re.compile(r"\d+")
    
    def __init__(self, ID, ftype, start=None, end=None, strand=None, contig=None,
                 source=None, score=None, frame=None, attributes=None, children=None, parents=None,
                 isInferred=False):
        self.ID = ID
        self.ftype = ftype
        self.start = start
        self.end = end
        self.strand = strand
        self.contig = contig
        self.source = source
        self.score = score
        self.frame = frame
        self.attributes = attributes
        
        self._children = []
        self.children = children
        self.parents = parents
        self.isInferred = isInferred # flag for checking if this feature was parsed or inferred
        self.originalID = ID # .ID can be changed to make it unique e.g., where a CDS is split over multiple lines
        self.circularLength = None # set if this feature extends past the end of a circular contig
        self.isGFF3Feature = True # flag for easier type checking
    
    @staticmethod
    def make_ftype_case_appropriate(ftype):
        if ftype.lower() == "gene":
            return "gene"
        elif ftype.lower() == "mrna":
            return "mRNA"
        elif ftype.lower() == "exon":
            return "exon"
        elif ftype.lower() == "cds":
            return "CDS"
        elif ftype.lower() == "lnc_rna":
            return "lnc_RNA"
        elif ftype.lower() == "product":
            return "Product"
        else:
            return ftype
    
    @property
    def start(self):
        if self._start != None:
            return self._start
        else:
            if len(self.children) == 0:
                return None
            return min([ child.start for child in self.children ])
    
    @start.setter
    def start(self, value):
        if value != None:
            try:
                value = int(value)
            except ValueError:
                raise ValueError(f"Start value of '{value}' is not an integer and is invalid for GFF3 formatting")
            if value < 1:
                raise ValueError(f"Start value '{value}' cannot be zero or negative; GFF3 positions are 1-based")
            self._start = value
        else:
            self._start = None
    
    @property
    def end(self):
        if self._end != None:
            return self._end
        else:
            if len(self.children) == 0:
                return None
            return max([ child.end for child in self.children ])
    
    @end.setter
    def end(self, value):
        if value != None:
            try:
                value = int(value)
            except ValueError:
                raise ValueError(f"End value of '{value}' is not an integer and is invalid for GFF3 formatting")
            if value < 1:
                raise ValueError(f"End value '{value}' cannot be zero or negative; GFF3 positions are 1-based")
            self._end = value
        else:
            self._end = None
    
    @property
    def strand(self):
        if self._strand != None and self._strand != ".":
            return self._strand
        else:
            childStrands = [ child.strand for child in self.children if child.strand != None and child.strand != "." ]
            if len(childStrands) == 0:
                return "+" # default strand if no children have a strand
            else:
                mostCommonStrand = Counter(childStrands).most_common(1)[0][0] # basic majority vote
                return mostCommonStrand
    
    @strand.setter
    def strand(self, value):
        ACCEPTED_STRANDS = ["+", "-", ".", "?"] # "." means unstranded, "?" means relevant but unknown e.g., trans-splicing on both strands
        if value != None:
            if not value in ACCEPTED_STRANDS:
                raise ValueError(f"Strand value '{value}' is not recognised; should be one of {ACCEPTED_STRANDS}")
            self._strand = value
        else:
            self._strand = None
    
    @property
    def source(self):
        if self._source != None:
            return self._source
        else:
            return "."
    
    @source.setter
    def source(self, value):
        if value == None:
            pass
        elif not isinstance(value, str):
            raise ValueError(f"GFF3 source must be a string, not {type(value)}")
        self._source = value
    
    @property
    def score(self):
        if self._score != None:
            return self._score
        else:
            return "."
    
    @score.setter
    def score(self, value):
        self._score = value
    
    @property
    def frame(self):
        if self._frame != None:
            return self._frame
        else:
            return "."
    
    @frame.setter
    def frame(self, value):
        ACCEPTED_FRAMES = ["0", "1", "2", "."] # "." might represent unknown or irrelevant frame
        if value != None:
            if not value in ACCEPTED_FRAMES:
                raise ValueError(f"Frame value '{value}' is not recognised; should be one of {ACCEPTED_FRAMES}")
            self._frame = value
        else:
            self._frame = None
    
    @property
    def attributes(self):
        attrDict = {}
        
        # Set controlled attributes
        attrDict["ID"] = self.ID
        if len(self.parents) != 0:
            attrDict["Parent"] = ",".join(self.parents)
        
        # Add other attributes
        if self._attributes != None:
            for key, value in self._attributes.items():
                if not key in GFF3Feature.CONTROLLED_ATTRIBUTES:
                    attrDict[key] = value
        
        return attrDict
    
    @attributes.setter
    def attributes(self, value):
        if value == None:
            self._attributes = None
        else:
            if not isinstance(value, dict):
                raise TypeError(f"Attributes value must a dict, not '{type(value)}'")
            cleanedValue = { k:v for k,v in value.items() if not k in GFF3Feature.CONTROLLED_ATTRIBUTES }
            
            self._attributes = cleanedValue
    
    @property
    def children(self):
        return self._children
    
    @children.setter
    def children(self, value):
        if isinstance(value, list):
            for child in value:
                self.add_child(child) # ensure each child is added properly
        else:
            self.add_child(value) # type is not validated, but we assume it's a GFF3Feature object
    
    @property
    def parents(self):
        return self._parents
    
    @parents.setter
    def parents(self, value):
        self._parents = value if isinstance(value, set) \
                        else set(value) if isinstance(value, list) \
                        else set([value]) if isinstance(value, str) \
                        else set()
    
    def add_child(self, childFeature):
        '''
        Adds a child feature to this feature's children list.
        
        Parameters:
            childFeature -- a GFF3Feature object to add as a child of this feature.
        '''
        childFeature.parents.add(self.ID) # ensure the child knows its parent
        self.children.append(childFeature)
        self.__dict__.setdefault(childFeature.ftype, [])
        self.__dict__[childFeature.ftype].append(childFeature)
    
    def find_with_children(self, attribute, foundChildren=None):
        '''
        Finds ("catches") all children contained under this feature which have the specified attribute.
        
        Parameters:
            attribute -- a string indicating an attribute that a child feature should have.
                         For example, to retrieve all "CDS" children at any level under this
                         feature, you would provide "CDS" as the attribute.
            foundChildren -- a list that stores values during recursion, or None for the top-level
                             recursion.
        '''
        if foundChildren is None:
            foundChildren = []
        
        if len(self.children) != 0:
            for child in self.children:
                if hasattr(child, attribute):
                    foundChildren.append(child)
                else:
                    return child.find_with_children(attribute, foundChildren)
        return foundChildren
    
    def find_all_children(self, foundChildren=None):
        '''
        Returns _all_ children contained under this feature.
        '''
        if foundChildren is None:
            foundChildren = []
        
        if len(self.children) != 0:
            for child in self.children:
                foundChildren.append(child)
                child.find_all_children(foundChildren)
        return foundChildren
    
    def length(self, attribute):
        '''
        Sums the length of all .attribute children contained under this feature.
        
        Parameters:
            attribute -- a string indicating the attribute under which children are indexed
        Returns
            length -- the summed length of children
        '''
        if not hasattr(self, attribute):
            return None
        thisLength = 0
        for child in getattr(self, attribute):
            thisLength += (child.end - child.start + 1)
        return thisLength
    
    def format(self, alreadyFound, recursion=None):
        '''
        This method will attempt to render a GFF3-correct format of the
        data this GFF3Feature contains. Several assumptions are made which, if you
        haven't done anything truly weird, will hold true.
        
        alreadyFound should always be empty for the parent-level feature
        
        Parameters:
            alreadyFound -- a set maintained by the calling function which tracks
                            feature .ID values that have already been found/formatted.
                            Necessary to accommodate multiparent features and prevent
                            duplicate outputs.
        '''
        # Recursion management
        if recursion == None:
            recursion = []
        if self.ID in alreadyFound:
            return
        alreadyFound.add(self.ID)
        
        # Depth-first formatting of details
        recursion.append(str(self))
        for child in self.children:
            child.format(alreadyFound, recursion)
        return "\n".join(recursion) + "\n"
    
    @property
    def part(self):
        '''
        Features made of pieces which are not simply ordered by their genomic position i.e., as
        occurs with trans-splicing, have these pieces numbered with a 'part' attribute in NCBI GFF3s.
        
        Returns:
            part -- an integer of this feature's position in the order, or None if it is not numbered.
        '''
        match = GFF3Feature.PART_REGEX.match(self._attributes.get("part", "")) if self._attributes else None
        return int(match.group()) if match else None
    
    def sequence_children(self, sequenceType):
        '''
        Microbial genes can directly have several CDS as children, being alternative products like when
        a second start codon is used. These should not be joined together, so we use just the longest one.
        Alternatives are identified by their overlap, since the pieces of a single CDS don't always
        share the same ID.
        
        Parameters:
            sequenceType -- a string indicating the type of children to obtain i.e., "CDS" or "exon".
        Returns:
            children -- a list of the children which make up this feature's sequence.
        '''
        children = getattr(self, sequenceType, [])
        if self.ftype != "gene" or sequenceType != "CDS" or len(children) < 2:
            return children
        
        # Group the pieces of each CDS
        groups = {}
        for child in children:
            groups.setdefault(child.originalID, []).append(child)
        length = lambda group: sum([ child.end - child.start + 1 for child in group ])
        
        # Retain CDS, longest first, that aren't an alternative of one we've already retained
        retained = []
        for group in sorted(groups.values(), key=length, reverse=True): # sort is stable; ties go to the first in the file
            overlap = sum([
                max(0, min(x.end, y.end) - max(x.start, y.start) + 1)
                for x in group for y in retained
            ])
            if overlap < length(group) / 2: # the pieces of one CDS may overlap slightly with ribosomal slippage
                retained.extend(group)
        return retained
    
    def ordered_parts(self, sequenceType):
        '''
        Parameters:
            sequenceType -- a string indicating the type of children to order i.e., "CDS" or "exon".
        Returns:
            orderedParts -- a list of children ordered by their 'part' number, or None if
                            the children do not have an explicit order.
        '''
        children = self.sequence_children(sequenceType)
        parts = { child.part: child for child in children }
        if None in parts or len(parts) == 0 or len(parts) != len(children):
            return None
        return [ parts[number] for number in sorted(parts) ]
    
    @property
    def isUnresolvable(self):
        '''
        A feature that is trans-spliced from both strands can only be turned into a sequence if
        we are told what order its pieces go in.
        '''
        return self.strand == "?" and any( self.ordered_parts(x) == None for x in ["CDS", "exon"] if hasattr(self, x) )
    
    def as_sequence(self, fastaObj):
        '''
        Making use of the class objects defined in this repository, obtains
        the corresponding sequence portion identified by this GFF3Feature.
        
        Parameters:
            fastaObj -- a FASTA or Sequence object
        Returns:
            seqObj -- a Sequence object with start and end defined by
                      self.start and self.end (and optionally self.contig)
        '''
        if hasattr(fastaObj, "isFASTA") and fastaObj.isFASTA:
            if self.circularLength != None:
                # Positions past the contig's end continue on from its start
                start, end, length = self.start-1, self.end, self.circularLength
                if start >= length:
                    return fastaObj(self.contig, start-length, end-length)
                return Sequence(self.ID, str(fastaObj(self.contig, start, length)) + str(fastaObj(self.contig, 0, end-length)))
            return fastaObj(self.contig, self.start-1, self.end) # counteract 1-based GFF3 numbering
        elif hasattr(fastaObj, "isSequence") and fastaObj.isSequence:
            return fastaObj[self.start-1:self.end] # counteract as well
        else:
            raise TypeError(f"Cannot obtain '{type(fastaObj)}' type as sequence")
    
    def as_gene_model(self, fastaObj, sequenceType="CDS"):
        '''
        Making use of the class objects defined in this repository, this function
        will order children of CDS or exon type and format this as a Sequence
        object corresponding to the annotation this feature represents.
        '''
        ACCEPTED_TYPES = ["CDS", "exon"]
        if not sequenceType in ACCEPTED_TYPES:
            raise ValueError(f"Feature cannot be ordered by '{sequenceType}'; must be in the list '{ACCEPTED_TYPES}'")
        if not hasattr(self, sequenceType):
            raise ValueError(f"'{self.ID}' lacks any children with '{sequenceType}' type")
        
        # Handle features with an explicit order i.e., trans-splicing
        orderedParts = self.ordered_parts(sequenceType)
        if orderedParts != None:
            sequence = ""
            for subFeature in orderedParts: # each piece may be on a different strand
                piece = Sequence(self.ID, str(subFeature.as_sequence(fastaObj)))
                sequence += str(piece.reverse_complement() if subFeature.strand == "-" else piece)
            return Sequence(self.ID, sequence, orderedParts[0].frame)
        elif self.strand == "?":
            raise ValueError(f"'{self.ID}' is trans-spliced but its {sequenceType} order is not known")
        
        # Get the sequence as a string
        startingFrame = None
        sequence = ""
        for subFeature in sorted(self.sequence_children(sequenceType), key = lambda x: (x.start, x.end)):
            sequence += str(subFeature.as_sequence(fastaObj))
            if startingFrame == None: # capture the first frame for +ve strand features
                startingFrame = subFeature.frame
        if self.strand == "-":
            'Sort is from genomic left->right; first exon of a -ve strand feature is the rightmost'
            startingFrame = subFeature.frame
        
        # Convert to Sequence object
        seqObj = Sequence(self.ID, sequence, startingFrame)
        
        # Reverse complement if necessary
        if self.strand == "-":
            seqObj = seqObj.reverse_complement()
        
        return seqObj
    
    def __str__(self):
        return "\t".join([
            str(getattr(self, x)) if x != "attributes" else
            ";".join([ f"{k}={v}" for k,v in getattr(self, x).items() ])
            for x in GFF3Feature.HEADER_FORMAT
        ])
    
    def __repr__(self):
        reprPairs = []
        attrsToShow = ["ID", "ftype", "contig", "start", "end", "strand", "parents"]
        
        for attr in attrsToShow:
            reprPairs.append("{0}={1}".format(attr, getattr(self, attr)))
        
        return "<{0};{1}>".format(";".join(reprPairs),
                                  f"children=[{', '.join([child.ID for child in self.children])}]")

class UnsortedGff3Error(Exception):
    pass
class DuplicateFeatureError(Exception):
    pass

class GFF3Graph:
    PARENT_INFERENCE = {
        "CDS": "mRNA",
        "exon": "mRNA",
        "mRNA": "gene",
        "lnc_RNA": "gene",
        "Product": "gene" # Product is a special case, but we treat it as a gene parent
        # "gene": None  # Gene is the top-level feature, no parent should be inferred
    }
    SEMICOLON_REGEX = re.compile(r";{2,}")
    ID_REGEX = re.compile(r"(?:^|;)\s*ID=([^;]+)")
    BINGE_TYPES = ["gene", "mRNA", "transcript", "exon", "CDS"] # feature types that BINge makes use of
    
    @staticmethod
    def format_attributes(attributes):
        '''
        Despite how overengineered this may seem, it is necessary to handle cases where multiple redundant
        semi-colons exist, or when e.g., chemical names are embedded which may contain semi colons, not as a 
        delimiter, but as part of the value.
        '''
        # Run an initial cleaning of the string
        attributes = attributes.strip("\r\n\t; ")
        
        # Quickly handle the typical case where each ';' separates a single key=value pair
        pairs = [ pair.split("=") for pair in attributes.split(";") ]
        if all([ len(pair) == 2 for pair in pairs ]):
            return dict(pairs)
        
        multiSemiColons = sorted(set(GFF3Graph.SEMICOLON_REGEX.findall(attributes)), key=len, reverse=True)
        for multipleSemiColonString in multiSemiColons:
            attributes = attributes.replace(multipleSemiColonString, ";")
        
        # Parse string into pairs of key:value attributes
        splitAttributes = []
        for a in attributes.split("="):
            if ";" in a:
                splitAttributes += a.rsplit(";", maxsplit=1)
            else:
                splitAttributes.append(a)
        
        return { splitAttributes[i]: splitAttributes[i+1] for i in range(0, len(splitAttributes)-(len(splitAttributes)%2), 2) }
    
    def __init__(self, fileLocation, deduplicate=False, typesToParse=None):
        self.fileLocation = fileLocation
        self.ftypes = {} # stores ftype:[featureIDs...]
        self.parentFtypes = set() # stores keys in self.ftypes that point to parent-level features
        self.features = {} # stores featureID:GFF3Feature
        self.contigs = set() # stores unique feature .contig values
        
        self.ncls = None
        self._nclsType = None
        self._nclsIndex = None
        self._nclsMax = None
        
        self.parse_gff3(self.fileLocation, deduplicate, typesToParse)
        self.isGFF3Graph = True # flag for easier type checking
    
    @property
    def fileLocation(self):
        return self._fileLocation
    
    @fileLocation.setter
    def fileLocation(self, value):
        if not isinstance(value, str):
            raise ValueError("File location must be a string")
        if not os.path.isfile(value):
            raise FileNotFoundError(f"GFF3 file '{value}' is not a file")
        
        self._fileLocation = value
    
    def _format_new_feature_id(self, ftype):
        '''
        Parameters:
            ftype -- a string of a feature type that exists in self.ftypes
        Returns:
            newFeatureID -- a (most likely to be) unique feature ID, although
                            this is not guaranteed for weird GFF3s that are
                            trying to break things as edge cases
        '''
        return f"{ftype}.{len(self.ftypes[ftype]) + 1}"
    
    def _get_unique_feature_id(self, inputID, separator="."):
        featureID = inputID
        while featureID in self.features:
            self._idCounts[inputID] = self._idCounts.get(inputID, 0) + 1 # remembering this prevents recounting for each duplicate
            featureID = f"{inputID}{separator}{self._idCounts[inputID]}"
        return featureID
    
    def _skip_feature(self, attributes):
        '''
        Makes note of a feature which is not being parsed, so that its children are not mistaken
        for having a parent that is missing from the file.
        
        Parameters:
            attributes -- a string of the feature's attributes column.
        '''
        match = GFF3Graph.ID_REGEX.search(attributes)
        if match:
            featureID = match.group(1)
            self._skippedIDs.add(featureID)
            
            # Remove any placeholder made for this feature if its children occurred first
            if featureID in self.features and self.features[featureID].isInferred:
                self.ftypes[self.features[featureID].ftype].remove(featureID)
                del self.features[featureID]
    
    def _is_multiline(self, existingFeature, newFeature):
        '''
        The GFF3 specification has discontinuous features represented as multiple lines with the
        same ID. We expect that behaviour of any feature type except for transcripts, as these
        should instead have exon children. For those we want to see evidence that it's intentional
        i.e., pieces are numbered, since mistakenly combining two transcripts gives a wrong sequence.
        '''
        return existingFeature.ftype == newFeature.ftype and existingFeature.contig == newFeature.contig \
            and (not newFeature.ftype in ["mRNA", "transcript"] or (existingFeature.part != None and newFeature.part != None))
    
    def parse_gff3(self, gff3File, deduplicate=False, typesToParse=None):
        '''
        Parses a GFF3 file and populates the graph with features.
        
        Parameters:
            gff3File -- a string pointing to a GFF3 file location
                        to parse and populate this object with.
            deduplicate -- (OPTIONAL) a boolean indicating whether
                           duplicate feature IDs should raise an error
                           (False) or if we should automatically
                           deduplicate feature IDs (True) to avoid errors
            typesToParse -- (OPTIONAL) a list of strings indicating which feature
                            types to parse, or None to parse all types; limiting
                            this makes parsing substantially faster
        '''
        # Reset the graph
        self.fileLocation = gff3File
        self.ftypes = {}
        self.features = {}
        self.contigs = set()
        self._idCounts = {}
        self._skippedIDs = set()
        
        # Pause garbage collection
        """This process makes millions of objects, none of which can be garbage yet. Having Python repeatedly
        look through all of them would otherwise take as long as the parsing itself."""
        gcWasEnabled = gc.isenabled()
        gc.disable()
        try:
            self._parse_lines(typesToParse, deduplicate)
        finally:
            if gcWasEnabled:
                gc.enable()
        
        # Raise an error if we parsed no valid GFF3 features
        if len(self.features) == 0:
            raise ValueError(f"'{self.fileLocation}' does not appear to be a valid GFF3 file; is it empty or improperly formatted?")
    
    def _parse_lines(self, typesToParse, deduplicate):
        ftypeNames = {} # remembers the appropriate case of each ftype
        circularContigs = {} # contig:length for those noted as being circular
        
        # Parse the GFF3 file into a graph structure
        with read_gz_file(self.fileLocation) as fileIn:
            for line in fileIn:
                # Skip filler and comment lines
                if line.startswith("#"):
                    continue
                sl = line.strip("\r\n\t;'\" ").split("\t")
                if len(sl) != 9:
                    continue
                
                # Extract information from this line
                contig, source, ftype, start, end, \
                    score, strand, frame, attributes = sl
                if not ftype in ftypeNames:
                    ftypeNames[ftype] = GFF3Feature.make_ftype_case_appropriate(ftype)
                ftype = ftypeNames[ftype]
                
                # Note circular contigs
                if ftype == "region" and "Is_circular=true" in attributes:
                    circularContigs[contig] = int(end)
                
                # Skip irrelevant feature types
                if typesToParse != None and not ftype in typesToParse:
                    self._skip_feature(attributes)
                    continue
                
                start = int(start)
                end = int(end)
                if start > end: # occurs with trans-spliced mRNAs in NCBI GFF3s
                    start, end = end, start
                attributes = GFF3Graph.format_attributes(attributes)
                
                # Skip the children of irrelevant feature types e.g., lnc_RNA exons
                if self._skippedIDs and ftype in ["exon", "CDS"] and "Parent" in attributes \
                    and all([ x.strip() in self._skippedIDs for x in attributes["Parent"].split(",") ]):
                        continue
                
                # Establish or populate tracking containers
                self.ftypes.setdefault(ftype, [])
                self.contigs.add(contig)
                
                # Get the ID attribute
                if not "ID" in attributes:
                    featureID = self._format_new_feature_id(ftype)
                else:
                    featureID = attributes["ID"]
                
                # Get the parent ID(s) attribute
                if not "Parent" in attributes:
                    parentIDs = []
                    self.parentFtypes.add(ftype)
                else:
                    parentIDs = [ x.strip() for x in attributes["Parent"].split(",") ]
                
                # Create a feature object
                feature = GFF3Feature(ID=featureID, ftype=ftype,
                                      start=start, end=end, strand=strand,
                                      source=source, score=score, frame=frame, attributes=attributes,
                                      contig=contig, children=[], parents=parentIDs)
                
                if contig in circularContigs and end > circularContigs[contig]:
                    feature.circularLength = circularContigs[contig]
                
                # Index the feature if it doesn't already exist
                if not featureID in self.features:
                    self.add(feature)
                # Specifically handle exons or CDS which are allowed to have duplicated IDs
                elif ftype in ["exon", "CDS"]:
                    feature.ID = self._get_unique_feature_id(featureID)
                    self.add(feature)
                # Handle other duplicated feature types
                else:
                    existingFeature = self.features[featureID]
                    
                    # Handle inferred features
                    if existingFeature.isInferred:
                        # Check that inferred details are correct
                        if existingFeature.ftype != ftype:
                            raise UnsortedGff3Error(f"Feature ID '{featureID}' has a different type '{ftype}' than previously inferred '{existingFeature.ftype}'")
                        if existingFeature.contig != contig:
                            raise UnsortedGff3Error(f"Feature ID '{featureID}' has a different contig '{contig}' than previously inferred '{existingFeature.contig}'")
                        
                        # Update feature details
                        existingFeature.start = start
                        existingFeature.end = end
                        existingFeature.strand = strand
                        existingFeature.source = source
                        existingFeature.score = score
                        existingFeature.frame = frame
                        existingFeature.attributes = attributes
                        existingFeature.parents.update(parentIDs) # add parents to existing set
                        existingFeature.isInferred = False # turn off flag since we found the feature
                        self.add(existingFeature) # re-add to ensure parents are updated correctly
                    
                    # Handle features that are split over multiple lines
                    elif self._is_multiline(existingFeature, feature):
                        existingFeature.start = min(existingFeature.start, start)
                        existingFeature.end = max(existingFeature.end, end)
                        if existingFeature.strand != feature.strand:
                            existingFeature.strand = "?"
                        self._add_to_parents(existingFeature, feature.parents.difference(existingFeature.parents))
                    
                    # Handle truly duplicated features
                    else:
                        if deduplicate:
                            newFeatureID = self._format_new_feature_id(ftype)
                            feature.ID = newFeatureID # although ID should be "immutable" it is not added into this graph yet so this is acceptable
                            self.add(feature)
                        else:
                            raise DuplicateFeatureError(f"Feature ID '{featureID}' occurs more than once in file '{self.fileLocation}'")
    
    def add(self, feature):
        # Store a new feature within the graph
        if not feature.ID in self.features:
            self.ftypes.setdefault(feature.ftype, []) # necessary if first occurrence of a subfeature preceeds its parent type
            self.ftypes[feature.ftype].append(feature.ID)
            self.features[feature.ID] = feature
        
        self._add_to_parents(feature, feature.parents)
    
    def _add_to_parents(self, feature, parentIDs):
        # Update graph features with parent-child relationships
        for parentID in list(parentIDs):
            # Associate the feature with its existing parents
            if parentID in self.features:
                self.features[parentID].add_child(feature)
            # Ignore parents that we have intentionally not parsed
            elif parentID in self._skippedIDs:
                continue
            # Create a placeholder for the parent if it doesn't exist
            else:
                if feature.ftype in GFF3Graph.PARENT_INFERENCE:
                    parentFeature = GFF3Feature(parentID, GFF3Graph.PARENT_INFERENCE[feature.ftype],
                                                contig=feature.contig, children=[feature],
                                                isInferred=True)
                    self.add(parentFeature)
                else:
                    raise ValueError("Your GFF3 is not sorted in top-down hierarchical order which has caused an error; " +
                                     f"I encountered a {feature.ftype} with ID '{feature.ID}' that has a parent '{parentID}' which has " + 
                                     f"not yet appeared in your GFF3 file. I am unsure what parent type to infer for " +
                                     f"'{feature.ftype}' features, so I cannot continue parsing. Sort your GFF3 file in " +
                                     "conventional top-down hierarchical order before trying again.")
    
    def qc(self, typesToCheck=None):
        '''
        Runs a quality control check on the GFF3Graph object to ensure that all
        features are properly linked.
        
        Prints a warning if any features are found that have no parents or children.
        
        Parameters:
            typesToCheck -- an iterable of strings indicating the feature types to check
                            for dangling features. If None, all feature types are checked.
        '''
        danglingFeatures = {}
        for feature in self:
            if typesToCheck == None or feature.ftype in typesToCheck:
                if len(feature.parents) == 0 and len(feature.children) == 0:
                    danglingFeatures.setdefault(feature.ftype, 0)
                    danglingFeatures[feature.ftype] = 1
        
        if len(danglingFeatures) != 0:
            print(f"WARNING: Parsing '{self.fileLocation}' resulted in dangling features with no parents or children, " +
                  "which is likely due to an unsorted or incorrectly formatted GFF3 file. This may cause issues with " +
                  "BINge's functionality.")
            for ftype, count in danglingFeatures.items():
                print(f"# {count} '{ftype}' feature{'s have' if count > 1 else ' has'} no parents or children")
    
    @property
    def parents(self):
        '''
        Iterates through this GFF3Graph object to yield all features that are
        at the parent level. Beginning with self.parentFtypes, a set which
        only contains ftypes with at least one parent-level feature, we loop
        through all features under those ftype(s) and yield features which
        lack any parents.
        '''
        for ftype in sorted(self.parentFtypes):
            for featureID in self.ftypes[ftype]:
                feature = self[featureID]
                if len(feature.parents) == 0: # we don't trust the GFF3 file to have an ftype ALWAYS be a parent or a child
                    yield feature
    
    def get_feature_parents(self, feature, parents=None):
        '''
        Climbs up any parent(s) to get to the top-level of a given feature. Will return
        the input feature if it is already at the top-level.
        '''
        if parents is None:
            parents = []
        
        if len(feature.parents) == 0:
            parents.append(feature)
        else:
            for parentID in feature.parents:
                return self.get_feature_parents(self[parentID])
        
        return parents
    
    def binge_iterator(self, isMicrobial=False):
        '''
        Makes use of this GFF3Graph class for a specific kind of iteration
        that BINge makes use of. This is being implemented in order to enable
        plug-and-play substitution of the previous GFF3 parsing logic of
        BINge with the newer GFF3Graph approach.
        '''
        # Configuration for microbial or normal GFF3
        if isMicrobial:
            subfeature = ["gene"]
        else:
            subfeature = ["mRNA", "transcript"]
        
        warnedOnce = False
        for subftype in subfeature:
            if subftype in self.ftypes:
                for featureID in self.ftypes[subftype]:
                    feature = self.features[featureID]
                    
                    # Skip features which gff3_to_fasta() is unable to produce a sequence for
                    if feature.isUnresolvable:
                        continue
                    
                    # Render a CDS coordinates list from the CDS features
                    try:
                        feature.CDS # raises an error if absent
                        cdsCoords = sorted([ [f.start, f.end, f.frame] for f in feature.sequence_children("CDS") ])
                    except:
                        # Handle CDS feature absence via warning
                        if not warnedOnce:
                            print(f"WARNING: '{feature.ID}' lacks CDS features; " + 
                                f"similar warnings for file '{self.fileLocation}' will be suppressed.")
                            warnedOnce = True
                        continue
                    
                    # Render a exon coordinates list from the exon features
                    if isMicrobial:
                        exonCoords = cdsCoords
                    else:
                        # Handle exon feature absence silently
                        "If we get to here, we have a CDS feature, so the exon becomes mostly irrelevant"
                        try:
                            exonCoords = sorted([ [f.start, f.end, f.frame] for f in feature.exon ])
                        except:
                            exonCoords = cdsCoords
                    
                    yield feature.ID, feature.contig, feature.strand, \
                          exonCoords, cdsCoords
    
    def __getitem__(self, key):
        return self.features[key]
    
    def __len__(self):
        return len(self.features)
    
    def __iter__(self):
        return iter(self.features.values())
    
    def __contains__(self, item):
        return item.ID in self.features
    
    def has_key(self, key):
        return key in self.features
    
    def keys(self):
        return self.features.keys()
    
    def values(self):
        return self.features.values()
    
    def items(self):
        return self.features.items()
    
    def __repr__(self):
        return "<GFF3Graph object;file='{0}';num_contigs={1};{2}>".format(
            self.fileLocation,
            len(self.contigs),
            ";".join(["num_{0}={1}".format(key, len(self.ftypes[key])) for key in self.ftypes.keys()])
        )

class GmapGFF3:
    def __init__(self, fileLocation):
            self.fileLocation = fileLocation
            self.isGmapGFF3 = True # flag for easier type checking
    
    @staticmethod
    def _build_data_to_yield(thisFeature):
        # Parse out variables from mRNA line
        contig, _, _, start, end, \
            _, strand, _, attributes \
            = thisFeature[1]
        
        # Start building a data structure to yield
        dataDict = {"contig": contig, "start": int(start), "end": int(end), "strand": strand}
        
        # Get the GMAP alignment quality attributes
        for attribute in attributes.split(";"):
            key, value = attribute.split("=", maxsplit=1)
            if key in ["identity", "coverage"]:
                dataDict[key] = float(value)
            elif key == "indels":
                dataDict[key] = int(value)
            elif key == "Name":
                dataDict["Name"] = value
        
        # Get the exons
        dataDict["exons"] = []
        for _sl in thisFeature[2:]:
            contig, _, featureType, start, end, \
                _, strand, _, attributes \
                = _sl
            if featureType == "exon":
                dataDict["exons"].append([int(start), int(end)])
        dataDict["exons"] = sorted(dataDict["exons"])
        
        return dataDict
    
    def __iter__(self):
        '''
        Provides a simple iterator for a GMAP GFF3 file which yields only the
        relevant details for BINge. Assumes the file is sorted as is the case
        with GMAP output.
        '''
        thisAlignment = []
        hasHeader = False
        with open(self.fileLocation, "r") as fileIn:
            for line in fileIn:
                sl = line.rstrip("\t\r\n ").split("\t")
                hasHeader = hasHeader or line.startswith("##gff-version")
                
                # Skip comment / irrelevant lines
                if line.startswith("#") or len(sl) != 9: # gff3 lines are always 9 long
                    continue
                
                # Handle content lines
                else:
                    featureType = sl[2]
                    
                    # Yield a completed gene data dictionary
                    if featureType == "gene" and thisAlignment != []:
                        dataDict = GmapGFF3._build_data_to_yield(thisAlignment)
                        
                        # Reset our feature storage, and yield result now
                        thisAlignment = []
                        yield dataDict
                    
                    # Build an ongoing feature
                    thisAlignment.append(sl)
        
        # Yield the last feature in the GFF3
        if thisAlignment != []:
            dataDict = GmapGFF3._build_data_to_yield(thisAlignment)
        elif hasHeader: # the aligner ran properly, but none of its sequences could be aligned
            return
        else:
            raise ValueError(f"'{self.fileLocation}' does not appear to be a valid GFF3 file; is it empty or improperly formatted?")
        yield dataDict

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
                genes.setdefault(geneID, []) # genes can be split over multiple lines e.g., if trans-spliced
            elif ftype == "mrna":
                mrnaID = attributes.get("ID", f"mRNA.{len(mrnaParents) + 1}")
                if mrnaID in mrnaParents and not "part" in attributes: # likewise, but only if the pieces are numbered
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
