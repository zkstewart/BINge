import os, re, sys

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from validation import touch_ok
from external import run_program

class Minimap2:
    '''
    Provides an alternative to GMAP for aligning CDS sequences against a genome. Alignments are
    written in the same GFF3 layout that GMAP uses, limited to the details which BINge needs, so
    that clustering is not affected by which program was used.
    
    Attributes:
        query -- a string indicating the location of a FASTA file with CDS sequences.
        target -- a string indicating the location of a genome FASTA file.
        minimap2Dir -- a string indicating the location of the minimap2 executable.
        threads -- (OPTIONAL) an integer value specifying the number of threads to run.
    '''
    CIGAR_REGEX = re.compile(r"(\d+)([MIDN=X])")
    PARAMETERS = [
        "-x", "splice:hq", # spliced alignment of accurate sequences
        "-k", "13", "-w", "4", # smaller seeds than the preset, to find short exons
        "-u", "f", # CDS are always in their sense orientation
        "-N", "5", "-G", "500k", # equivalent to the settings used for GMAP
        "-c" # calculate exact alignments
    ]
    
    def __init__(self, query, target, minimap2Dir, threads=1):
        for fileName in [query, target]:
            if not os.path.isfile(fileName):
                raise FileNotFoundError(f"minimap2 input '{fileName}' does not point to an existing file")
        
        self.query = query
        self.target = target
        self.minimap2Exe = os.path.join(minimap2Dir, "minimap2")
        self.threads = threads
    
    def align(self, outFile):
        '''
        Parameters:
            outFile -- a string indicating the location to write the GFF3 output file to.
        '''
        pafFile = f"{outFile}.paf.tmp"
        try:
            run_program([self.minimap2Exe, *Minimap2.PARAMETERS, "-t", self.threads, self.target, self.query],
                        "minimap2 alignment", stdout=pafFile)
            Minimap2.paf_to_gff3(pafFile, outFile)
        finally:
            if os.path.exists(pafFile):
                os.unlink(pafFile)
    
    @staticmethod
    def parse_paf_line(line):
        '''
        Parameters:
            line -- a string of a PAF line which includes the 'cg' tag (i.e., minimap2 -c)
        Returns:
            alignment -- a dictionary with the same keys and meanings as those which
                         are yielded by GmapGFF3.
        '''
        sl = line.rstrip("\r\n").split("\t")
        queryLength, queryStart, queryEnd = map(int, sl[1:4])
        targetStart, targetEnd, matches, alignLength = [ int(sl[i]) for i in [7, 8, 9, 10] ]
        cigar = next(( tag[5:] for tag in sl[12:] if tag.startswith("cg:Z:") ), None)
        if cigar == None:
            raise ValueError("minimap2 PAF line lacks the 'cg' tag; cannot determine exon positions")
        
        # Obtain exons by splitting the alignment at each intron ('N')
        exons, indels = [], 0
        exonStart = position = targetStart
        for length, operation in Minimap2.CIGAR_REGEX.findall(cigar):
            length = int(length)
            if operation in "ID":
                indels += length
            if operation == "N":
                exons.append([exonStart+1, position]) # GFF3 is 1-based
                exonStart = position + length
            if operation != "I":
                position += length
        exons.append([exonStart+1, position])
        
        return {
            "Name": sl[0], "contig": sl[5], "strand": sl[4],
            "start": targetStart+1, "end": targetEnd, "exons": exons,
            "coverage": round(100 * (queryEnd - queryStart) / queryLength, 1), # GMAP rounds to 1 decimal place, and
            "identity": round(100 * matches / alignLength, 1),                 # BINge's cutoffs are based on that
            "indels": indels
        }
    
    @staticmethod
    def paf_to_gff3(pafFile, gff3File):
        with open(pafFile, "r") as fileIn, open(gff3File, "w") as fileOut:
            fileOut.write("##gff-version 3\n")
            isEmpty = True
            for index, line in enumerate(fileIn):
                a = Minimap2.parse_paf_line(line)
                isEmpty = False
                
                geneID = f"path{index+1}"
                features = [
                    ["gene", a["start"], a["end"], f"ID={geneID};Name={a['Name']}"],
                    ["mRNA", a["start"], a["end"], f"ID={geneID}.mrna;Name={a['Name']};Parent={geneID};" +
                        f"coverage={a['coverage']};identity={a['identity']};indels={a['indels']}"]
                ] + [
                    ["exon", start, end, f"ID={geneID}.exon{i+1};Name={a['Name']};Parent={geneID}.mrna"]
                    for i, (start, end) in enumerate(a["exons"])
                ]
                for ftype, start, end, attributes in features:
                    fileOut.write(f"{a['contig']}\tminimap2\t{ftype}\t{start}\t{end}\t.\t{a['strand']}\t.\t{attributes}\n")
        
        if isEmpty:
            print(f"WARNING: no alignments were found for '{gff3File}'")

def auto_minimapping(targetGenomes, annotatedGenomes, transcriptomes, mappingDir, minimap2Dir, threads):
    '''
    Uses minimap2 to align all CDS files to all target genomes. Equivalent to auto_gmapping(),
    for which parameters are described.
    '''
    queries = [*[tg for tg in targetGenomes if tg.cds != None], # .cds is set if target/ref genome was provided with a GFF3
               *annotatedGenomes,
               *transcriptomes]
    
    for query in queries:
        for genome in targetGenomes:
            outputFileName = os.path.join(mappingDir, f"{query.prefix}_to_{genome.prefix}_minimap2.gff3")
            if not (os.path.exists(outputFileName) and os.path.exists(outputFileName + ".ok")):
                print(f"# Performing minimap2 alignment of '{query.prefix}' to '{genome.prefix}'")
                Minimap2(query.cds, genome.fasta, minimap2Dir, threads).align(outputFileName)
                touch_ok(outputFileName)
