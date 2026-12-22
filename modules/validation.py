import os, sys, shutil
from pathlib import Path

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from locations import Locations
from parsing import read_gz_file

class DirectoryNotFoundError(Exception):
    pass

def _validate_gmap(args):
    if args.gmapDir == None:
        gmap = shutil.which("gmap")
        gmap_build = shutil.which("gmap_build")
        
        # Raise error if we failed to find the executables
        if gmap == None or gmap_build == None:
            raise FileNotFoundError("--gmapDir wasn't specified, and either 'gmap' or 'gmap_build' are " + 
                                    "missing from your PATH")
        else:
            gmapDir = os.path.dirname(gmap)
            gmap_buildDir = os.path.dirname(gmap_build)
            
            # Raise errors if they're not in the same spot
            if gmapDir != gmap_buildDir:
                raise ValueError("--gmapDir wasn't specified, and I found 'gmap' or 'gmap_build' in " + 
                                 "different locations in your PATH. Make sure they're in the same " +
                                 "directory and try again.")
            
            # Set the value so we can use it later
            args.gmapDir = gmapDir
    else:
        if not os.path.isdir(args.gmapDir):
            raise FileNotFoundError(f"Unable to locate the GMAP directory '{args.gmapDir}'")

def _validate_minimap2(args):
    if args.minimap2Dir == None:
        minimap2 = shutil.which("minimap2")
        if minimap2 == None:
            raise FileNotFoundError("--minimap2Dir wasn't specified, and 'minimap2' is missing from your PATH")
        args.minimap2Dir = os.path.dirname(minimap2)
    elif not os.path.isfile(os.path.join(args.minimap2Dir, "minimap2")):
        raise FileNotFoundError(f"Unable to locate 'minimap2' within the directory '{args.minimap2Dir}'")

def _set_aligner(args, locations):
    '''
    Sets the aligner to use if the user has not specified one, and validates that a resumed
    analysis is using the same aligner. Mixing the alignments of different programs would make
    clustering results unpredictable, and 'cluster' can resume from a previous run without
    noticing that the alignments have changed.
    '''
    previousAligner = locations.aligner
    if args.aligner == None:
        args.aligner = previousAligner if previousAligner != None \
                       else "gmap" if args.gmapDir != None \
                       else "minimap2"
    
    if previousAligner not in [None, args.aligner]:
        raise ValueError(f"'{args.workingDirectory}' already contains {previousAligner} alignments, but " +
                         f"you've specified '--aligner {args.aligner}'; initialise a new directory instead.")

def validate_args(args):
    args.workingDirectory = os.path.abspath(args.workingDirectory)
    if not os.path.exists(args.workingDirectory):
        if args.mode in ["initialise", "init"]:
            try:
                os.mkdir(args.workingDirectory)
                print(f'Working directory was created during argument validation')
            except Exception as e:
                raise Exception((f"An error occurred when trying to create the working directory '{args.workingDirectory}'" + 
                                "This probably means you've indicated a directory wherein the parent " + 
                                "directory does not already exist. The exact error being raised is: " +
                                e.message
                                ))
        else:
            raise DirectoryNotFoundError((f"Working directory (-d {args.workingDirectory}) does not exist. Run " +
                                          "'BINge.py initialise' first to establish the necessary file structure"))
    elif os.path.isdir(args.workingDirectory):
        if args.mode in ["initialise", "init"]:
            print("Working directory already exists; will attempt to resume a previous initialisation...")
    else:
        raise DirectoryNotFoundError((f"Value provided to -d ({args.workingDirectory}) exists, but does not appear " +
                                      "to be a directory. Make sure you specify the folder location produced by " +
                                      "'BINge.py initialise'"))

def validate_init_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory) # performs validation implicitly
    
    # Validate -ig file locations
    for inputArgument in args.inputGff3Files:
        if not inputArgument.count(",") == 1:
            raise ValueError(f"-ig value '{inputArgument}' must have 1 comma in it separating GFF3,genome files")
        
        for inputFile in inputArgument.split(","):
            if not os.path.isfile(inputFile):
                raise ValueError(f"Unable to locate the file '{inputFile}' from the -ig argument '{inputArgument}'")
    
    # Validate -ix file locations
    for inputArgument in args.inputTxomeFiles:
        if not inputArgument.count(",") in [0, 2]:
            raise ValueError(f"-ix value '{inputArgument}' must have 0 or two commas in it (commas would separate " +
                             "mRNA,CDS,protein files)")
        
        for inputFile in inputArgument.split(","):
            if not os.path.isfile(inputFile):
                raise ValueError(f"Unable to locate the file '{inputFile}' from the -ix argument '{inputArgument}'")
    
    # Validate -i file locations
    hasGFF3 = False
    for inputArgument in args.targetGenomeFiles:
        if not inputArgument.count(",") <= 1:
            raise ValueError(f"-i value '{inputArgument}' must have 0 or one comma in it (comma would separate GFF3,genome files)")
        
        hasGFF3 = True if inputArgument.count(",") == 1 else hasGFF3
        for inputFile in inputArgument.split(","):
            if not os.path.isfile(inputFile):
                raise FileNotFoundError(f"Unable to locate the -i file '{inputFile}'")
    
    # Validate that at least one value was given to --ig or --ix or -i has a GFF3 file
    if len(args.inputGff3Files) == 0 and len(args.inputTxomeFiles) == 0 and (not hasGFF3):
        raise ValueError("You must specify at least one --ig, --ix, or -i (with a GFF3) argument")
    
    # Validate numeric parameters
    if args.threads < 1:
        raise ValueError("--threads should be given a value >= 1")
    if args.translationTable < 0:
        raise ValueError("--translationTable should be given a value >= 0")
    if args.translationTable in [7, 8, 17, 18, 19, 20]:
        raise ValueError(f"--translationTable {args.translationTable} is not a valid NCBI table")
    if args.translationTable > 33:
        raise ValueError("--translationTable was given a value > 33; this is not a valid NCBI table")
    
    # Give warning if translation table is 1 when --microbial is indicated
    if args.isMicrobial and args.translationTable == 1:
        print("WARNING: You've indicated --microbial and --translationTable 1; " + 
              "this is the standard table for Eukaryotes, not Prokaryotes. Your " + 
              "results may be incorrect.")
    
    # Validate aligner choice and location
    _set_aligner(args, locations)
    if args.aligner == "minimap2":
        _validate_minimap2(args)
    else:
        _validate_gmap(args)
    
    return locations

def validate_cluster_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Validate numeric BINge parameters
    if args.threads < 1:
        raise ValueError("--threads should be given a value >= 1")
    if not 0.0 < args.identity <= 1.0:
        raise ValueError("--identity should be given a value greater than zero, and equal to " + 
                         "or less than 1")
    if not 0.0 < args.clusterVoteThreshold <= 1.0:
        raise ValueError("--clusterVoteThreshold should be given a value greater than zero, and equal to " + 
                         "or less than 1")
    
    # Validate optional MMseqs2 parameters
    if args.unbinnedClusterer in ["mmseqs-cascade", "mmseqs-linclust"]:
        # Validate MMseqs2 location (if applicable)
        if args.mmseqsDir == None:
            mmseqs = shutil.which("mmseqs")
            if mmseqs == None:
                raise FileNotFoundError("--mmseqsDir wasn't specified, and 'mmseqs' is missing from your PATH")
            args.mmseqsDir = os.path.dirname(mmseqs)
        
        # Validate remaining parameters
        if not os.path.isdir(args.mmseqsDir):
            raise FileNotFoundError(f"Unable to locate the MMseqs2 directory '{args.mmseqsDir}'")
        if args.mmseqsEvalue < 0:
            raise ValueError("--mmseqsEvalue must be greater than or equal to 0")
        if not 0 <= args.mmseqsCoverage <= 1.0:
            raise ValueError("--mmseqsCov must be a float in the range 0.0 -> 1.0")
        "--mode is controlled by argparse choices"
        
        # Validate "MMS-CASCADE" parameters
        if args.mmseqsSensitivity in ["5.7", "7.5"]:
            args.mmseqsSensitivity = float(args.mmseqsSensitivity)
        else:
            args.mmseqsSensitivity = int(args.mmseqsSensitivity)
        
        if args.mmseqsSteps < 1:
            raise ValueError("--mmseqsSteps must be greater than or equal to 1")
    
    # Validate optional CD-HIT parameters
    if args.unbinnedClusterer == "cd-hit":
        # Validate CD-HIT location (if applicable)
        if args.cdhitDir == None:
            cdhitest = shutil.which("cd-hit-est")
            if cdhitest == None:
                raise FileNotFoundError("--cdhitDir wasn't specified, and 'cd-hit-est' is missing from your PATH")
            args.cdhitDir = os.path.dirname(cdhitest)
        
        # Validate remaining parameters
        if not os.path.isdir(args.cdhitDir):
            raise FileNotFoundError(f"Unable to locate the CD-HIT directory '{args.cdhitDir}'")
        if not 0.0 <= args.cdhitShortCov <= 1.0:
            raise ValueError("--cdhitShortCov should be given a value in the range of 0 -> 1 (inclusive)")
        if not 0.0 <= args.cdhitLongCov <= 1.0:
            raise ValueError("--cdhitLongCov should be given a value in the range of 0 -> 1 (inclusive)")
        if not args.cdhitMem >= 100:
            raise ValueError("--cdhitMem should be given a value at least greater than 100 (megabytes)")
    
    return locations

def validate_view_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Validate that viewed directory exists
    locations.runName = args.analysisFolder
    args.runDir = locations.resolve_runName(locations.analysisDir) # performs validation implicitly
    
    return locations

def validate_blast_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Validate that sequences directory exists
    if not os.path.isdir(locations.sequencesDir):
        raise FileNotFoundError(f"Unable to locate '{locations.sequencesDir}'; " +
                                "have you run the initialisation step yet?")
    
    # Validate that the BLAST database exists
    args.targetFile = os.path.abspath(args.targetFile)
    if not os.path.isfile(args.targetFile):
        raise FileNotFoundError(f"Unable to locate the -t FASTA file '{args.targetFile}'")
    
    # Validate that MMseqs2 executable is locateable
    if args.mms2Exe == None:
        mms2 = shutil.which("mmseqs")
        if mms2 == None:
            raise FileNotFoundError("--mms2 wasn't specified, and 'mmseqs' is missing from your PATH")
        args.mms2Exe = mms2
    else:
        if not os.path.isfile(args.mms2Exe):
            raise FileNotFoundError(f"Unable to locate the MMseqs2 executable '{args.mms2Exe}'")
    args.mms2Exe = os.path.abspath(args.mms2Exe)
    
    # Validate numeric parameters
    if args.threads < 1:
        raise ValueError("--threads should be given a value >= 1")
    
    return locations

def validate_salmon_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Validate that sequences directory exists
    if not os.path.isdir(locations.sequencesDir):
        raise FileNotFoundError(f"Unable to locate '{locations.sequencesDir}'; " +
                                "have you run the initialisation step yet?")
    
    # Validate that reads directory exists
    for rDir in args.readsDir:
        if not os.path.isdir(rDir):
            raise FileNotFoundError(f"Unable to locate the -r reads directory '{args.rDir}'")
    
    # Validate that salmon executable is locateable
    if args.salmonExe == None:
        salmon = shutil.which("salmon")
        if salmon == None:
            raise FileNotFoundError("--salmon wasn't specified, and 'salmon' is missing from your PATH")
        args.salmonExe = salmon
    else:
        if not os.path.isfile(args.salmonExe):
            raise FileNotFoundError(f"Unable to locate the salmon executable '{args.salmonExe}'")
    args.salmonExe = os.path.abspath(args.salmonExe)
    
    # Validate numeric parameters
    if args.threads < 1:
        raise ValueError("--threads should be given a value >= 1")
    
    return locations

def validate_filter_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Derive the analysis directory name (without following symlink yet)
    locations.runName = args.analysisFolder
    
    # Validate that analysis directory exists
    args.runDir = locations.resolve_runName(locations.analysisDir)
    
    # Validate that the cluster file exists
    args.bingeFile = os.path.join(args.runDir, locations.clusterFile)
    if not (os.path.isfile(args.bingeFile) and os.path.exists(args.bingeFile + ".ok")):
        raise FileNotFoundError(f"Unable to locate '{locations.clusterFile}' and/or " + 
                                f"'{locations.clusterFile}.ok' within '{args.runDir}'")
    
    # Validate cluster file format
    isBinge = validate_cluster_file(args.bingeFile)
    if not isBinge:
        raise ValueError(f"The file '{args.bingeFile}' does not appear to be a BINge cluster file; " + 
                         "has this been corrupted somehow?")
    
    # Validate BLAST file (if applicable)
    if args.useBLAST:
        print("# --useBLAST was specified; will attempt to use previous 'blast' file for filtering...")
        args.blastFile = os.path.join(locations.blastDir, locations.blastFile)
        if not (os.path.isfile(args.blastFile) and os.path.exists(args.blastFile + ".ok")):
            raise FileNotFoundError(f"Unable to locate '{locations.blastFile}' or " + 
                                    f"'{locations.blastFile}.ok' within '{locations.blastDir}'")
    
    # Validate salmon files (if applicable)
    if args.useSalmon:
        print("# --useSalmon was specified; will attempt to use salmon quant files for filtering...")
        args.salmonFiles = locations.salmonFiles
    
    # Validate numeric parameters
    if args.evalue < 0:
        raise ValueError("--evalue must be a positive float value >= 0")
    if args.readLength < 1:
        raise ValueError("--readLength must be a positive integer value >= 1")
    if args.minimumLength < 0:
        raise ValueError("--length must be a positive integer value >= zero")
    
    return locations

def validate_representatives_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Derive the analysis directory name (without following symlink yet)
    locations.runName = args.analysisFolder
    
    # Locate the cluster file we'll preferentially use
    args.bingeFile = _locate_raw_or_filtered_results(args, locations)
    
    # Validate cluster file format
    isBinge = validate_cluster_file(args.bingeFile)
    if not isBinge:
        raise ValueError(f"The file '{args.bingeFile}' does not appear to be a BINge cluster file; " + 
                         "has this been corrupted somehow?")
    
    # Validate numeric parameters
    if args.evalue < 0:
        raise ValueError("--evalue must be a positive float value >= 0")
    
    # Validate BLAST file (if applicable)
    if args.useBLAST:
        print("# --useBLAST was specified; will attempt to use previous 'blast' file for representative picking...")
        args.blastFile = os.path.join(locations.blastDir, locations.blastFile)
        if not (os.path.isfile(args.blastFile) and os.path.exists(args.blastFile + ".ok")):
            raise FileNotFoundError(f"Unable to locate '{locations.blastFile}' or " + 
                                    f"'{locations.blastFile}.ok' within '{locations.blastDir}'")
    
    # Validate salmon files (if applicable)
    if args.useSalmon:
        print("# --useSalmon was specified; will attempt to use salmon quant files for representative picking...")
        args.salmonFiles = locations.salmonFiles
    
    return locations

def validate_dge_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Derive the analysis directory name (without following symlink yet)
    locations.runName = args.analysisFolder
    
    # Locate the cluster file we'll preferentially use
    args.bingeFile = _locate_raw_or_filtered_results(args, locations)
    
    # Validate cluster file format
    isBinge = validate_cluster_file(args.bingeFile)
    if not isBinge:
        raise ValueError(f"The file '{args.bingeFile}' does not appear to be a BINge cluster file; " + 
                         "has this been corrupted somehow?")
    
    # Validate salmon files
    args.salmonFiles = locations.salmonFiles
    
    return locations

def validate_annotate_args(args):
    # Validate working directory
    locations = Locations(args.workingDirectory)
    
    # Derive the analysis directory name (without following symlink yet)
    locations.runName = args.analysisFolder
    
    # Locate the cluster file we'll preferentially use
    args.bingeFile = _locate_raw_or_filtered_results(args, locations)
    
    # Validate cluster file format
    isBinge = validate_cluster_file(args.bingeFile)
    if not isBinge:
        raise ValueError(f"The file '{args.bingeFile}' does not appear to be a BINge cluster file; " + 
                         "has this been corrupted somehow?")
    
    # Validate numeric parameters
    if args.evalue < 0:
        raise ValueError("--evalue must be a positive float value >= 0")
    if args.numHits < 1:
        raise ValueError("--numhits must be a positive integer value >= 1")
    
    # Validate BLAST file 
    args.blastFile = os.path.join(locations.blastDir, locations.blastFile)
    if not (os.path.isfile(args.blastFile) and os.path.exists(args.blastFile + ".ok")):
        raise FileNotFoundError(f"Unable to locate '{locations.blastFile}' or " + 
                                f"'{locations.blastFile}.ok' within '{locations.blastDir}'; " +
                                "have you run 'blast' yet?")
    
    # Validate idmapping_selected.tab file
    if not os.path.isfile(args.idmappingFile):
        raise FileNotFoundError(f"Unable to locate the -id file '{args.idmappingFile}'")
    
    # Validate go.obo file
    if not os.path.isfile(args.oboFile):
        raise FileNotFoundError(f"Unable to locate the -io file '{args.oboFile}'")
    
    # Validate that original target for BLAST search was a UniRef file
    args.targetFile = os.path.join(locations.blastDir, locations.targetFile)
    targetFileResolved = str(Path(args.targetFile).resolve())
    if not (os.path.isfile(args.targetFile) and os.path.isfile(targetFileResolved)):
        raise FileNotFoundError(f"Unable to locate the target file for BLAST search '{locations.targetFile}' -> '{targetFileResolved}'; " +
                                "have you moved the symlink or the original file it points to?")
    else:
        with read_gz_file(args.targetFile) as fileIn:
            firstLine = fileIn.readline()
            if not firstLine.startswith(">UniRef"):
                raise ValueError(f"The target file for BLAST search '{locations.targetFile}' -> '{targetFileResolved}' " +
                                 "does not appear to be a UniRef file; I expect it to start with '>UniRef'")
            else:
                args.databaseTag = firstLine.split("_")[0][1:] # remove the '>'
    
    return locations

def _locate_raw_or_filtered_results(args, locations):
    rawRunDir = os.path.join(locations.analysisDir, locations.runName)
    filterRunDir = os.path.join(locations.filterDir, locations.runName)
    
    if os.path.isdir(filterRunDir):
        print(f"Detected '{locations.runName}' within the 'filter' directory; will attempt to use this.")
        
        # Update the folder location (following symlink if necessary)
        filterRunDir = locations.resolve_runName(locations.filterDir)
        
        # Validate that the cluster file exists
        clusterFile = os.path.join(filterRunDir, locations.filteredClusterFile)
        if not (os.path.isfile(clusterFile) and os.path.exists(clusterFile + ".ok")):
            raise FileNotFoundError(f"Unable to locate '{locations.filteredClusterFile}' and " +
                                    f"'{locations.filteredClusterFile}.ok' within '{filterRunDir}'")
    else:
        print("No filtered results found; will try to use raw results instead.")
        print(f"Detected '{locations.runName}' within the 'analysis' directory; will attempt to use this.")
        
        # Update the folder location (following symlink if necessary)
        rawRunDir = locations.resolve_runName(locations.analysisDir)
        
        # Validate that the cluster file exists
        clusterFile = os.path.join(rawRunDir, locations.clusterFile)
        if not (os.path.isfile(clusterFile) and os.path.exists(clusterFile + ".ok")):
            raise FileNotFoundError(f"Unable to locate '{locations.clusterFile}' and " +
                                    f"'{locations.clusterFile}.ok' within '{rawRunDir}'")
    return clusterFile

# File validations
def validate_cluster_file(clusterFile):
    with open(clusterFile, "r") as fileIn:
        # Get the first two lines out of the file
        firstLine = fileIn.readline().rstrip("\r\n ")
        secondLine = fileIn.readline().rstrip("\r\n ")
        
        # Check if it conforms to BINge cluster file expectations
        if firstLine.startswith("#BINge clustering information file") \
            and secondLine.startswith("\t".join(["cluster_num", "sequence_id", "cluster_type"])):
                isBinge = True
        
        # Check if it conforms to CD-HIT file expectations
        elif firstLine.startswith(">Cluster 0") and secondLine.startswith("0"):
            isBinge = False
        
        # Raise an error otherwise
        else:
            errorMsg = (f"The input file '{clusterFile}' does not appear to be a BINge or " + 
                        "CD-HIT cluster file.\nYou should check your inputs and try again.")
            raise ValueError(errorMsg)
    
    return isBinge

def validate_fasta(fastaFile):
    '''
    Simple validator which just checks that the first character in a file is a '>'
    which likely means it's a FASTA file. If there are errors in the format that will
    not be detected here.
    
    Parameters:
        fastaFile -- a string indicating the location of a file to check.
    Returns:
        isFASTA -- a boolean where True means it is (probably) a FASTA, and False otherwise.
    '''
    with read_gz_file(fastaFile) as fileIn:
        firstLine = fileIn.readline()
        if not firstLine.startswith(">"):
            return False
        return True

def validate_gff3(gff3File):
    '''
    Simple validator which just checks that at least one line exists in a GFF3 file
    which loosely fits the format expectations. Specifically, that means the line
    must be tab-delimited and be composed of 9 columns with some general data type
    expectations. Comments ("#") are skipped over in search of the first non-comment
    line.
    
    Parameters:
        gff3File -- a string indicating the location of a file to check.
    Returns:
        isGFF3 -- a boolean where True means it is (probably) a GFF3, and False otherwise.
        errorMsg -- a string with the reason for why the format was detected as invalid, OR
                    None if isGFF3 == True
    '''
    with read_gz_file(gff3File) as fileIn:
        for line in fileIn:
            if not line.startswith("#"):
                if line.startswith(">"):
                    return False, "is a FASTA file"
                
                if not "\t" in line:
                    return False, "is not tab-delimited"
                
                sl = line.rstrip().split("\t")
                if not len(sl) == 9:
                    return False, f"is {len(sl)} columns, should be 9 columns"
                
                start, end = sl[3:5]
                try:
                    start = int(start)
                    end = int(end)
                except:
                    return False, f"column 4 ({start}) and 5 ({end}) should both be integers"
                
                attributes = sl[8]
                if not "=" in attributes:
                    return False, f"column 9 ({attributes}) should have 'KEY=VALUE;' layout"
                
                return True, None
    return False, "file may be empty"

def handle_symlink_change(existingLink, newLinkLocation):
    '''
    Detects if a symlink already exists and if it does, checks if it's pointing to the
    same location as the new link location. If it's not, an error is raised.
    
    Parameters:
        existingLink -- a string indicating the existing symlink file.
        newLink -- a string indicating where the symlink should point to.
    '''
    existingResolved = str(Path(existingLink).resolve())
    newResolved = str(Path(newLinkLocation).resolve())
    
    if existingResolved != newLinkLocation and existingResolved != newResolved:
        msg = f"File '{existingLink}' already points to '{existingResolved}'; and " + \
              f"you're trying to change it to '{newLinkLocation}'; initialise a new directory instead."
        raise FileExistsError(msg)

def touch_ok(fileName):
    '''
    Creates a file with the '.ok' suffix to indicate that a process has completed.
    
    Parameters:
        fileName -- a string indicating the file to create with the '.ok' suffix.
    '''
    if not fileName.endswith(".ok"):
        fileName = f"{fileName}.ok"
    open(fileName, "w").close()

def format_examples(idsToFormat):
    # Format information for error reporting
    numIDs = len(idsToFormat)
    examples = []
    for seqID in idsToFormat:
        if len(examples) == 10:
            examples.append("...")
            break
        examples.append(seqID)
    examples = ", ".join(examples)
    
    return numIDs, examples

def check_for_duplicates(filesToCheck):
    '''
    Checks the sequences being used by BINge for sequence ID duplication within each
    file, which will complicate/induce bugs in downstream activities. The same ID may
    occur in different files, since BINge identifies sequences by their file and ID.

    Parameters:
        filesToCheck -- a list of strings indicating the FASTA files to look through
    '''
    for fileToCheck in filesToCheck:
        # Check this file's sequences for duplicate IDs
        foundIDs = set()
        duplicatedIDs = set()
        with read_gz_file(fileToCheck) as fileIn:
            for line in fileIn:
                if line.startswith(">"):
                    seqID = line[1:].rstrip("\r\n ")
                    if not seqID in foundIDs:
                        foundIDs.add(seqID)
                    else:
                        duplicatedIDs.add(seqID)

        # Report the error (if relevant)
        if len(duplicatedIDs) != 0:
            # Format information for error reporting
            numDuplicates, examples = format_examples(duplicatedIDs)

            # Raise the error with an informative message
            errorMsg = (f"There are {numDuplicates} sequences with duplicated IDs within '{fileToCheck}'. " +
                        f"You should adjust your input file to make sure it has unique " +
                        f"identifiers for each sequence. Duplicated sequence identifiers include: {examples}"
            )
            raise ValueError(errorMsg)

def check_for_seqid_consistency(mrna, cds, aa):
    '''
    Checks the sequences provided for a transcriptome (trio of mrna,cds,aa) for
    equivalency in their sequence identifiers. This is important to prevent
    later issues with BINge_post representative extraction.
    
    Note: it might be expected that mrna sequences unextracted by txome_to_orfs()
    into a corresponding cds or aa file would lead to inconsistency issues. However,
    since only the cds file is used during GMAP alignment and subsequent BINge clustering,
    it is OK for a sequence to exist only in the mrna or even the aa. It is only a problem if a
    sequence occurs in the cds that does NOT occur in the mrna and aa as well. Because
    of this, our set checks in this function treat set membership accordingly.
    
    Parameters:
        mrna, cds, aa -- strings pointing to FASTA files which should contain identical
                         sequence identifiers
    '''
    # Obtain the identifiers of each file's sequences
    trioIDs = [set(), set(), set()]
    for i, fileToCheck in enumerate([mrna, cds, aa]):
        with read_gz_file(fileToCheck) as fileIn:
            for line in fileIn:
                if line.startswith(">"):
                    seqID = line[1:].rstrip("\r\n ")
                    trioIDs[i].add(seqID)
    
    # Ensure that all CDS identifiers occur in the AA and mRNA files
    inCdsNotAa = trioIDs[1].difference(trioIDs[2])
    inCdsNotMrna = trioIDs[1].difference(trioIDs[0])
    for inCdsSet, otherFile in zip([inCdsNotAa, inCdsNotMrna], [aa, mrna]):
        if len(inCdsSet) > 1:
            numDifferences, examples = format_examples(inCdsSet)
            
            # Raise the error with an informative message
            errorMsg = (f"There are {numDifferences} sequences within '{cds}' which do not occur within '{otherFile}'. " + 
                        "You should make sure the CDS and AA files provided through 'initialise' --ix contain the " + 
                        "same sequences (with different molecule type) represented through their having identical " +
                        f"sequence identifiers. Problem sequence identifiers include: {examples}"
            )
            raise ValueError(errorMsg)
