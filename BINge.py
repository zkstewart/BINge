#!/usr/bin/env python3
# BINge.py
# BIN Genes for Expression analyses

# This script/program aims to provide an alternative to Corset
# for situations where a reference genome is available. However,
# the reference genome might be for a different subspecies than
# the one you're working with. Hence, it's not good enough to
# just map against the reference genome. You should map against a
# de novo transcriptome, but leverage the genomic information
# to group transcripts into genes. That's what this does.

import os, argparse, sys, pickle, json
import concurrent.futures
from pathlib import Path

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from modules.cli import ParagraphHelpFormatter, run_main
from modules.gff3 import parse_gff3_gene_clusters
from modules.placement import PlacementProcess, get_placements
from modules.orthologs import get_placed_genomes, get_cluster_genomes, find_orthologous_clusters, \
    join_orthologous_clusters
from modules.overlaps import cluster_by_overlap
from modules.gmap_handling import auto_gmapping
from modules.minimap2 import auto_minimapping
from modules.clustering import cluster_unbinned_sequences, search_binned_sequences, \
    find_unbinned_chimeras, join_unbinned_clusters
from modules.parsing import BINge_Results, write_chimeras, parse_chimeras
from modules.validation import validate_args, validate_init_args, \
    validate_cluster_args, validate_view_args, validate_fasta, \
    check_for_duplicates, check_for_seqid_consistency, handle_symlink_change, touch_ok
from modules.fasta_handling import FastaCollection
from modules.setup import TargetGenome, AnnotatedGenome, Transcriptome, \
    inputs_to_json, json_to_inputs
from _version import __version__

RUN_PARAMS = ["unbinnedClusterer", "mmseqsEvalue", "mmseqsCoverage", "mmseqsMode", "mmseqsSensitivity", "mmseqsSteps"]

# Define functions
def setup_working_directory(targetGenomeFiles, annotatedGenomeFiles, txomeFiles, locations):
    '''
    Given a mix of FASTA and/or GFF3 files, this function will symlink FASTA files
    and generate FASTAs from the GFF3 files at the indicated working directory location.
    
    Parameters:
        targetGenomeFiles -- a list of strings pointing to genome FASTAs to align against;
                             may occur as individual FASTA files or as 'GFF3,genome' pairs.
        annotatedGenomeFiles -- a list of strings occurring as 'GFF3,genome' pairs.
        txomeFiles -- a list of strings pointing to transcriptome FASTAs as individual mRNA/CDS
                      files or as 'mRNA,CDS,protein' trios.
        
        locations -- a Locations object with attributes for directory locations.
    Returns:
        targetGenomes -- a list of TargetGenome objects
        annotatedGenomes -- a list of AnnotatedGenome objects; list may be empty
        transcriptomes -- a list of Transcriptome objects; list may be empty
    '''
    # Create subdirectories for files (if not already existing)
    os.makedirs(locations.sequencesDir, exist_ok=True)
    os.makedirs(locations.gff3Dir, exist_ok=True)
    os.makedirs(locations.txDir, exist_ok=True)
    os.makedirs(locations.genomesDir, exist_ok=True)
    os.makedirs(locations.mappingDir, exist_ok=True)
    
    # Link to the --ig GFF3,genome values
    annotatedGenomes = []
    for index, file in enumerate(annotatedGenomeFiles):
        gff3, fasta = [ os.path.abspath(f) for f in file.split(",") ]
        annotatedGenome = AnnotatedGenome(index+1, locations, fasta, gff3)
        annotatedGenomes.append(annotatedGenome)
    
    # Link to the --ix transcript FASTA files
    transcriptomes = []
    for index, file in enumerate(txomeFiles):
        files = [ os.path.abspath(f) for f in file.split(",") ]
        if len(files) == 1:
            txome = Transcriptome(index+1, locations, mrnaFasta=files[0], cdsFasta=None, protFasta=None)
        else:
            txome = Transcriptome(index+1, locations, mrnaFasta=files[0], cdsFasta=files[1], protFasta=files[2])
        transcriptomes.append(txome)
    
    # Link to the -i targetGenomeFiles values
    targetGenomes = []
    for index, file in enumerate(targetGenomeFiles):
        files = [ os.path.abspath(f) for f in file.split(",") ]
        if len(files) == 1:
            targetGenome = TargetGenome(index+1, locations, files[0], gff3=None)
        else:
            targetGenome = TargetGenome(index+1, locations, files[1], gff3=files[0])
        targetGenome.length_index()
        
        targetGenomes.append(targetGenome)
    
    return targetGenomes, annotatedGenomes, transcriptomes

def get_unbinned_sequence_ids(clusterDict, chimeras, transcriptRecords):
    '''
    Finds any sequences in transcriptRecords which have not been clustered yet.
    
    Parameters:
        clusterDict -- a dictionary where values are sets of sequence keys i.e., (prefix, seqID) tuples
        chimeras -- a set containing sequence keys which are not to be considered for clustering.
        transcriptRecords -- a FastaCollection for instant lookup of sequences
    Returns:
        unbinnedIDs -- a set containing sequence keys that were not binned by BINge's
                       main clustering process.
    '''
    binnedIDs = set().union(*clusterDict.values(), chimeras)
    return set( seqKey for seqKey in transcriptRecords if seqKey not in binnedIDs )

def print_summary(bingeResults, chimeras, genomes, isMicrobial):
    '''
    Prints an overview of clustering results.
    
    Parameters:
        bingeResults -- a BINge_Results object.
        chimeras -- a set of sequence keys i.e., (prefix, seqID) tuples for sequences that were
                    left out of clusters.
        genomes -- a list of TargetGenome and AnnotatedGenome objects.
        isMicrobial -- a boolean indicating whether the genomes are microbial or not.
    '''
    numSeqs = lambda clusters: sum( len(seqKeys) for seqKeys in clusters.values() )
    numShared = sum( len({ prefix for prefix, _ in seqKeys }) > 1 for _, seqKeys in bingeResults )
    
    # Find annotated genes which had all of their sequences left out
    clustered = { seqKey for _, seqKeys in bingeResults for seqKey in seqKeys }
    numMissing = 0
    for genome in genomes:
        if genome.gff3 != None and any( prefix == genome.prefix for prefix, _ in chimeras ):
            geneDict, _, _ = parse_gff3_gene_clusters(genome.gff3, isMicrobial)
            chimericGenes = { gene for seqID, gene in geneDict.items() if (genome.prefix, seqID) in chimeras }
            clusteredGenes = { gene for seqID, gene in geneDict.items() if (genome.prefix, seqID) in clustered }
            numMissing += len(chimericGenes.difference(clusteredGenes))
    
    print(f"# Number of binned clusters: {len(bingeResults.binned)}")
    print(f"# Number of sequences in binned clusters: {numSeqs(bingeResults.binned)}")
    print(f"# Number of unbinned clusters: {len(bingeResults.unbinned)}")
    print(f"# Number of sequences in unbinned clusters: {numSeqs(bingeResults.unbinned)}")
    print(f"# Number of clusters with sequences from several input files: {numShared}")
    print(f"# Number of chimeras left out of clusters: {len(chimeras)}")
    print(f"# Number of annotated genes left out since all their sequences are chimeras: {numMissing}")

## Main
def main():
    showLongArgs = '--help-long' in sys.argv
    if showLongArgs:
        sys.argv.append('--help') # hack to make BINge.py --help-long work
    
    def hide(description):
        return description if showLongArgs else argparse.SUPPRESS
    
    # Help messages
    initShort = """Quick notes for the use of BINge 'initialise':
    
    1) if providing GFF3 as input (--ig), only protein-coding mRNA features will be handled; input
    FASTA file(s) given to --ix are similarly expected to be nucleotide CDS or mRNA sequences.
    2) when providing GFF3 as input to -i or --ig, you must also specify the genome FASTA it's associated
    with; you can do that with the format 'file.gff3,file.fasta' and in that order.
    3) provide as many genome files as are relevant to your analysis alongside their
    annotations (if available and high quality) in the same style e.g., 
    'genome.gff3,genome.fasta'.
    """
    
    initLong = """BINge operates by aligning all input files (--ig, --ix) against all genomes (-i). In
    doing so, orthology will be implicitly inferred for sequences based on their best alignment
    position across the input genomes with overlapping sequences clustering together.
    
    Note 1: You should try to provide a genome file for each species you've used in the --ig/--ix
    arguments or, minimally, provide the most closely related genome for each one. This isn't
    strictly necessary but you should try to do this if possible.
    
    Note 2: If you provide a GFF3 in the --ig argument, you must indicate the genome FASTA it
    is associated with by linking the files together as a single string. For example you might
    provide inputs like '--ig annotation.gff3,reference.fasta'
    
    Note 3: If you provide transcriptome FASTAs in the --ix argument, you should provide them
    as individual mRNA/CDS sequences or as trios of mRNA/CDS/protein files with ',' separator.
    For example you might provide inputs like '--ix mRNA.fasta,CDS.fasta,protein.fasta'
    
    Note 4: Similarly, for genome FASTAs given in the -i argument, you should either provide the
    genome on its own, or alongside its annotation GFF3. For example here you might provide inputs
    like '-i genome1.fasta genome2.gff3,genome2.fasta'; by providing a GFF3 alongside the
    genome it will use the annotation to locate these genes, instead of aligning them to their own
    genome. If the annotation is of a reasonable standard this is expected to make BINge perform better.
    
    """
    
    clusterShort = """Quick notes for the use of BINge 'cluster':
    
    1) Unbinned sequences will be cascade clustered using MMseqs2 by default which is
    recommended; you can choose Linclust if desired.
    2) Many parameters are hidden in this short help format since their defaults are adequate;
    specify --help-long to see information for those options.
    """
    
    clusterLong = """BINge 'cluster' follows on from 'initialise' and performs the clustering
    analysis.
    
    Note 1: BINge requires you to install minimap2 (or GMAP) and MMseqs2.
    
    Note 2: Sequences which do not align against the genome are considered to be "unbinned".
    These will be clustered with MMseqs2 cascaded clustering by default, which is the recommended
    choice. You can use Linclust (also okay, trades some accuracy for some speed) if wanted.
    
    Note 3: After unbinned sequences have been clustered with each other, MMseqs2 is used to find
    if they belong to a binned cluster. The amount of similarity needed for this is learned from
    how well your sequences align to the genomes of other species. The --identity parameter of
    previous versions is no longer needed and will be ignored.
    
    Note 4: Sequences are clustered if they overlap each other in the genome(s) by more than half
    on average. The --clusterVoteThreshold parameter of previous versions is no longer needed and
    will be ignored. Sequences that contain more than one gene (chimeras) are not clustered, and
    are instead listed in their own file.
    
    Note 5: Clusters are joined if they were not placed on any of the same genomes, but their proteins
    are the best match of each other. This allows for the orthologs of distantly related species
    to be clustered. It is less reliable if many genes are missing from your annotations, since a
    gene might be joined to a relative of its ortholog if the ortholog itself is absent.
    
    Note 6: You're seeing the --help-long format of this message, which means you may want to
    configure the way clustering of unbinned sequences works. Behavioural parameters of several
    features can be tuned here, but the defaults are expected to work most of the time.
    tldr; change these only if you know what you're doing since they have been set to defaults
    which are likely to be optimal for most use cases.
    """
    
    viewDescription = """BINge 'view' allows you to see the metadata of an analysis directory.
    This includes details set during 'initialise' and, if available, the results of 'cluster'.
    """
    
    mainDescription = """%(prog)s pipelines the first steps of a BINge clustering analysis.
    Set up a working directory with 'initialise' and then run 'cluster' to perform the
    clustering analysis. Use 'view' to see the metadata of an analysis directory."""
    
    # Establish main parser
    p = argparse.ArgumentParser(formatter_class=ParagraphHelpFormatter)
    
    # Set arguments shared by subparsers
    p.add_argument("--help-long", dest="help-long",
                   action="help",
                   help="""Show all options, including those that are not
                   recommended to be changed""")
    p.add_argument("-d", dest="workingDirectory",
                   required=True,
                   help="Specify the location where the analysis is or will be performed")
    p.add_argument("-v", "--version",
                   action="version",
                   version="BINge.py {version}".format(version=__version__))
    
    # Establish subparsers
    subParentParser = argparse.ArgumentParser(description=mainDescription, formatter_class=ParagraphHelpFormatter)
    subParentParser.add_argument("-v", "--version",
                                 action="version",
                                 version="BINge.py {version}".format(version=__version__))
    
    subparsers = subParentParser.add_subparsers(dest="mode",
                                                required=True)
    
    iparser = subparsers.add_parser("initialise",
                                    aliases=["init"],
                                    parents=[p],
                                    add_help=False,
                                    formatter_class=ParagraphHelpFormatter,
                                    help="Initialise a working directory for the BINge pipeline",
                                    description=initLong if showLongArgs else initShort)
    iparser.set_defaults(func=imain)
    
    cparser = subparsers.add_parser("cluster",
                                    parents=[p],
                                    add_help=False,
                                    formatter_class=ParagraphHelpFormatter,
                                    help="Run BINge clustering analysis",
                                    description=clusterLong if showLongArgs else clusterShort)
    cparser.set_defaults(func=cmain)
    
    vparser = subparsers.add_parser("view",
                                    parents=[p],
                                    add_help=False,
                                    formatter_class=ParagraphHelpFormatter,
                                    help="View the metadata of an analysis directory",
                                    description=viewDescription)
    vparser.set_defaults(func=vmain)
    
    # Init-subparser arguments
    ## Required
    iparser.add_argument("-i", dest="targetGenomeFiles",
                         required=True,
                         nargs="+",
                         help="""Input one or more genome FASTA files to use as a clustering reference;
                         can be provided as an individual FASTA file and/or as a 'file.gff3,file.fasta' pair""")
    iparser.add_argument("--ig", dest="inputGff3Files",
                         required=False,
                         nargs="+",
                         help="""Optionally, input one or more gene model annotations as 'file.gff3,file.fasta'
                         pairs; extracted gene model sequences will be clustered but the genome FASTA file
                         will not be used as a clustering reference""",
                         default=[])
    iparser.add_argument("--ix", dest="inputTxomeFiles",
                         required=False,
                         nargs="+",
                         help="""Optionally, input one or more gene model / transcriptome sequences as
                         individual FASTA files (i.e., mRNA or CDS) and/or as trios of
                         'mrna.fasta,cds.fasta,protein.fasta'""",
                         default=[])
    ## Optional (shown)
    iparser.add_argument("--threads", dest="threads",
                         required=False,
                         type=int,
                         help="""Optionally, specify how many threads to run when multithreading
                         is available (default=1)""",
                         default=1)
    iparser.add_argument("--aligner", dest="aligner",
                         required=False,
                         choices=["minimap2", "gmap"],
                         help="""Optionally, specify which program to use for aligning sequences to
                         each genome; GMAP gives similar clustering results to minimap2, but is much
                         slower (default='minimap2', or 'gmap' if you specify --gmapDir or are resuming
                         an analysis that used it)""",
                         default=None) # set by validate_init_args()
    iparser.add_argument("--minimap2Dir", dest="minimap2Dir",
                         required=False,
                         help="""Optionally, if minimap2 is not discoverable in your PATH,
                         specify the directory containing the 'minimap2' executable""")
    iparser.add_argument("--gmapDir", dest="gmapDir",
                         required=False,
                         help="""Optionally, if using GMAP and it is not discoverable in your PATH, specify the
                         directory containing the 'gmap' and 'gmap_build' executables""")
    iparser.add_argument("--microbial", dest="isMicrobial",
                         required=False,
                         action="store_true",
                         help="""Optionally, specify this flag if you are inputting GFF3
                         files from bacteria, archaea, or any other organism in which the GFF3
                         does not contain mRNA and exon features; in this case, the GFF3 features
                         will occur with a parental 'gene' and child 'CDS' features with no
                         'mRNA' intermediary.""",
                         default=False)
    iparser.add_argument("--translation", dest="translationTable",
                         required=False,
                         type=int,
                         help="""Optionally, specify the NCBI translation table number of your organism(s)
                         if they have a codon table which is not The Standard Code applicable for almost
                         all eukaryotes (default=1)""",
                         default=1)
    
    # Cluster-subparser arguments
    ## Optional (shown)
    cparser.add_argument("--threads", dest="threads",
                         required=False,
                         type=int,
                         help="""Optionally, specify how many threads to run when multithreading
                         is available (default=1)""",
                         default=1)
    cparser.add_argument("--gmapDir", dest="gmapDir",
                         required=False,
                         help=argparse.SUPPRESS) # not used by 'cluster', but allowed so existing commands still work
    cparser.add_argument("--clusterer", dest="unbinnedClusterer",
                         required=False,
                         choices=["mmseqs-cascade", "mmseqs-linclust"],
                         help="""Optionally, specify which algorithm to use for clustering of unbinned
                         sequences (default='mmseqs-cascade')""",
                         default="mmseqs-cascade")
    cparser.add_argument("--mmseqsDir", dest="mmseqsDir",
                         required=False,
                         help="""Optionally, if 'mmseqs' is not
                         discoverable in your path, specify the directory containing the
                         mmseqs executable""")
    ## Optional (hidden)
    ### General
    cparser.add_argument("--clusterVoteThreshold", dest="clusterVoteThreshold",
                         required=False,
                         type=float,
                         help=argparse.SUPPRESS) # deprecated, but allowed so existing commands still work
    cparser.add_argument("--identity", dest="identity",
                         required=False,
                         type=float,
                         help=argparse.SUPPRESS) # deprecated, but allowed so existing commands still work
    cparser.add_argument("--debug", dest="debug",
                         required=False,
                         action="store_true",
                         help=hide("""Optionally, specify this flag if you want to generate detailed
                         logging information along the way to help with debugging."""),
                         default=False)
    ### MMseqs2
    cparser.add_argument("--mmseqsEvalue", dest="mmseqsEvalue",
                         required=False,
                         type=float,
                         help=hide("MMSEQS: Specify the evalue threshold for clustering (default=1e-3)"),
                         default=1e-3)
    cparser.add_argument("--mmseqsCov", dest="mmseqsCoverage",
                         required=False,
                         type=float,
                         help=hide("MMSEQS: Specify the coverage ratio for clustering (default=0.4)"),
                         default=0.4)
    cparser.add_argument("--mmseqsMode", dest="mmseqsMode",
                         required=False,
                         choices=["set-cover", "connected-component", "greedy"],
                         help=hide("MMSEQS: Specify the clustering mode (default='connected-component')"),
                         default="connected-component")
    cparser.add_argument("--mmseqsSens", dest="mmseqsSensitivity",
                         required=False,
                         choices=["4","5","5.7","6","7","7.5"],
                         help=hide("MMSEQS-CASCADE: Specify the sensitivity value (default=5.7)"),
                         default="5.7")
    cparser.add_argument("--mmseqsSteps", dest="mmseqsSteps",
                         required=False,
                         type=int,
                         help=hide("""MMSEQS-CASCADE: Specify the number of cascaded clustering steps 
                         (default=3)"""),
                         default=3)
    # View-subparser arguments
    
    args = subParentParser.parse_args()
    validate_args(args) # updates args.workingDirectory
    
    # Split into mode-specific functions
    if args.mode in ["initialise", "init"]:
        print("## BINge.py - Initialisation ##")
        locations = validate_init_args(args)
        imain(args, locations)
    elif args.mode == "cluster":
        print("## BINge.py - Clustering ##")
        locations = validate_cluster_args(args)
        cmain(args, locations)
    elif args.mode == "view":
        print("## BINge.py - Viewing ##")
        locations = validate_view_args(args)
        vmain(args, locations)
    
    # Print completion flag if we reach this point
    print("Program completed successfully!")

def imain(args, locations):
    # Setup sequence working directory for analysis
    targetGenomes, annotatedGenomes, transcriptomes = setup_working_directory(
        args.targetGenomeFiles, args.inputGff3Files,
        args.inputTxomeFiles, locations)
    
    # Process all input types prior to alignment
    futures = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.threads) as executor:
        # Handle -i files
        for targetGenome in targetGenomes:
            futures.append(
                executor.submit(targetGenome.extract_sequences, args.isMicrobial, args.translationTable)
            )
            if args.aligner == "gmap":
                futures.append(
                    executor.submit(targetGenome.gmap_index, args.gmapDir)
                )
        # Handle --ig files
        for annotatedGenome in annotatedGenomes:
            futures.append(
                executor.submit(annotatedGenome.extract_sequences, args.isMicrobial, args.translationTable)
            )
        # Handle --ix files
        for transcriptome in transcriptomes:
            futures.append(
                executor.submit(transcriptome.extract_sequences, args.translationTable)
            )
    
    # Gather the modified argument objects
    '''
    ProcessPoolExecutor creates copies of the object in the spawned process, which means that changes
    to the .cds property within the asynchronous code do not get relayed back to the original object.
    Hence, the .extract_sequences() method returns 'self' with modifications applied. We can retrieve
    the modified object through the .result() of the process, and refer to .thisType to organise it
    into its respective list.
    '''
    targetGenomes, annotatedGenomes, transcriptomes = [], [], []
    for f in futures:
        futureResult = f.result() # raises Exceptions if any occurred
        if futureResult == None: # this is the GMAP index future
            pass
        elif futureResult.thisType == "target":
            targetGenomes.append(futureResult)
        elif futureResult.thisType == "annotated":
            annotatedGenomes.append(futureResult)
        else:
            transcriptomes.append(futureResult)
    
    # Validate that sequence duplication does not exist within each file
    check_for_duplicates(locations.get_sequenceFiles(
        targetGenomes, annotatedGenomes,transcriptomes, "aa") # AA files are smaller than CDS or mRNA with identical IDs
    )
    
    # Check that sequence IDs for --ix trios are consistent
    for transcriptome in transcriptomes:
        if not transcriptome.wasExtracted:
            check_for_seqid_consistency(transcriptome.mrna, transcriptome.cds, transcriptome.aa)
    
    # Align sequences to each genome
    if args.aligner == "minimap2":
        auto_minimapping(targetGenomes, annotatedGenomes, transcriptomes,
                         locations.mappingDir, args.minimap2Dir, args.threads)
    else:
        auto_gmapping(targetGenomes, annotatedGenomes, transcriptomes,
                      locations.mappingDir, args.gmapDir, args.threads)
    
    # Store the argument objects for use during clustering
    inputs_to_json(locations, targetGenomes, annotatedGenomes, transcriptomes, args.isMicrobial)
    
    print("Initialisation complete!")

def cmain(args, locations):
    # Exit if clustering has already been done
    clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
    chimeraFile = os.path.join(locations.analysisDir, locations.chimeraFile)
    if os.path.exists(clusterFile) and os.path.exists(clusterFile + ".ok"):
        raise FileExistsError(f"A BINge output file already exists at '{clusterFile}'; this program will not " +
                              f"overwrite existing results. Move or delete '{locations.analysisDir}' if you want to " +
                              "cluster again.")
    os.makedirs(locations.analysisDir, exist_ok=True)
    
    # Load the argument objects to identify our input files
    targetGenomes, annotatedGenomes, transcriptomes, isMicrobial = json_to_inputs(locations)
    args.sequenceFiles = locations.get_sequenceFiles(targetGenomes, annotatedGenomes, transcriptomes, "cds")
    
    # Store the parameters used in this run
    with open(os.path.join(locations.analysisDir, locations.parametersFile), "w") as paramOut:
        json.dump({ param: args.__dict__[param] for param in RUN_PARAMS }, paramOut)
    
    # Figure out what our pickle file is called
    pickleFile = os.path.join(locations.analysisDir, locations.pickleFile)
    
    # Either load a pickle generated by previous BINge run ...
    if os.path.isfile(pickleFile):
        with open(pickleFile, "rb") as pickleIn:
            clusterDict, chimeras, joinCutoff, placedGenomes = pickle.load(pickleIn)
        if args.debug:
            print("# An existing pickle file will be loaded to resume program operation.")
    
    # ... error out if it's a directory or something weird ...
    elif os.path.exists(pickleFile):
        raise FileExistsError(f"'{pickleFile}' already exists, but is not a file; " +
                              "move/delete/fix this to allow BINge to continue.")
    
    # ... or begin pre-external clustering BINge
    else:
        # Locate GMAP or minimap2 alignments
        gmapFiles = [
            os.path.join(locations.mappingDir, f)
            for f in sorted(os.listdir(locations.mappingDir))
            if f.endswith(".gff3")
        ]
        
        # Ensure that each alignment has a corresponding .ok file
        for gmapFile in gmapFiles:
            if not os.path.exists(gmapFile + ".ok"):
                raise FileNotFoundError(f"The alignment file '{gmapFile}' lacks a .ok flag; rerun initialise " + 
                                        "before attempting to cluster!")
        
        # Find where sequences belong in each genome
        placementsList, identitiesPerFile = get_placements(targetGenomes, gmapFiles, locations.genomesDir,
                                                           isMicrobial, args.threads)
        joinCutoff = PlacementProcess.get_join_cutoff(identitiesPerFile)
        placedGenomes = get_placed_genomes(placementsList)
        if args.debug:
            for targetGenome, placements in zip(targetGenomes, placementsList):
                print(f"# '{targetGenome.prefix}' contains {len(placements)} sequence placements")
        
        # Cluster sequences that overlap each other within and across genomes
        clusterDict, chimeras = cluster_by_overlap(placementsList)
        if args.debug:
            print(f"# Clustered sequences by overlap into {len(clusterDict)} clusters")
            print(f"# Found {len(chimeras)} chimeras")
        
        # Write pickle file for potential resuming of program
        with open(pickleFile, "wb") as pickleOut:
            pickle.dump([clusterDict, chimeras, joinCutoff, placedGenomes], pickleOut)
    
    # Find sequences that weren't binned
    transcriptRecords = FastaCollection(args.sequenceFiles)
    unbinnedIDs = get_unbinned_sequence_ids(clusterDict, chimeras, transcriptRecords)
    if args.debug:
        print(f"# There are {len(unbinnedIDs)} unbinned sequences for external clustering")
    
    # Compare unbinned sequences to those which were binned, and leave out any chimeras
    matches = search_binned_sequences(unbinnedIDs, clusterDict, transcriptRecords, args.mmseqsDir,
                                      args.threads, locations.tmpDir, locations.analysisDir)
    unbinnedChimeras = find_unbinned_chimeras(matches, joinCutoff)
    unbinnedIDs = unbinnedIDs.difference(unbinnedChimeras)
    chimeras = chimeras.union(unbinnedChimeras)
    
    # Cluster unbinned sequences with each other
    if len(unbinnedIDs) == 1:
        unbinnedClusterDict = { 0: list(unbinnedIDs) }
    elif len(unbinnedIDs) > 0:
        unbinnedClusterDict = cluster_unbinned_sequences(unbinnedIDs, transcriptRecords,
                                                         args, locations.tmpDir, locations.analysisDir)
    else:
        unbinnedClusterDict = {} # blank to signal an absence of results
    
    # Join unbinned clusters with the binned cluster they belong to (if any)
    if len(unbinnedIDs) > 0:
        numJoined = 0
        for unbinnedNum, binnedNum in join_unbinned_clusters(unbinnedClusterDict, matches, joinCutoff).items():
            seqKeys = unbinnedClusterDict.pop(unbinnedNum)
            clusterDict[binnedNum].update(seqKeys)
            numJoined += len(seqKeys)
        print(f"# {numJoined} of {len(unbinnedIDs)} unbinned sequences joined a binned cluster " +
              f"(using a minimum identity of {joinCutoff:.1f}% as learned from your data)")
    
    # Combine these results, with binned clusters having the lowest numbers
    "Sort unbinned clusters since MMseqs2 doesn't always produce its results in the same order"
    clusters = list(clusterDict.values())
    numBinned = len(clusters)
    clusters.extend(map(set, sorted( sorted(seqKeys) for seqKeys in unbinnedClusterDict.values() )))
    clusters = dict(enumerate(clusters))
    
    # Join clusters that contain orthologs which couldn't be placed on the same genome
    proteinRecords = FastaCollection(locations.get_sequenceFiles(targetGenomes, annotatedGenomes, transcriptomes, "aa"))
    clusterGenomes = get_cluster_genomes(clusters, placedGenomes)
    orthologs = find_orthologous_clusters(clusters, clusterGenomes, proteinRecords, args.mmseqsDir, args.threads,
                                          locations.tmpDir, locations.analysisDir)
    joinedClusters = join_orthologous_clusters(clusterGenomes, orthologs)
    for removeNum, keepNum in joinedClusters.items():
        clusters[keepNum].update(clusters.pop(removeNum))
    print(f"# {len(joinedClusters)} clusters were joined to another which contains their orthologs")
    
    # Store results in a BINge_Results object
    bingeResults = BINge_Results()
    bingeResults.binned = dict(enumerate( clusters[x] for x in sorted(clusters) if x < numBinned ))
    bingeResults.unbinned = bingeResults.update_unbinned_ids(
        dict(enumerate( clusters[x] for x in sorted(clusters) if x >= numBinned )))
    
    # Write output of clustering to file
    write_chimeras(chimeraFile, chimeras)
    bingeResults.write(clusterFile, clusterTypes="all")
    touch_ok(clusterFile)
    
    # Summarise results
    print(f"\n## Clustering results: '{clusterFile}'")
    print_summary(bingeResults, chimeras, [*targetGenomes, *annotatedGenomes], isMicrobial)
    print(f"# Chimeras are listed in '{chimeraFile}'\n")
    
    print("Clustering complete!")

def vmain(args, locations):
    # Load the parameters used in the analysis
    print(f"# Parameters used for clustering in '{locations.workingDirectory}':")
    parametersFile = os.path.join(locations.analysisDir, locations.parametersFile)
    if os.path.isfile(parametersFile):
        with open(parametersFile, "r") as paramsIn:
            for key, value in json.load(paramsIn).items():
                print(f"{key}: {value}")
    else:
        print("not run yet")
    print()
    
    aligner = locations.aligner
    print(f"# Alignment program: {'not run yet' if aligner is None else aligner}")
    print()
    
    # Derive the files used in the analysis
    targetGenomes, annotatedGenomes, transcriptomes, isMicrobial = json_to_inputs(locations)
    
    print("## File inputs:")
    print("# -i reference targets:")
    genomeLinks = [ x.fasta for x in targetGenomes ]
    annotLinks = [ x.gff3 for x in targetGenomes ]
    
    genomeOrigins = [ str(Path(x).resolve()) for x in genomeLinks ]
    annotOrigins = [ str(Path(x).resolve()) if x is not None else None for x in annotLinks ]
    for gLink, gOrigin, aLink, aOrigin in zip(genomeLinks, genomeOrigins, annotLinks, annotOrigins):
        print(f"{gLink} -> {gOrigin}")
        if aOrigin is not None:
            print(f"    pre-seeded by: {aLink} -> {aOrigin}")
    
    print()
    
    print("# --ig annotated gene models:")
    gff3Links = [ x.gff3 for x in annotatedGenomes ]
    fastaLinks = [ x.fasta for x in annotatedGenomes ]
    
    gff3Origins = [ str(Path(x).resolve()) for x in gff3Links ]
    fastaOrigins = [ str(Path(x).resolve()) for x in fastaLinks ]
    if len(gff3Links) == 0:
        print("None")
    else:
        for gLink, gOrigin, fLink, fOrigin in zip(gff3Links, gff3Origins, fastaLinks, fastaOrigins):
            print(f"{gLink} -> {gOrigin}")
            print(f"    associated FASTA: {fLink} -> {fOrigin}")
    print()
    
    print("# --ix transcript FASTAs:")
    mrnaLinks = [ x.mrna for x in transcriptomes ]
    cdsLinks = [ x.cds for x in transcriptomes ]
    aaLinks = [ x.aa for x in transcriptomes ]
    
    mrnaOrigins = [ str(Path(x).resolve()) for x in mrnaLinks ]
    cdsOrigins = [ str(Path(x).resolve()) for x in cdsLinks ]
    aaOrigins = [ str(Path(x).resolve()) for x in aaLinks ]
    
    if len(mrnaLinks) == 0:
        print("None")
    else:
        ongoingCount = 0
        for mrnaLink, mrnaOrigin, cdsLink, cdsOrigin, aaLink, aaOrigin in \
        zip(mrnaLinks, mrnaOrigins, cdsLinks, cdsOrigins, aaLinks, aaOrigins):
            print(f"mRNA: {mrnaLink} -> {mrnaOrigin}")
            
            if cdsLink == cdsOrigin:
                print(f"CDS (predicted): {cdsLink}")
            else:
                print(f"CDS: {cdsLink} -> {cdsOrigin}")
            
            if aaLink == aaOrigin:
                print(f"AA (predicted): {aaLink}")
            else:
                print(f"AA: {aaLink} -> {aaOrigin}")
            
            ongoingCount += 1
            if ongoingCount < len(mrnaLinks):
                print()
    print()
    
    # Parse the clustering results (if available)
    print("## Clustering results:")
    print("# Raw clustering output:")
    clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
    if os.path.exists(clusterFile):
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        print(f"# Raw cluster file: {clusterFile}")
        chimeraFile = os.path.join(locations.analysisDir, locations.chimeraFile)
        print_summary(bingeResults, parse_chimeras(chimeraFile), [*targetGenomes, *annotatedGenomes], isMicrobial)
    else:
        print("No raw clustering result available")
    print()
    
    print("# Filtered clustering output:")
    filterClusterFile = os.path.join(locations.filterDir, locations.filteredClusterFile)
    if os.path.exists(filterClusterFile):
        bingeResults = BINge_Results()
        bingeResults.parse(filterClusterFile)
        
        seqsBinned = sum([len(seqIDs) for seqIDs in bingeResults.binned.values()])
        seqsUnbinned = sum([len(seqIDs) for seqIDs in bingeResults.unbinned.values()])
        
        print(f"# Filtered cluster file: {filterClusterFile}")
        print(f"# Number of binned clusters: {len(bingeResults.binned)}")
        print(f"# Number of sequences in binned clusters: {seqsBinned}")
        print(f"# Number of unbinned clusters: {len(bingeResults.unbinned)}")
        print(f"# Number of sequences in unbinned clusters: {seqsUnbinned}")
    else:
        print("No filtered clustering result available")
    
    print("Viewing complete!")

if __name__ == "__main__":
    run_main(main)
