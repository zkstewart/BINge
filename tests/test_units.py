#!/usr/bin/env python3

import os, sys, argparse, contextlib, gzip, io, pickle, random, shutil, subprocess, unittest
from pathlib import Path
from itertools import combinations
from types import SimpleNamespace
from unittest.mock import patch

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from modules.gff3 import GmapGFF3, GFF3Graph, DuplicateFeatureError
from modules.gff3tofasta import gff3_to_fasta
from modules.external import run_program, ExternalProgramError
from modules.fasta_handling import txome_to_orfs, FastaCollection
from modules.identifiers import key_to_str, str_to_key
from modules.placement import PlacementProcess, GenomePlacements, get_placements
from modules.overlaps import cluster_by_overlap
from modules.orthologs import get_placed_genomes, get_cluster_genomes, find_orthologous_clusters, \
    join_orthologous_clusters
from modules.clustering import search_binned_sequences, find_unbinned_chimeras, join_unbinned_clusters
from modules.gmap_handling import GMAP
from modules.gff3fasta import FASTA
from modules.minimap2 import Minimap2, warn_if_memory_limited
from modules.parsing import BINge_Results, load_sequence_length_index, write_chimeras, parse_chimeras
from modules.setup import TargetGenome, AnnotatedGenome, Transcriptome, \
    inputs_to_json, json_to_inputs
from modules.locations import Locations
from modules.validation import validate_fasta, validate_gff3, \
    check_for_duplicates, check_for_seqid_consistency, raise_if_outdated, \
    _locate_raw_or_filtered_results, _set_aligner, _warn_if_salmon_outdated
from BINge import print_summary
from BINge_post import concatenate_sequences, determine_if_1x_filter, determine_if_expressed
from modules.cli import ParagraphHelpFormatter, is_expected_error
from utilities.evaluate_clustering import parse_binge_clusters, parse_gff3_gene_clusters, score_clusters
from utilities.evaluate_read_separability import find_shared_reads, group_genes, hash_reads
from tests.evaluate_vertebrates_clustering import parse_orthologs

# Specify data locations
baseDir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
dataDir = os.path.join(baseDir, "tests", "data")
workDir = os.path.join(dataDir, "tmp")

PYTHON_EXE = "python" # leave as 'python' for release, but internal test development may need to change this

###

# Define utility functions to enable testing
def run_subprocess(command):
    '''
    Parameters:
        command -- a list of strings representing the command to run
    '''
    process = subprocess.Popen(" ".join(command), shell = True,
                               stdout = subprocess.PIPE,
                               stderr = subprocess.PIPE)
    stdout, stderr = process.communicate()
    return process.returncode, stdout.decode("utf-8").rstrip("\r\n "), stderr.decode("utf-8").rstrip("\r\n ")

def cleanup_working_directory():
    # Clean any existing workdir and setup a fresh dir
    if os.path.exists(workDir):
        shutil.rmtree(workDir)
    if not os.path.exists(workDir):
        os.makedirs(workDir)

def make_working_directory(locations):
    os.makedirs(locations.sequencesDir, exist_ok=True)
    os.makedirs(locations.gff3Dir, exist_ok=True)
    os.makedirs(locations.txDir, exist_ok=True)
    os.makedirs(locations.genomesDir, exist_ok=True)
    os.makedirs(locations.mappingDir, exist_ok=True)
    os.makedirs(locations.analysisDir, exist_ok=True)

def obtain_input_args1():
    i_gff1 = os.path.join(dataDir, "genome1.gff3")
    i_fasta1 = os.path.join(dataDir, "genome1.fasta")
    
    i_gff2 = os.path.join(dataDir, "genome2.gff3")
    i_fasta2 = os.path.join(dataDir, "genome2.fasta")
    
    ig_gff1 = os.path.join(dataDir, "genome1.gff3")
    ig_fasta1 = os.path.join(dataDir, "genome1.fasta")
    
    ig_gff2 = os.path.join(dataDir, "genome2.gff3")
    ig_fasta2 = os.path.join(dataDir, "genome2.fasta")
    
    ix_mrna = os.path.join(dataDir, "genome3.ttable1.mrna")
    ix_cds = os.path.join(dataDir, "genome3.ttable1.cds")
    ix_aa = os.path.join(dataDir, "genome3.ttable1.aa")
    
    return i_gff1, i_fasta1, i_gff2, i_fasta2, ig_gff1, ig_fasta1, ig_gff2, ig_fasta2, ix_mrna, ix_cds, ix_aa

def obtain_input_args2():
    'Alternate input arguments which allow (e.g.) --ix args to be extracted without errors'
    gff4 = os.path.join(dataDir, "genome4.gff3")
    fasta4 = os.path.join(dataDir, "genome4.fasta")
    
    gff5 = os.path.join(dataDir, "genome5.gff3")
    fasta5 = os.path.join(dataDir, "genome5.fasta")
    
    mrna6 = os.path.join(dataDir, "genome6.ttable1.mrna")
    cds6 = os.path.join(dataDir, "genome6.ttable1.cds")
    aa6 = os.path.join(dataDir, "genome6.ttable1.aa")
    
    return gff4, fasta4, gff5, fasta5, mrna6, cds6, aa6

def setup_working_directory(targetHasGFF3=True, txomeIsPreExtracted=True, translationTable=1):
    '''
    Replicates the behaviour of the BINge.py's equivalently named function, but
    tailored to this testing suite.
    '''
    cleanup_working_directory()
    
    # Establish locations variable and its downstream folders
    locations = Locations(workDir)
    make_working_directory(locations)
    
    # Establish variables
    i_gff1, i_fasta1, i_gff2, i_fasta2, ig_gff1, ig_fasta1, ig_gff2, ig_fasta2, ix_mrna, ix_cds, ix_aa = \
        obtain_input_args1()
    
    targetGenomes = [
        TargetGenome("1", locations, i_fasta1,
                     gff3=i_gff1 if targetHasGFF3 else None),
        TargetGenome(2, locations, i_fasta2,
                     gff3=i_gff2 if targetHasGFF3 else None)
    ]
    annotatedGenomes = [
        AnnotatedGenome(1, locations, ig_fasta1, ig_gff1),
        AnnotatedGenome("2", locations, ig_fasta2, ig_gff2)
    ]
    transcriptomes = [
        Transcriptome("1", locations, mrnaFasta=ix_mrna,
                                      cdsFasta=ix_cds if txomeIsPreExtracted else None,
                                      protFasta=ix_aa if txomeIsPreExtracted else None)
    ]
    
    # Extract sequences
    for targetGenome in targetGenomes:
        targetGenome.extract_sequences(False, translationTable) # isMicrobial==False
    for annotatedGenome in annotatedGenomes:
        annotatedGenome.extract_sequences(False, translationTable) # isMicrobial==False
    transcriptomes[0].extract_sequences(1) # translationTable==1; need to extract to set .ok flags
    
    return targetGenomes, annotatedGenomes, transcriptomes, locations

###

# Define long unit tests
## Comment these out if undergoing development
class TestGmap(unittest.TestCase):
    def test_gmap(self):
        '''
        Test both TargetGenome index and mapping to prevent longer test times
        '''
        # Arrange #1
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        gmap = shutil.which("gmap")
        gmap_build = shutil.which("gmap_build")
        if gmap == None or gmap_build == None:
            return # do not test if gmap is not in the PATH variable
        gmapDir = os.path.dirname(gmap)
        
        # Act #1
        targetGenome = targetGenomes[0] # just the first one
        targetGenome.gmap_index(gmapDir)
        
        # Assert #1
        self.assertTrue(os.path.isdir(targetGenome.gmap_db), "gmap_build seems to have failed")
        self.assertTrue(os.path.isfile(targetGenome.gmap_db + ".ok"), "gmap_build seems to have failed")
        
        # Arrange #2
        queryFile = os.path.join(dataDir, "genome3.ttable1.mrna")
        outputFileName = os.path.join(locations.mappingDir, "test1.gmap.gff3")
        
        # Act #2
        gmapper = GMAP(queryFile, targetGenome.gmap_db, gmapDir, 1) # threads == 1
        gmapper.gmap(outputFileName)
        
        # Assert #2
        self.assertTrue(os.path.isfile(outputFileName), f"gmap seems to have failed to align '{queryFile}' to '{targetGenome.gmap_db}'")

class TestMain(unittest.TestCase):
    '''
    The tests under this class are intended to run BINge through full system exercises
    rather than as discrete units.
    '''
    def test_with_ipair_noig_noix(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        i_gff1, i_fasta1, _, _, _, _, _, _, _, _, _ = \
            obtain_input_args1()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap")
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{i_gff1},{i_fasta1}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        
        # Cluster
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Cluster assert
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
    
    def test_minimap2(self):
        'BINge should default to minimap2 without needing GMAP, and prevent different aligners being mixed'
        if shutil.which("minimap2") == None:
            self.skipTest("minimap2 is not in the PATH variable")
        
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        i_gff1, i_fasta1, _, _, _, _, _, _, _, _, _ = obtain_input_args1()
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "-d", workDir, "-i", f"{i_gff1},{i_fasta1}"
        ]
        
        # Init act & assert
        returncode, stdout, stderr = run_subprocess(cmd)
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_minimap2.gff3.ok")))
        self.assertFalse(os.path.exists(os.path.join(locations.genomesDir, "genome1.gmap")), "GMAP should not be used")
        self.assertEqual(locations.aligner, "minimap2")
        
        # Cluster act & assert
        returncode, stdout, stderr = run_subprocess([PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster", "-d", workDir])
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"), f"Expected '{clusterFile}' to have an .ok file")
        
        # Changing aligner act & assert
        returncode, stdout, stderr = run_subprocess(cmd + ["--aligner", "gmap"])
        self.assertIn("already contains minimap2 alignments", stderr)
    
    def test_with_ipair_ig_noix(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        i_gff1, i_fasta1, _, _, ig_gff1, ig_fasta1, ig_gff2, ig_fasta2, _, _, _ = \
            obtain_input_args1()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap")
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{i_gff1},{i_fasta1}",
            "--ig", f"{ig_gff2},{ig_fasta2}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "annotations1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'annotations1' to 'genome1' to have a .ok file")
        
        # Cluster
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Cluster assert
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
    
    def test_with_ipair_ig_ix_extract(self):
        '''This test can't be implemented since we end up trying to use MMseqs2 to cluster
        two unbinned sequences (couldn't map because low complexity) which are shorter
        than 14 bp in length which triggers a MMseqs2 error which cannot be handled
        by BINge'''
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        gff4, fasta4, gff5, fasta5, mrna6, _, _ = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{gff4},{fasta4}",
            "--ig", f"{gff5},{fasta5}",
            "--ix", mrna6,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_ipair_ig_ix_symlink(self):
        '''Same scenario as test_with_ipair_ig_ix_extract()'''
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        gff4, fasta4, gff5, fasta5, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{gff4},{fasta4}",
            "--ig", f"{gff5},{fasta5}",
            "--ix", f"{mrna6},{cds6},{aa6}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_ipair_noig_ix_extract_1(self):
        '''
        This test was originally intended to check normal behaviour, but now with the empty file error
        checking in, it can remain useful as a full system test that it gets triggered during init as
        expected.
        '''
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        i_gff1, i_fasta1, _, _, _, _, _, _, ix_mrna, _, _ = \
            obtain_input_args1()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap")
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{i_gff1},{i_fasta1}",
            "--ix", ix_mrna, # ix_mrna can't be extracted as the ORF is too short and has no ATG start codon
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        self.assertTrue("is the file empty or does it not contain any valid open reading frames?" in stderr,
                        f"Should have been unable to extract an ORF from '{ix_mrna}'")
    
    def test_with_ipair_noig_ix_extract_2(self):
        '''
        This test is to perform the original purpose of test_with_ipair_noig_ix_extract_1()
        i.e., testing of --ix when it should extract a gene sequence.
        '''        
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        gff4, fasta4, gff5, fasta5, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{gff4},{fasta4}",
            "--ix", mrna6,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome4' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_ipair_noig_ix_symlink(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        gff4, fasta4, gff5, fasta5, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{gff4},{fasta4}",
            "--ix", f"{mrna6},{cds6},{aa6}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "genome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP GFF3 for 'genome1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_isingle_ig_noix(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        _, i_fasta1, _, _, ig_gff1, ig_fasta1, ig_gff2, ig_fasta2, _, _, _ = \
            obtain_input_args1()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap")
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", i_fasta1,
            "--ig", f"{ig_gff2},{ig_fasta2}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "annotations1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'annotations1' to 'genome1' to have a .ok file")
        
        # Cluster
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Cluster assert
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
    
    def test_with_isingle_ig_ix_extract(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        _, fasta4, gff5, fasta5, mrna6, _, _ = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", fasta4,
            "--ig", f"{gff5},{fasta5}",
            "--ix", mrna6,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "annotations1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'annotations1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_isingle_ig_ix_symlink(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        _, fasta4, gff5, fasta5, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", fasta4,
            "--ig", f"{gff5},{fasta5}",
            "--ix", f"{mrna6},{cds6},{aa6}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "annotations1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'annotations1' to 'genome1' to have a .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_isingle_noig_ix_extract(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        _, fasta4, _, _, mrna6, _, _ = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", fasta4,
            "--ix", mrna6,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_with_isingle_noig_ix_symlink(self):
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        
        _, fasta4, _, _, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", fasta4,
            "--ix", f"{mrna6},{cds6},{aa6}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(fasta1_gmap_db + ".ok"),
                        f"Expected GMAP dir for 'genome1' to have an .ok file")
        self.assertTrue(os.path.isfile(os.path.join(locations.mappingDir, "transcriptome1_to_genome1_gmap.gff3.ok")),
                        f"Expected GMAP mapping for 'transcriptome1' to 'genome1' to have a .ok file")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        bingeResults = BINge_Results()
        bingeResults.parse(clusterFile)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(clusterFile + ".ok"),
                        f"Expected '{clusterFile}' to have an .ok file")
        self.assertTrue(len(bingeResults.unbinned) == 0, "All sequences should have been binned")
        self.assertTrue(len(bingeResults.binned) == 1, "All sequences should have been binned into one cluster")
    
    def test_full_1(self):
        'Full system test of all BINge and BINge_post modules'
        # Init arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        
        gff4, fasta4, gff5, fasta5, mrna6, cds6, aa6 = obtain_input_args2()
        fasta1_gmap_db = os.path.join(locations.genomesDir, "genome1.gmap") # note: it's still called genome1
        threads = 1
        
        # Init act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "initialise",
            "--aligner", "gmap", # test sequences are too short for minimap2
            "-d", workDir,
            "-i", f"{gff4},{fasta4}",
            "--ix", f"{mrna6},{cds6},{aa6}",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Init assert
        self.assertTrue(stderr == "", f"'init' has stderr output: {stderr}")
        
        # Cluster act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "cluster",
            "-d", workDir,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Cluster assert
        self.assertTrue(stderr == "", f"'cluster' has stderr output: {stderr}")
        
        for fileName in [locations.clusterFile, locations.clusterFile + ".ok", locations.chimeraFile, locations.parametersFile]:
            self.assertTrue(os.path.isfile(os.path.join(locations.analysisDir, fileName)), f"Expected '{fileName}' to exist")
        
        # View act & assert
        returncode, stdout, stderr = run_subprocess([PYTHON_EXE, os.path.join(baseDir, "BINge.py"), "view", "-d", workDir])
        self.assertTrue(stderr == "", f"'view' has stderr output: {stderr}")
        self.assertIn("# Number of chimeras left out of clusters: 0", stdout)
        
        # Cluster again act & assert
        returncode, stdout, stderr = run_subprocess(cmd)
        self.assertIn("will not overwrite existing results", stderr)
        
        shutil.rmtree(locations.analysisDir)
        returncode, stdout, stderr = run_subprocess(cmd + ["--clusterVoteThreshold", "0.5", "--identity", "0.9"])
        self.assertTrue(stderr == "", f"repeated 'cluster' has stderr output: {stderr}")
        for parameter in ["clusterVoteThreshold", "identity"]: # from previous versions
            self.assertIn(f"WARNING: --{parameter} is deprecated", stdout)
        
        # BLAST arrange
        queryFile = os.path.join(dataDir, "example_uniref90.fasta")
        blastFile = os.path.join(locations.blastDir, locations.blastFile)
        
        # BLAST act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "blast",
            "-d", workDir,
            "-t", queryFile,
            "-s", "protein",
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # BLAST assert
        self.assertTrue(stderr == "", f"'blast' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(blastFile + ".ok"),
                        f"Expected '{blastFile}' to have an .ok file")
        
        # Salmon arrange
        readSuffix = "P.fastq"
        salmonResultFile = os.path.join(locations.salmonDir, "genome4_rnaseq")
        quantFile = os.path.join(salmonResultFile, "quant.sf")
        
        # Salmon act
        ## Test reads must have at least 10 sequences or --minAssignedFrags error occurs
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "salmon",
            "-d", workDir,
            "-r", dataDir,
            "-s", readSuffix,
            "--threads", str(threads)
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Salmon assert
        self.assertTrue(stderr == "", f"'salmon' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(salmonResultFile + ".ok"),
                        f"Expected '{salmonResultFile}' to have an .ok file")
        
        with open(quantFile, "r") as fileIn:
            quantContents = fileIn.read()
        numReads = float(quantContents.rstrip().split("\t")[-1])
        
        self.assertTrue(numReads == 10.0, f"quant.sf should have 10.0 reads, not {numReads}")
        
        # Filter arrange
        filterFile = os.path.join(locations.filterDir, locations.filteredClusterFile)
        
        # Filter act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "filter",
            "-d", workDir,
            "--useGFF3", "--useBLAST", "--useSalmon",
            "--readLength", "100"
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Filter assert
        self.assertTrue(stderr == "", f"'filter' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(filterFile + ".ok"),
                        f"Expected '{filterFile}' to have an .ok file")
        
        # Representatives arrange
        repMRNAFile = os.path.join(locations.representativesDir, locations.representativeMRNA)
        repCDSFile = os.path.join(locations.representativesDir, locations.representativeCDS)
        repAAFile = os.path.join(locations.representativesDir, locations.representativeAA)
        
        # Representatives act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "representatives",
            "-d", workDir,
            "--useGFF3", "--useBLAST", "--useSalmon"
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Representatives assert
        self.assertTrue(stderr == "", f"'representatives' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(repMRNAFile + ".ok"),
                        f"Expected '{repMRNAFile}' to have an .ok file")
        self.assertTrue(os.path.isfile(repCDSFile + ".ok"),
                        f"Expected '{repCDSFile}' to have an .ok file")
        self.assertTrue(os.path.isfile(repAAFile + ".ok"),
                        f"Expected '{repAAFile}' to have an .ok file")
        
        # DGE arrange
        rScriptFile = os.path.join(locations.dgeDir, locations.rScriptFile)
        salmonQCFile = os.path.join(locations.dgeDir, locations.salmonQCFile)
        sampleFile = os.path.join(locations.dgeDir, locations.salmonSampleFile)
        
        # DGE act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "dge",
            "-d", workDir
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # DGE assert
        self.assertTrue(stderr == "", f"'dge' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(rScriptFile + ".ok"),
                        f"Expected '{rScriptFile}' to have an .ok file")
        self.assertTrue(os.path.isfile(salmonQCFile + ".ok"),
                        f"Expected '{salmonQCFile}' to have an .ok file")
        self.assertTrue(os.path.isfile(sampleFile + ".ok"),
                        f"Expected '{sampleFile}' to have an .ok file")
        
        # Annotate arrange
        idMappingFile = os.path.join(dataDir, "example_id_mapping.tab")
        goOboFile = os.path.join(dataDir, "example_go.obo")
        annotFile = os.path.join(locations.annotateDir, locations.annotationFile)
        
        # Annotate act
        cmd = [
            PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "annotate",
            "-d", workDir,
            "-id", idMappingFile,
            "-io", goOboFile
        ]
        returncode, stdout, stderr = run_subprocess(cmd)
        
        # Annotate assert
        self.assertTrue(stderr == "", f"'annotate' has stderr output: {stderr}")
        self.assertTrue(os.path.isfile(annotFile + ".ok"),
                        f"Expected '{annotFile}' to have an .ok file")
        
        with open(annotFile, "r") as fileIn:
            for line in fileIn:
                if line.startswith("#"):
                    continue
                else:
                    query, source, target_accession, gene_names, taxa_names, \
                        pct_identity, evalue, bitscore, bestwidmap, \
                        bestwgo, bestwgoplus = line.rstrip().split("\t")
                    break
        
        self.assertTrue(query == "cluster-0", f"'annotate' file should start with cluster-0, not {query}")
        self.assertTrue(target_accession.startswith("P04637"),
                        f"'annotate' file should have a best hit to P04637, not {target_accession}")       
        self.assertTrue(gene_names == "Cellular tumor antigen p53 [Cellular tumor antigen p53]",
                        f"'annotate' file should return hits to 'Cellular tumor antigen p53', not {gene_names}")
        self.assertTrue(bestwgoplus == "GO:0000001",
                        f"'annotate' file should have a gene ontology of 'GO:0000001', not {bestwgoplus}")

# Simple unit tests
class TestLocations(unittest.TestCase):
    def test_locations_init(self):
        # Arrange
        os.makedirs(workDir, exist_ok=True)
        locations = Locations(workDir)
        
        # Act
        ## N/A
        
        # Assert
        self.assertEqual(locations.workingDirectory, os.path.abspath(workDir))
    
    def test_get_gff3Files(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        expectedGff3Prefixes = set(["genome1", "genome2", "annotations1", "annotations2"])
        
        # Act
        gff3Files = locations.get_gff3Files(targetGenomes, annotatedGenomes)
        gff3Prefixes = set([ os.path.basename(x).split(".")[0] for x in gff3Files ])
        
        # Assert
        self.assertEqual(len(gff3Files), 4, "Should be 4 GFF3s after setup_working_directory()")
        self.assertEqual(expectedGff3Prefixes, gff3Prefixes, f"Should have gff3 prefixes of '{expectedGff3Prefixes}'")
    
    def test_get_sequenceFiles(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        expectedSeqPrefix = set(["genome1", "genome2", "annotations1", "annotations2", "transcriptome1"]) # no other sequences are fed in pre-extracted other than mRNA
        
        # Act
        aaFiles = locations.get_sequenceFiles(targetGenomes, annotatedGenomes, transcriptomes, "aa")
        aaPrefixes = set([ os.path.basename(x).split(".")[0] for x in aaFiles ])
        
        # Assert
        self.assertEqual(len(aaFiles), 5, "Should be 5 .aa files after setup_working_directory()")
        self.assertEqual(expectedSeqPrefix, aaPrefixes, f"Should have seq prefixes of '{expectedSeqPrefix}'")

class TestTargetGenome(unittest.TestCase):
    def test_targetGenome_empty_gff3(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        emptyFile = os.path.join(dataDir, "empty_file")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, fastaFile, gff3=emptyFile)
    
    def test_targetGenome_invalid_gff3_1(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "example_id_mapping.tab")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, fastaFile, gff3=invalidFile)
    
    def test_targetGenome_invalid_gff3_2(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "genome4.fasta")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, fastaFile, gff3=invalidFile)
    
    def test_targetGenome_invalid_gff3_3(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "length_index.pkl")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, fastaFile, gff3=invalidFile)
    
    def test_targetGenome_empty_fasta(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        emptyFile = os.path.join(dataDir, "empty_file")
        gff3File = os.path.join(dataDir, "genome4.gff3")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, emptyFile, gff3=gff3File)
    
    def test_targetGenome_invalid_fasta(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        invalidFile = os.path.join(dataDir, "example_id_mapping.tab")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            targetGenome = TargetGenome(1, locations, invalidFile, gff3=None)
    
    def test_targetGenome_mismatched_genome(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        gff3File = os.path.join(dataDir, "genome5.gff3")
        
        # Act
        targetGenome = TargetGenome(1, locations, fastaFile, gff3=gff3File)
        
        # Assert
        with self.assertRaises(KeyError):
            targetGenome.extract_sequences(False, 1) # isMicrobial, translationTable
    
    def test_targetGenome_extract_1(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        with open(os.path.join(dataDir, "genome1.ttable1.aa"), "r") as fileIn:
            previousAA = fileIn.read()
        
        # Act
        targetGenome = targetGenomes[0] # just the first one
        targetGenome.extract_sequences(False, 1) # isMicrobial, translationTable
        with open(targetGenome.aa, "r") as fileIn:
            thisAA = fileIn.read()
        
        # Assert
        self.assertEqual(thisAA, previousAA, "TargetGenome extraction and genome1.ttable1.aa should be equivalent (translation table == 1)")
    
    def test_targetGenome_extract_5(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory(translationTable=5)
        with open(os.path.join(dataDir, "genome1.ttable5.aa"), "r") as fileIn:
            previousAA = fileIn.read()
        
        # Act
        targetGenome = targetGenomes[0] # just the first one
        targetGenome.extract_sequences(False, 5) # isMicrobial, translationTable
        with open(targetGenome.aa, "r") as fileIn:
            thisAA = fileIn.read()
        
        # Assert
        self.assertEqual(thisAA, previousAA, "TargetGenome extraction and genome1.ttable5.aa should be equivalent (translation table == 5)")
    
    def test_targetGenome_length_index(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        
        # Act
        targetGenome = targetGenomes[0] # just the first one
        targetGenome.length_index()
        
        # Assert
        seqLenDict = load_sequence_length_index(os.path.join(locations.genomesDir, f"{targetGenome.prefix}.lengths.pkl"))
        self.assertEqual(len(seqLenDict), 1, f"{targetGenome.prefix}.lengths.pkl should contain only 1 contig")
        self.assertEqual(seqLenDict["genome1"], 1000, "genome1 should have a length of 1000 bp")

class TestAnnotatedGenome(unittest.TestCase):
    def test_annotatedGenome_empty_gff3(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        emptyFile = os.path.join(dataDir, "empty_file")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, fastaFile, emptyFile)
    
    def test_annotatedGenome_invalid_gff3_1(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "example_id_mapping.tab")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, fastaFile, invalidFile)
    
    def test_annotatedGenome_invalid_gff3_2(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "genome4.fasta")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, fastaFile, invalidFile)
    
    def test_annotatedGenome_invalid_gff3_3(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        invalidFile = os.path.join(dataDir, "length_index.pkl")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, fastaFile, invalidFile)
    
    def test_annotatedGenome_empty_fasta(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        emptyFile = os.path.join(dataDir, "empty_file")
        gff3File = os.path.join(dataDir, "genome4.gff3")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, emptyFile, gff3File)
    
    def test_annotatedGenome_invalid_fasta(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        invalidFile = os.path.join(dataDir, "example_id_mapping.tab")
        gff3File = os.path.join(dataDir, "genome4.gff3")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            annotatedGenome = AnnotatedGenome(1, locations, invalidFile, gff3File)
    
    def test_targetGenome_mismatched_genome(self):
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        gff3File = os.path.join(dataDir, "genome5.gff3")
        
        # Act
        annotatedGenome = AnnotatedGenome(1, locations, fastaFile, gff3File)
        
        # Assert
        with self.assertRaises(KeyError):
            annotatedGenome.extract_sequences(False, 1) # isMicrobial, translationTable
    
    def test_annotatedGenome_extract_1(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        with open(os.path.join(dataDir, "genome1.ttable1.aa"), "r") as fileIn:
            previousAA = fileIn.read()
        
        # Act
        annotatedGenome = annotatedGenomes[0] # just the first one
        annotatedGenome.extract_sequences(False, 1) # isMicrobial, translationTable
        with open(annotatedGenome.aa, "r") as fileIn:
            thisAA = fileIn.read()
        
        # Assert
        self.assertEqual(thisAA, previousAA, "AnnotatedGenome extraction and genome1.ttable1.aa should be equivalent (translation table == 1)")
    
    def test_annotatedGenome_extract_5(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory(translationTable=5)
        with open(os.path.join(dataDir, "genome1.ttable5.aa"), "r") as fileIn:
            previousAA = fileIn.read()
        
        # Act
        annotatedGenome = annotatedGenomes[0] # just the first one
        annotatedGenome.extract_sequences(False, 5) # isMicrobial, translationTable
        with open(annotatedGenome.aa, "r") as fileIn:
            thisAA = fileIn.read()
        
        # Assert
        self.assertEqual(thisAA, previousAA, "AnnotatedGenome extraction and genome1.ttable5.aa should be equivalent (translation table == 5)")

class TestTranscriptome(unittest.TestCase):
    def test_transcriptome_empty_files(self):
         # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        emptyFile = os.path.join(dataDir, "empty_file")
        mrnaFile = os.path.join(dataDir, "genome3.ttable1.mrna")
        cdsFile = os.path.join(dataDir, "genome3.ttable1.cds")
        protFile = os.path.join(dataDir, "genome3.ttable1.aa")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=emptyFile,
                                          cdsFasta=cdsFile, protFasta=protFile)
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=mrnaFile,
                                          cdsFasta=emptyFile, protFasta=protFile)
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=mrnaFile,
                                          cdsFasta=cdsFile, protFasta=emptyFile)
    
    def test_transcriptome_invalid_files(self):
         # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        invalidFile = os.path.join(dataDir, "genome4.gff3")
        mrnaFile = os.path.join(dataDir, "genome3.ttable1.mrna")
        cdsFile = os.path.join(dataDir, "genome3.ttable1.cds")
        protFile = os.path.join(dataDir, "genome3.ttable1.aa")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=invalidFile,
                                          cdsFasta=cdsFile, protFasta=protFile)
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=mrnaFile,
                                          cdsFasta=invalidFile, protFasta=protFile)
        with self.assertRaises(ValueError):
            transcriptome = Transcriptome(1, locations, mrnaFasta=mrnaFile,
                                          cdsFasta=cdsFile, protFasta=invalidFile)
    
    def test_transcriptome_extract_1(self):
        """
        This test wasn't what I initially expected; it isn't very useful, but it still is a behaviour that can be tested.
        Edit: However, it now raises an intentional error and hence this test no longer serves a purpose. No valid ORFs
        does not produce an empty file, it now produces an error.
        """
        pass
        
        # # Arrange
        # targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory(txomeIsPreExtracted=False)
        
        # # Act
        # transcriptome = transcriptomes[0]
        # transcriptome.extract_sequences(1) # isMicrobial
        # with open(transcriptome.aa, "r") as fileIn:
        #     thisAA = fileIn.read()
        
        # # Assert
        # self.assertEqual(thisAA, "", "Transcriptome extraction will not produce an output as no valid ORFs exist")
    
    def test_transcriptome_symlinking(self):
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        originalAA = os.path.join(dataDir, "genome3.ttable1.aa")
        
        # Act
        transcriptome = transcriptomes[0]
        transcriptome.extract_sequences(1) # isMicrobial
        aaSymlink = transcriptome.aa
        resolvedSymlink = str(Path(aaSymlink).resolve())
        
        # Assert
        self.assertTrue(os.path.exists(aaSymlink), f"'{aaSymlink}' should have been created")
        self.assertTrue(os.path.isfile(aaSymlink), f"'{aaSymlink}' should be a file")
        self.assertTrue(os.path.islink(aaSymlink), f"'{aaSymlink}' should be a symlink")
        self.assertEqual(originalAA, resolvedSymlink, f"Transcriptome.extract_sequences() should symlink back to {originalAA}")

class TestSetup(unittest.TestCase):
    def test_json_fidelity_1(self):
        '''
        Ensure that inputs_to_json() and json_to_inputs() maintain argument fidelity
        '''
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        isMicrobial = True
        
        targetKeys = targetGenomes[0].__dict__.keys()
        annotatedKeys = annotatedGenomes[0].__dict__.keys()
        txomeKeys = transcriptomes[0].__dict__.keys()
        
        # Act
        inputs_to_json(locations, targetGenomes, annotatedGenomes, transcriptomes, isMicrobial)
        _targetGenomes, _annotatedGenomes, _transcriptomes, _isMicrobial = json_to_inputs(locations)
        
        targetsSame = [ targetGenomes[i].__dict__[key] == _targetGenomes[i].__dict__[key] for i in range(len(targetGenomes)) for key in targetKeys ]
        annotatedSame = [ annotatedGenomes[i].__dict__[key] == _annotatedGenomes[i].__dict__[key] for i in range(len(annotatedGenomes)) for key in annotatedKeys ]
        txomeSame = [ transcriptomes[i].__dict__[key] == _transcriptomes[i].__dict__[key] for i in range(len(transcriptomes)) for key in txomeKeys ]
        
        # Assert
        self.assertTrue(all(targetsSame), "JSON reconstitution of TargetGenomes should give identical values")
        self.assertTrue(all(annotatedSame), "JSON reconstitution of AnnotatedGenomes should give identical values")
        self.assertTrue(all(txomeSame), "JSON reconstitution of Transcriptomes should give identical values")
        self.assertEqual(isMicrobial, _isMicrobial, f"JSON reconstitution of isMicrobial should give {isMicrobial}")
    
    def test_json_fidelity_2(self):
        '''
        Ensure that inputs_to_json() and json_to_inputs() maintain argument fidelity
        '''
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory(
            targetHasGFF3=False,
            txomeIsPreExtracted=True # this was originally False, but it now triggers an (intentional) error
        )
        isMicrobial = False
        
        targetKeys = targetGenomes[0].__dict__.keys()
        annotatedKeys = annotatedGenomes[0].__dict__.keys()
        txomeKeys = transcriptomes[0].__dict__.keys()
        
        # Act
        inputs_to_json(locations, targetGenomes, annotatedGenomes, transcriptomes, isMicrobial)
        _targetGenomes, _annotatedGenomes, _transcriptomes, _isMicrobial = json_to_inputs(locations)
        
        targetsSame = [ targetGenomes[i].__dict__[key] == _targetGenomes[i].__dict__[key] for i in range(len(targetGenomes)) for key in targetKeys ]
        annotatedSame = [ annotatedGenomes[i].__dict__[key] == _annotatedGenomes[i].__dict__[key] for i in range(len(annotatedGenomes)) for key in annotatedKeys ]
        txomeSame = [ transcriptomes[i].__dict__[key] == _transcriptomes[i].__dict__[key] for i in range(len(transcriptomes)) for key in txomeKeys ]
        
        # Assert
        self.assertTrue(all(targetsSame), "JSON reconstitution of TargetGenomes should give identical values")
        self.assertTrue(all(annotatedSame), "JSON reconstitution of AnnotatedGenomes should give identical values")
        self.assertTrue(all(txomeSame), "JSON reconstitution of Transcriptomes should give identical values")
        self.assertEqual(isMicrobial, _isMicrobial, f"JSON reconstitution of isMicrobial should give {isMicrobial}")

class TestValidation(unittest.TestCase):
    def test_check_for_duplicates_1(self):
        'This check should NOT trigger an exception as IDs are only duplicated across (not within) files'
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()

        # Act & Assert
        try:
            check_for_duplicates(locations.get_sequenceFiles(
                targetGenomes, annotatedGenomes,transcriptomes, "aa")
            )
            self.assertTrue(True)
        except:
            self.assertTrue(False, "IDs shared across different files should not be considered duplicates")

    def test_check_for_duplicates_3(self):
        'This check should trigger an exception as a single file has duplicated IDs'
        # Arrange
        os.makedirs(workDir, exist_ok=True)
        dupeFile = os.path.join(workDir, "duplicated.aa")
        with open(dupeFile, "w") as fileOut:
            fileOut.write(">seq1\nMAAA\n>seq2\nMCCC\n>seq1\nMGGG\n")

        # Act & Assert
        with self.assertRaises(ValueError):
            check_for_duplicates([dupeFile])
    
    def test_check_for_duplicates_2(self):
        'This check should NOT trigger an exception as there are no duplicated IDs'
        # Arrange
        file1 = os.path.join(dataDir, "genome1.ttable1.aa")
        file2 = os.path.join(dataDir, "genome3.ttable1.aa")
        
        # Act & Assert
        try:
            check_for_duplicates([file1, file2])
            self.assertTrue(True)
        except:
            self.assertTrue(False, f"Duplication issue should not exist for '{file1}' and '{file2}'")
    
    def test_check_for_consistency_1(self):
        'This check should trigger an exception as the provided files have different sequence identifiers'
        # Arrange
        mrna = os.path.join(dataDir, "genome1.ttable1.mrna")
        cds = os.path.join(dataDir, "genome1.ttable1.cds")
        aa = os.path.join(dataDir, "genome3.ttable1.aa")
        
        # Act & Assert
        with self.assertRaises(ValueError):
            check_for_seqid_consistency(mrna, cds, aa)
    
    def test_check_for_consistency_2(self):
        'This check should NOT trigger an exception as the provided files all have consistent sequence identifiers'
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        
        # Act
        transcriptome = transcriptomes[0]
        mrna, cds, aa = transcriptome.mrna, transcriptome.cds, transcriptome.aa
        
        # Act & Assert
        try:
            check_for_seqid_consistency(mrna, cds, aa)
            self.assertTrue(True)
        except:
            self.assertTrue(False, f"Consistency issue should not exist for '{transcriptome}'")
    
    def test_fasta_empty(self):
        'An empty fasta should be detected as having an invalid FASTA format'
        # Arrange
        emptyFile = os.path.join(dataDir, "empty_file")
        
        # Act
        isFasta = validate_fasta(emptyFile)
        
        # Assert
        self.assertFalse(isFasta, "Empty file should not be considered a valid FASTA format")
    
    def test_fasta_gff3(self):
        'An GFF3 should be detected as having an invalid FASTA format'
        # Arrange
        gff3File = os.path.join(dataDir, "genome4.gff3")
        
        # Act
        isFasta = validate_fasta(gff3File)
        
        # Assert
        self.assertFalse(isFasta, "GFF3 file should not be considered a valid FASTA format")
    
    def test_gff3_empty(self):
        'An empty GFF3 should be detected as having an invalid format'
        # Arrange
        emptyFile = os.path.join(dataDir, "empty_file")
        expectedReason = "file may be empty"
        
        # Act
        isGFF3, reason = validate_gff3(emptyFile)
        
        # Assert
        self.assertFalse(isGFF3, "Empty file should not be considered a valid GFF3 format")
        self.assertEqual(reason, expectedReason, f"Format validation failure reason should be '{expectedReason}' not '{reason}'")
    
    def test_gff3_fasta(self):
        'An fasta should be detected as having an invalid GFF3 format'
        # Arrange
        fastaFile = os.path.join(dataDir, "genome4.fasta")
        expectedReason = "is a FASTA file"
        
        # Act
        isGFF3, reason = validate_gff3(fastaFile)
        
        # Assert
        self.assertFalse(isGFF3, "Fasta file should not be considered a valid GFF3 format")
        self.assertEqual(reason, expectedReason, f"Format validation failure reason should be '{expectedReason}' not '{reason}'")
        
class TestGff3ToFasta(unittest.TestCase):
    def test_ncrna_gff3_1(self):
        'No sequences should be created, and we consequently expect an error to occur within gff3_to_fasta()'
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        
        gff3FileIn = os.path.join(dataDir, "no_gene_features.gff3")
        fastaFileIn = os.path.join(dataDir, "genome1.fasta")
        
        mrnaFileOut = os.path.join(locations.sequencesDir, "test.mrna")
        cdsFileOut = os.path.join(locations.sequencesDir, "test.cds")
        protFileOut = os.path.join(locations.sequencesDir, "test.aa")
        
        isMicrobial = False
        translationTable = 1
        
        # Act & Assert
        with self.assertRaises(ValueError):
            gff3_to_fasta(gff3FileIn, fastaFileIn, mrnaFileOut, cdsFileOut,
                          protFileOut, isMicrobial, translationTable)
    
    def test_ncrna_gff3_2(self):
        'Similar to test_ncrna_gff3_1(), but with isMicrobial==True'
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        
        gff3FileIn = os.path.join(dataDir, "no_gene_features.gff3")
        fastaFileIn = os.path.join(dataDir, "genome1.fasta")
        
        mrnaFileOut = os.path.join(locations.sequencesDir, "test.mrna")
        cdsFileOut = os.path.join(locations.sequencesDir, "test.cds")
        protFileOut = os.path.join(locations.sequencesDir, "test.aa")
        
        isMicrobial = True
        translationTable = 11
        
        # Act & Assert
        with self.assertRaises(ValueError):
            gff3_to_fasta(gff3FileIn, fastaFileIn, mrnaFileOut, cdsFileOut,
                          protFileOut, isMicrobial, translationTable)

class TestTxomeToOrfs(unittest.TestCase):
    def test_txome_to_orfs_1(self):
        'No sequences should be created, and we consequently expect an error to occur within txome_to_orfs()'
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        
        mrnaFileIn = os.path.join(dataDir, "genome3.ttable1.mrna")
        
        cdsFileOut = os.path.join(locations.sequencesDir, "test.cds")
        protFileOut = os.path.join(locations.sequencesDir, "test.aa")
        
        translationTable = 1
        
        # Act & Assert
        with self.assertRaises(ValueError):
            txome_to_orfs(mrnaFileIn, cdsFileOut, protFileOut, translationTable)
    
    def test_txome_to_orfs_2(self):
        'Similar to test_txome_to_orfs_1(), but with translationTable==11'
        # Arrange: obtain variables
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        
        mrnaFileIn = os.path.join(dataDir, "genome3.ttable1.mrna")
        
        cdsFileOut = os.path.join(locations.sequencesDir, "test.cds")
        protFileOut = os.path.join(locations.sequencesDir, "test.aa")
        
        translationTable = 11
        
        # Act & Assert
        with self.assertRaises(ValueError):
            txome_to_orfs(mrnaFileIn, cdsFileOut, protFileOut, translationTable)

class TestGmapGFF3(unittest.TestCase):
    def test_iterate_through_empty_file(self):
        'GmapGFF3 class should error out on an empty file'
        # Arrange
        gmapFile = os.path.join(dataDir, "empty_file")
        gmapGff3Obj = GmapGFF3(gmapFile)
        
        # Act and assert
        with self.assertRaises(ValueError):
            for feature in gmapGff3Obj:
                pass
    
    def test_iterate_through_gff3(self):
        'GmapGFF3 should parse out the expected information from a normal GMAP file'
        # Arrange
        gmapFile = os.path.join(dataDir, "gmap_normal.gff3")
        gmapGff3Obj = GmapGFF3(gmapFile)
        
        # Act
        numFeatures = 0
        mrnaIDs = []
        for feature in gmapGff3Obj:
            numFeatures += 1
            mrnaIDs.append(feature["Name"])
        
        # Assert
        self.assertEqual(numFeatures, 2, "GMAP GFF3 should contain 2 features")
        self.assertEqual(mrnaIDs, ['genome1.1', 'genome1.2'],
                         "Should be ['genome1.1', 'genome1.2']")

class TestGFF3Graph(unittest.TestCase):
    def test_init_with_empty_file(self):
        'GFF3Graph class should error out during initial parsing of an empty file'
        # Arrange
        gff3File = os.path.join(dataDir, "empty_file")
        
        # Act and assert
        with self.assertRaises(ValueError):
            graphObj = GFF3Graph(gff3File)
    
    def test_iterate_through_gff3(self):
        'GFF3Graph should parse out the expected information from a normal GFF3 file'
        # Arrange
        gff3File = os.path.join(dataDir, "gmap_normal.gff3")
        graphObj = GFF3Graph(gff3File)
        
        # Act
        numFeatures = 0
        mrnaIDs = []
        for featureID in graphObj.ftypes["mRNA"]:
            feature = graphObj[featureID]
            numFeatures += 1
            mrnaIDs.append(feature.ID)
        
        # Assert
        self.assertEqual(numFeatures, 2, "GMAP GFF3 should contain 2 features")
        self.assertEqual(mrnaIDs, ['genome1.1.mrna1', 'genome1.2.mrna1'],
                         "Should be ['genome1.1', 'genome1.2']")
    
    def _write(self, name, lines):
        os.makedirs(workDir, exist_ok=True)
        tmpFile = os.path.join(workDir, f"TestGFF3Graph.{name}")
        with open(tmpFile, "w") as fileOut:
            for contig, ftype, start, end, strand, attributes in lines:
                fileOut.write(f"{contig}\ttest\t{ftype}\t{start}\t{end}\t.\t{strand}\t{0 if ftype == 'CDS' else '.'}\t{attributes}\n")
        return tmpFile
    
    def _write_genome(self, sequence):
        os.makedirs(workDir, exist_ok=True)
        tmpFile = os.path.join(workDir, "TestGFF3Graph.fasta")
        with open(tmpFile, "w") as fileOut:
            fileOut.write(f">chr\n{sequence}\n")
        return FASTA(tmpFile)
    
    def _trans_spliced(self, parts):
        'Parts are listed as [start, end, strand, partNumber]; lines are in genomic order, unlike the parts'
        attr = lambda part: f";part={part}" if part != None else ""
        lines = [["chr", "gene", s, e, x, f"ID=g{attr(p)}"] for s, e, x, p in parts]
        lines.append(["chr", "mRNA", parts[0][0], parts[0][1], "?", "ID=m;Parent=g"])
        for ftype in ["exon", "CDS"]:
            lines += [["chr", ftype, s, e, x, f"ID={ftype}1;Parent=m{attr(p)}"] for s, e, x, p in parts]
        return lines
    
    def test_trans_splicing(self):
        'Numbered pieces should be joined in order, with each being on its own strand'
        # Arrange
        genome = self._write_genome("AAACCCGGGTTTACGTAC")
        gff3File = self._write("trans.gff3", self._trans_spliced([[1, 3, "+", 3], [7, 9, "-", 1], [13, 15, "?", 2]]))
        
        # Act
        graphObj = GFF3Graph(gff3File, typesToParse=GFF3Graph.BINGE_TYPES)
        
        # Assert
        self.assertEqual(graphObj["g"].strand, "?", "Gene with pieces on different strands has no single strand")
        self.assertEqual((graphObj["g"].start, graphObj["g"].end), (1, 15), "Gene should span all of its pieces")
        self.assertEqual(len(graphObj["g"].mRNA), 1, "The gene should have one mRNA")
        for ftype in ["CDS", "exon"]:
            self.assertEqual(str(graphObj["m"].as_gene_model(genome, ftype)), "CCC" + "ACG" + "AAA")
        self.assertEqual(len(list(graphObj.binge_iterator())), 1, "Should be available for pre-seeding")
    
    def test_trans_splicing_same_strand(self):
        'Order should be followed even when all pieces are on the same strand'
        genome = self._write_genome("AAACCCGGGTTTACGTAC")
        lines = self._trans_spliced([[1, 3, "-", 1], [7, 9, "-", 2]])
        lines[2][4] = "-"
        graphObj = GFF3Graph(self._write("trans_same.gff3", lines))
        self.assertEqual(str(graphObj["m"].as_gene_model(genome, "CDS")), "TTT" + "CCC")
    
    def test_trans_splicing_without_order(self):
        'Without numbering we cannot know the sequence, and hence it should be skipped everywhere'
        graphObj = GFF3Graph(self._write("trans_unordered.gff3", self._trans_spliced([[1, 3, "+", None], [7, 9, "-", None]])))
        self.assertTrue(graphObj["m"].isUnresolvable)
        self.assertEqual(list(graphObj.binge_iterator()), [])
    
    def test_circular_contig(self):
        'Positions past the end of a circular contig should continue from its start'
        # Arrange
        genome = self._write_genome("AAACCCGGGT")
        lines = [["chr", "region", 1, 10, "+", "ID=chr;Is_circular=true"],
                 ["chr", "mRNA", 8, 15, "+", "ID=m"],
                 ["chr", "CDS", 8, 12, "+", "ID=c;Parent=m"], ["chr", "CDS", 14, 15, "+", "ID=c;Parent=m"]]
        
        # Act & Assert
        graphObj = GFF3Graph(self._write("circular.gff3", lines), typesToParse=GFF3Graph.BINGE_TYPES)
        self.assertEqual(str(graphObj["m"].as_gene_model(genome, "CDS")), "GGTAA" + "CC")
    
    def test_microbial_cds(self):
        'Alternative CDS of a gene should not be joined together, unlike the pieces of a single CDS'
        genome = self._write_genome("AAACCCGGGTTTACGTAC")
        gene = ["chr", "gene", 1, 18, "+", "ID=g"]
        for name, cds, expected in [
            ("alternative start", [[7, 12, "a"], [1, 12, "b"]], [[1, 12]]),
            ("alternative with slippage", [[1, 12, "a"], [1, 6, "b"], [6, 8, "b"]], [[1, 12]]),
            ("split CDS", [[1, 3, "a"], [7, 12, "a"]], [[1, 3], [7, 12]]),
            ("split CDS with slippage", [[1, 6, "a"], [6, 12, "a"]], [[1, 6], [6, 12]]),
            ("split CDS with unique IDs", [[1, 6, "a"], [6, 12, "b"]], [[1, 6], [6, 12]])
        ]:
            with self.subTest(name):
                # Arrange
                gff3File = self._write("microbial.gff3", [gene] + [["chr", "CDS", s, e, "+", f"ID={i};Parent=g"] for s, e, i in cds])
                
                # Act
                graphObj = GFF3Graph(gff3File, typesToParse=GFF3Graph.BINGE_TYPES)
                sequence = str(graphObj["g"].as_gene_model(genome, "CDS"))
                coords = [ [start, end] for *_, cdsCoords in graphObj.binge_iterator(isMicrobial=True) for start, end, _ in cdsCoords ]
                
                # Assert
                self.assertEqual(coords, expected, "Pre-seeding should use the expected CDS")
                self.assertEqual(sequence, "".join([ "AAACCCGGGTTTACGTAC"[s-1:e] for s, e in expected ]))
    
    def test_repeated_ids(self):
        'Multi-line features are valid, but mistakenly duplicated transcripts are not'
        # Arrange
        match = [["chr", "cDNA_match", 1, 5, "+", "ID=x;Target=a"], ["chr", "cDNA_match", 9, 12, "+", "ID=x;Target=a"]]
        mrna = [["chr", "mRNA", 1, 5, "+", "ID=m"], ["chr", "CDS", 1, 5, "+", "ID=c;Parent=m"]]
        validFile = self._write("repeated.gff3", match + mrna)
        invalidFile = self._write("duplicated.gff3", mrna + mrna)
        
        # Act & Assert
        self.assertEqual((GFF3Graph(validFile)["x"].start, GFF3Graph(validFile)["x"].end), (1, 12))
        self.assertFalse(GFF3Graph(validFile, typesToParse=GFF3Graph.BINGE_TYPES).has_key("x"))
        with self.assertRaises(DuplicateFeatureError):
            GFF3Graph(invalidFile)
    
    def test_skipped_types(self):
        'Children of irrelevant features should never be mistaken as belonging to an mRNA, regardless of line order'
        parent, child = ["chr", "V_gene_segment", 1, 5, "+", "ID=v"], ["chr", "CDS", 1, 5, "+", "ID=c;Parent=v"]
        mrna = [["chr", "mRNA", 1, 5, "+", "ID=m"], ["chr", "CDS", 1, 5, "+", "ID=d;Parent=m"]]
        for lines in [[parent, child], [child, parent]]:
            graphObj = GFF3Graph(self._write("skipped.gff3", lines + mrna), typesToParse=GFF3Graph.BINGE_TYPES)
            self.assertEqual(graphObj.ftypes["mRNA"], ["m"])

class TestMinimap2(unittest.TestCase):
    def test_set_aligner(self):
        'Default should be minimap2, unless there is an indication that GMAP is in use'
        for previous, specified, gmapDir, expected in [
            (None, None, None, "minimap2"), (None, "gmap", None, "gmap"), (None, None, "/gmap", "gmap"),
            ("gmap", None, None, "gmap"), ("minimap2", None, "/gmap", "minimap2"),
            ("gmap", "minimap2", None, None), ("minimap2", "gmap", None, None)
        ]:
            with self.subTest(previous=previous, specified=specified, gmapDir=gmapDir):
                args = SimpleNamespace(aligner=specified, gmapDir=gmapDir, workingDirectory="test")
                locations = SimpleNamespace(aligner=previous)
                if expected == None:
                    with self.assertRaises(ValueError):
                        _set_aligner(args, locations)
                else:
                    _set_aligner(args, locations)
                    self.assertEqual(args.aligner, expected)
    
    def test_parse_paf_line(self):
        'Alignment details should be on the same basis as those of GMAP'
        paf = "s1\t200\t10\t198\t-\tchr\t1000\t99\t393\t180\t192\t60\ttp:A:P\tcg:Z:90M2I10M4D50M100N36M"
        result = Minimap2.parse_paf_line(paf)
        self.assertEqual(result["exons"], [[100, 253], [354, 389]])
        self.assertEqual((result["coverage"], result["identity"], result["indels"]), (94.0, 93.8, 6))
        self.assertEqual((result["Name"], result["contig"], result["strand"]), ("s1", "chr", "-"))
    
    def test_align(self):
        'A spliced sequence should align across its intron'
        # Arrange
        minimap2 = shutil.which("minimap2")
        if minimap2 == None:
            self.skipTest("minimap2 is not in the PATH variable")
        os.makedirs(workDir, exist_ok=True)
        random.seed(0)
        flank1, exon1, intron, exon2, flank2 = [ "".join(random.choices("ACGT", k=n)) for n in [1000, 300, 400, 250, 1000] ]
        genomeFile, queryFile, outputFile = [ os.path.join(workDir, f"TestMinimap2.align.{x}") for x in ["genome", "cds", "gff3"] ]
        with open(genomeFile, "w") as fileOut:
            fileOut.write(f">chr\n{flank1}{exon1}GT{intron}AG{exon2}{flank2}\n")
        with open(queryFile, "w") as fileOut:
            fileOut.write(f">s1\n{exon1}{exon2}\n")
        
        # Act
        Minimap2(queryFile, genomeFile, os.path.dirname(minimap2)).align(outputFile)
        results = list(GmapGFF3(outputFile))
        
        # Assert
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["exons"], [[1001, 1300], [1705, 1954]])
        self.assertEqual((results[0]["coverage"], results[0]["identity"], results[0]["indels"]), (100.0, 100.0, 0))
        self.assertFalse(os.path.exists(outputFile + ".paf.tmp"), "Temporary file should be cleaned up")
    
    def test_gff3_roundtrip(self):
        'BINge should read back the same details that we wrote'
        # Arrange
        os.makedirs(workDir, exist_ok=True)
        pafFile, gff3File = [ os.path.join(workDir, f"TestMinimap2.{x}") for x in ["paf", "gff3"] ]
        paf = "s=1\t100\t0\t100\t+\tchr\t1000\t9\t159\t100\t100\t60\ttp:A:P\tcg:Z:60M50N40M\n"
        with open(pafFile, "w") as fileOut:
            fileOut.write(paf + paf.replace("s=1", "s2"))
        
        # Act
        Minimap2.paf_to_gff3(pafFile, gff3File)
        results = list(GmapGFF3(gff3File))
        
        # Assert
        self.assertEqual(results, [Minimap2.parse_paf_line(paf), Minimap2.parse_paf_line(paf.replace("s=1", "s2"))])

class TestPlacementSelection(unittest.TestCase):
    LENGTHS = {"chr1": 100000}
    
    def _alignment(self, start, coverage=100.0, identity=100.0, indels=0, name="seq1"):
        return {"contig": "chr1", "start": start, "end": start + 999, "strand": "+", "coverage": coverage,
                "identity": identity, "indels": indels, "Name": name, "exons": [[start, start + 999]]}
    
    def _select(self, *alignments):
        "Returns the start positions of the alignments that were selected"
        return [ x["start"] for x in PlacementProcess.select_placements(list(alignments), self.LENGTHS) ]
    
    def test_best_has_most_matching_sequence(self):
        "Slightly higher coverage should not beat much higher identity"
        self.assertEqual(self._select(self._alignment(10000, coverage=100.0, identity=92.0),
                                      self._alignment(20000, coverage=99.0, identity=99.0)), [20000])
    
    def test_near_ties_kept_when_best_is_near_perfect(self):
        self.assertEqual(self._select(self._alignment(10000, identity=99.9), self._alignment(20000),
                                      self._alignment(30000, identity=99.8), self._alignment(40000, coverage=99.0),
                                      self._alignment(50000, coverage=98.9)), [20000, 10000, 40000])
    
    def test_near_ties_at_identity_limit(self):
        "99.8 + 0.1 is less than 99.9 with floating point numbers, but should be treated as equal"
        self.assertEqual(self._select(self._alignment(10000, identity=99.9),
                                      self._alignment(20000, identity=99.8)), [10000, 20000])
    
    def test_near_ties_dropped_when_best_is_imperfect(self):
        "Exact ties should still be kept"
        self.assertEqual(self._select(self._alignment(10000, identity=98.5), self._alignment(20000, identity=98.4),
                                      self._alignment(30000, identity=98.5)), [10000, 30000])
    
    def test_no_fallback_to_worse_location(self):
        "If the best location is unsuitable, the sequence should not be placed somewhere worse"
        self.assertEqual(self._select(self._alignment(10000, identity=99.0, indels=11),
                                      self._alignment(20000, identity=95.0)), [])
    
    def test_low_coverage_allowed_only_at_contig_edge(self):
        self.assertEqual(self._select(self._alignment(10000, coverage=90.0)), [])
        self.assertEqual(self._select(self._alignment(999, coverage=90.0)), [999])
        self.assertEqual(self._select(self._alignment(98500, coverage=90.0)), [98500])
    
    def test_identity_cutoff(self):
        self.assertEqual(PlacementProcess.get_identity_cutoff([]), 0)
        self.assertEqual(PlacementProcess.get_identity_cutoff([100.0] * 10), 98.5, "Should apply the minimum IQR")
        self.assertEqual(PlacementProcess.get_identity_cutoff([99.0, 95.0, 97.0, 98.0]), 91.0,
                         "Should be Q1 - 3*IQR regardless of input order") # Q1 = 97, Q3 = 99
    
    def test_low_identity_outliers_are_not_binned(self):
        # Arrange
        cleanup_working_directory()
        gmapFile = os.path.join(workDir, "TestPlacementSelection.gff3")
        indexFile = os.path.join(workDir, "TestPlacementSelection.pkl")
        with open(indexFile, "wb") as fileOut:
            pickle.dump(self.LENGTHS, fileOut)
        with open(gmapFile, "w") as fileOut:
            fileOut.write("##gff-version 3\n")
            for i in range(20):
                start, identity = 2000 * (i + 1), 90.0 if i == 19 else 99.0
                fileOut.write(f"chr1\tx\tgene\t{start}\t{start+999}\t.\t+\t.\tID=p{i};Name=seq{i}\n" +
                              f"chr1\tx\tmRNA\t{start}\t{start+999}\t.\t+\t.\tID=m{i};Name=seq{i};" +
                              f"coverage=100.0;identity={identity};indels=0\n" +
                              f"chr1\tx\texon\t{start}\t{start+999}\t.\t+\t.\tID=e{i};Name=seq{i}\n")
        
        # Act
        placements, identitiesPerFile = PlacementProcess().task("genome1", None, False, [["transcriptome1", gmapFile]], indexFile)
        
        # Assert
        self.assertEqual(placements.seqKeys, [ ("transcriptome1", f"seq{i}") for i in range(19) ], "Only seq19 should be left out")
        self.assertEqual(identitiesPerFile, [[99.0] * 19 + [90.0]], "Should report identities for every sequence")
    
    def test_join_cutoff(self):
        ownGenome, otherGenome = [100.0] * 100, [90.0, 92.0, 94.0, 96.0]
        self.assertEqual(PlacementProcess.get_join_cutoff([ownGenome, otherGenome, []]), 80.0,
                         "Should ignore sequences aligned to their own genome") # Q1 = 92, Q3 = 96
        self.assertEqual(PlacementProcess.get_join_cutoff([ownGenome, ownGenome]), 98.5, "Should be strict without other genomes")
        self.assertEqual(PlacementProcess.get_join_cutoff([]), 98.5)

    def test_get_placements(self):
        "Sequences from a genome's annotation and from alignments should be placed together"
        # Arrange
        cleanup_working_directory()
        os.makedirs(workDir, exist_ok=True)
        lengthsFile = os.path.join(workDir, "genome1.lengths.pkl")
        shutil.copy(os.path.join(dataDir, "length_index.pkl"), lengthsFile)
        alignmentFiles = [ os.path.join(workDir, f"transcriptome1_to_genome{x}_gmap.gff3") for x in [1, 11] ]
        shutil.copy(os.path.join(dataDir, "gmap_normal.gff3"), alignmentFiles[0])
        shutil.copy(os.path.join(dataDir, "gmap_bad.gff3"), alignmentFiles[1]) # is for a different genome
        seeded = SimpleNamespace(prefix="genome1", gff3=os.path.join(dataDir, "genome1.gff3"))
        unseeded = SimpleNamespace(prefix="genome1", gff3=None)
        
        # Act & Assert
        with self.assertRaises(FileNotFoundError):
            get_placements([seeded], alignmentFiles, workDir, False, 1) # lacks .ok flag
        open(lengthsFile + ".ok", "w").close()
        
        placementsList, identitiesPerFile = get_placements([unseeded], alignmentFiles, workDir, False, 1)
        self.assertEqual({ prefix for prefix, seqID in placementsList[0].seqKeys }, {"transcriptome1"})
        self.assertEqual(len(identitiesPerFile), 1, "Should not use alignments to genome11")
        numAligned = len(placementsList[0])
        
        placementsList, _ = get_placements([seeded], alignmentFiles, workDir, False, 2)
        self.assertEqual({ prefix for prefix, seqID in placementsList[0].seqKeys }, {"genome1", "transcriptome1"})
        self.assertGreater(len(placementsList[0]), numAligned)
        self.assertEqual(len(placementsList[0].exons[0]), 5)

class TestOverlapClustering(unittest.TestCase):
    GENE_A, GENE_B = [(100, 399), (500, 799)], [(1000, 1299), (1400, 1699)]
    
    def _cluster(self, *genomes):
        """Each genome is a list of (name, exons) or (name, exons, strand) placements. Returns clusters and
        chimeras by name only"""
        placementsList = []
        for genome in genomes:
            placements = GenomePlacements()
            for name, exons, *strand in genome:
                placements.add(("annotations1", name), "chr1", *(strand or "+"), exons)
            placements.finalise()
            placementsList.append(placements)
        clusterDict, chimeras = cluster_by_overlap(placementsList)
        self.assertEqual(sorted(clusterDict), list(range(len(clusterDict))), "Clusters should be numbered from 0")
        return sorted( sorted(seqID for _, seqID in x) for x in clusterDict.values() ), sorted( seqID for _, seqID in chimeras )
    
    def test_no_placements(self):
        self.assertEqual(self._cluster(), ([], []))
        self.assertEqual(self._cluster([], []), ([], []))
        self.assertEqual(self._cluster([], [("a", self.GENE_A)]), ([["a"]], []))
    
    def test_majority(self):
        "Sequences should cluster if more than half of the shorter one overlaps"
        self.assertEqual(self._cluster([("a", [(1, 100)]), ("b", [(50, 149)])]), ([["a", "b"]], [])) # 51%
        self.assertEqual(self._cluster([("a", [(1, 100)]), ("b", [(51, 150)])]), ([["a"], ["b"]], [])) # 50%
        self.assertEqual(self._cluster([("a", [(1, 1000)]), ("short", [(10, 50)])]), ([["a", "short"]], []))
    
    def test_strand_and_contig(self):
        self.assertEqual(self._cluster([("a", self.GENE_A, "+"), ("b", self.GENE_A, "-")]), ([["a"], ["b"]], []))
        placements = GenomePlacements()
        for contig in ["chr1", "chr2"]:
            placements.add(("annotations1", contig), contig, "+", self.GENE_A)
        placements.finalise()
        self.assertEqual(len(cluster_by_overlap([placements])[0]), 2)
    
    def test_shared_ids(self):
        "Identical IDs from different files are different sequences"
        placements = GenomePlacements()
        for prefix, seqID, exons in [("annotations1", "gene1", self.GENE_A), ("annotations2", "gene1", self.GENE_A),
                                     ("annotations1", "gene2", self.GENE_B)]:
            placements.add((prefix, seqID), "chr1", "+", exons)
        placements.finalise()
        clusterDict, _ = cluster_by_overlap([placements])
        self.assertEqual(sorted(map(sorted, clusterDict.values())),
                         [[("annotations1", "gene1"), ("annotations2", "gene1")], [("annotations1", "gene2")]])
    
    def test_average_prevents_chaining(self):
        "A series of sequences which each overlap the next should not all be joined"
        genome = [ (f"s{i}", [(1 + i * 40, 100 + i * 40)]) for i in range(6) ]
        clusters, chimeras = self._cluster(genome)
        self.assertGreater(len(clusters), 1)
        self.assertEqual(sorted(sum(clusters, [])), [ f"s{i}" for i in range(6) ], "No sequences should be lost")
        self.assertEqual(chimeras, [])
    
    def test_only_shared_genomes_are_compared(self):
        "Not being placed on a genome shouldn't count against sequences which match where they are both placed"
        genome1 = [("human", self.GENE_A), ("mouse", self.GENE_A)]
        genome2 = [("mouse", self.GENE_A), ("rat", self.GENE_A)]
        self.assertEqual(self._cluster(genome1, genome2), ([["human", "mouse", "rat"]], []))
        
        "But, sequences which disagree on a second genome should not be joined"
        genome1 = [("a", self.GENE_A), ("b", self.GENE_A)]
        genome2 = [("a", self.GENE_A), ("b", self.GENE_B)]
        self.assertEqual(self._cluster(genome1, genome2), ([["a"], ["b"]], []))
    
    def test_chimeras_are_removed(self):
        "Chimeras should not be clustered, and should not cause the genes they contain to be joined or lost"
        fused = self.GENE_A + self.GENE_B
        for numA, numB in [(1, 1), (3, 1), (3, 4)]:
            genome = [ (f"a{i}", self.GENE_A) for i in range(numA) ] + [ (f"b{i}", self.GENE_B) for i in range(numB) ]
            expected = [[ f"a{i}" for i in range(numA) ], [ f"b{i}" for i in range(numB) ]]
            self.assertEqual(self._cluster(genome), (expected, []))
            self.assertEqual(self._cluster(genome + [("fused", fused)]), (expected, ["fused"]))
            self.assertEqual(self._cluster([("fused", fused)] + genome), (expected, ["fused"]), "Order should not matter")
    
    def test_not_chimeras(self):
        fused = self.GENE_A + self.GENE_B
        self.assertEqual(self._cluster([("long", fused), ("a", self.GENE_A)]), ([["a", "long"]], []), "There is no evidence of a second gene")
        
        "A gene with two copies is not a chimera"
        copies = [("both", self.GENE_A), ("both", self.GENE_B), ("a1", self.GENE_A), ("a2", self.GENE_A),
                  ("b1", self.GENE_B), ("b2", self.GENE_B)]
        self.assertEqual(self._cluster(copies)[1], [])
        
        "Two clusters which overlap each other are likely to be isoforms of a gene"
        isoforms = [("full", [(1, 1000)])] + [ (f"x{i}", [(1, 600)]) for i in range(3) ] + [ (f"y{i}", [(401, 1000)]) for i in range(3) ]
        self.assertEqual(self._cluster(isoforms)[1], [])
    
    def test_order_and_blocks(self):
        "Results should be the same regardless of input order, and of how many sequences are handled at once"
        # Arrange
        random.seed(5)
        genomes = []
        for g in range(3):
            genome = []
            for i in range(300):
                start = random.randint(1, 20000)
                genome.append((f"s{random.randint(0, 250)}", [ (start + x, start + x + random.randint(30, 300)) for x in [0, 400] ], random.choice("+-")))
            genomes.append(genome)
        expected = self._cluster(*genomes)
        self.assertTrue(any( len(x) > 2 for x in expected[0] ), "Test should involve complicated clusters")
        
        # Act & Assert
        self.assertEqual(self._cluster(*[ random.sample(x, len(x)) for x in genomes ]), expected)
        with patch("modules.overlaps.BLOCK_SIZE", 10):
            self.assertEqual(self._cluster(*genomes), expected)
    
    def test_matches_simple_implementation(self):
        "Average linkage should be the same as if calculated from scratch each time"
        random.seed(9)
        for _ in range(30):
            # Arrange
            seqs = { f"s{i}": sorted(random.sample(range(60), random.randint(5, 40))) for i in range(12) }
            genome = [ (name, [ (x + 1, x + 1) for x in positions ]) for name, positions in seqs.items() ]
            overlap = lambda a, b: len(set(seqs[a]) & set(seqs[b])) / min(len(seqs[a]), len(seqs[b]))
            groups = [ [x] for x in sorted(seqs) ]
            while len(groups) > 1:
                pairs = [ (sum( overlap(a, b) for a in x for b in y ) / (len(x) * len(y)), x, y) for x, y in combinations(groups, 2) ]
                best = max(pairs, key = lambda x: x[0])
                if best[0] <= 0.5 + 1e-9 or sum( abs(best[0] - x[0]) < 1e-9 for x in pairs ) > 1:
                    break # finished, or there's a tie
                groups = [ x for x in groups if x not in best[1:] ] + [best[1] + best[2]]
            if best[0] > 0.5 + 1e-9:
                continue # can't be compared where there's a tie
            
            # Act & Assert
            clusters, chimeras = self._cluster(genome)
            self.assertEqual(clusters, sorted( sorted( x for x in group if x not in chimeras ) for group in groups if not set(group) <= set(chimeras) ))

class TestChimeraFiles(unittest.TestCase):
    CHIMERAS = {("annotations1", "seq2"), ("transcriptome1", "seq1")}
    
    def test_roundtrip(self):
        cleanup_working_directory()
        for chimeras in [self.CHIMERAS, set()]:
            tmpFile = os.path.join(workDir, "chimeras.tsv")
            write_chimeras(tmpFile, chimeras)
            self.assertEqual(parse_chimeras(tmpFile), chimeras)
        with self.assertRaises(ValueError):
            parse_chimeras(os.path.join(dataDir, "genome1.gff3"))
    
    def test_concatenate_without_chimeras(self):
        "Chimeras should be left out based on both their ID and the file they are from"
        # Arrange
        cleanup_working_directory()
        fastaFiles = [ os.path.join(workDir, f"{prefix}.cds") for prefix in ["annotations1", "transcriptome1"] ]
        for fastaFile in fastaFiles:
            with open(fastaFile, "w") as fileOut:
                fileOut.write(">seq1 description\nAAA\nCCC\n>seq2\nGGG\nTTT") # no final newline
        outputs = [ os.path.join(workDir, x) for x in ["all.cds", "filtered.cds"] ]
        
        # Act
        with contextlib.redirect_stdout(io.StringIO()):
            concatenate_sequences(fastaFiles, outputs[0])
            concatenate_sequences(fastaFiles, outputs[1], self.CHIMERAS)
        
        # Assert
        with open(outputs[0], "r") as fileIn:
            self.assertEqual(fileIn.read().count(">"), 4)
        with open(outputs[1], "r") as fileIn:
            self.assertEqual(fileIn.read(), ">annotations1::seq1 description\nAAA\nCCC\n>transcriptome1::seq2\nGGG\nTTT\n")

class TestOutdatedFiles(unittest.TestCase):
    def _make(self, fileName, age):
        os.makedirs(os.path.dirname(fileName), exist_ok=True)
        for suffix in ["", ".ok"]:
            open(fileName + suffix, "w").close()
            os.utime(fileName + suffix, (1e9 - age, 1e9 - age))
    
    def test_raise_if_outdated(self):
        cleanup_working_directory()
        old, new, missing = ( os.path.join(workDir, x) for x in ["old", "new", "missing"] )
        self._make(old, 100)
        self._make(new, 0)
        
        raise_if_outdated(new, old)
        raise_if_outdated(new, new)
        raise_if_outdated(missing, new)
        with self.assertRaises(FileExistsError):
            raise_if_outdated(old, new)
    
    def test_locate_results(self):
        "Filtered results should be used if they exist, but only if they were made from the current clusters"
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        raw = os.path.join(locations.analysisDir, locations.clusterFile)
        filtered = os.path.join(locations.filterDir, locations.filteredClusterFile)
        def locate():
            with contextlib.redirect_stdout(io.StringIO()):
                return _locate_raw_or_filtered_results(locations)
        
        # Act & Assert
        self._make(os.path.join(locations.analysisDir, "run_379df7a68ec7f39d3f02", locations.clusterFile), 0)
        with self.assertRaises(FileNotFoundError):
            locate() # only has results from an older version of BINge
        
        self._make(raw, 100)
        self.assertEqual(locate(), raw)
        self._make(filtered, 50)
        self.assertEqual(locate(), filtered)
        self._make(raw, 0)
        with self.assertRaises(FileExistsError):
            locate()
        
        self._make(filtered, 0)
        os.unlink(filtered + ".ok")
        with self.assertRaises(FileNotFoundError):
            locate()
    
    def test_salmon_chimera_warning(self):
        cleanup_working_directory()
        locations = Locations(workDir)
        for directory in [locations.analysisDir, locations.salmonDir]:
            os.makedirs(directory)
        def warns():
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                _warn_if_salmon_outdated(locations)
            return "WARNING" in output.getvalue()
        
        self.assertFalse(warns())
        write_chimeras(os.path.join(locations.analysisDir, locations.chimeraFile), {("annotations1", "seq1")})
        self.assertTrue(warns())
        write_chimeras(os.path.join(locations.salmonDir, locations.salmonChimeraFile), {("annotations1", "seq1")})
        self.assertFalse(warns())

class TestJoinUnbinned(unittest.TestCase):
    @staticmethod
    def _mutate(seq, every):
        "Substitutes one in this many bases"
        return "".join( "ACGT"[("ACGT".index(b) + 1) % 4] if i % every == every - 1 else b for i, b in enumerate(seq) )
    
    def _search(self, sequences, unbinned, binned):
        mmseqs = shutil.which("mmseqs")
        if mmseqs == None:
            self.skipTest("MMseqs2 is not installed")
        cleanup_working_directory()
        for prefix, seqs in sequences.items():
            with open(os.path.join(workDir, f"{prefix}.cds"), "w") as fileOut:
                fileOut.write("".join( f">{seqID}\n{seq}\n" for seqID, seq in seqs.items() ))
        records = FastaCollection([ os.path.join(workDir, f"{prefix}.cds") for prefix in sequences ])
        before = set(os.listdir(workDir))
        with contextlib.redirect_stdout(io.StringIO()):
            result = search_binned_sequences(unbinned, binned, records, os.path.dirname(mmseqs), 1,
                                             os.path.join(workDir, "mmseqs_tmp"), workDir)
        self.assertEqual(set(os.listdir(workDir)) - before, {"mmseqs_tmp"}, "Temporary files should be cleaned up")
        return result
    
    def test_unbinned_sequences(self):
        # Arrange
        random.seed(1)
        gene1, gene2, gene3 = ( "".join(random.choices("ACGT", k=900)) for _ in range(3) )
        relative, distant = self._mutate(gene1, 20), self._mutate(gene2, 10) # 95% and 90% identity
        sequences = {
            "annotations1": {"g1": gene1, "g1_short": gene1[:300], "g2": gene2},
            "transcriptome1": {"relative": relative, "relative_b": relative[:600], "distant": distant, "novel": gene3,
                               "partial": gene1[:300] + gene3, # only 25% of this matches
                               "chimera": relative + distant}
        }
        binned = {4: {("annotations1", "g1"), ("annotations1", "g1_short")}, 7: {("annotations1", "g2")}}
        t = lambda *ids: [ ("transcriptome1", x) for x in ids ]
        
        # Act
        matches = self._search(sequences, set(t(*sequences["transcriptome1"])), binned)
        
        # Assert
        self.assertEqual({ x["cluster"] for x in matches[t("chimera")[0]] }, {4, 7})
        self.assertNotIn(t("novel")[0], matches)
        
        self.assertEqual(find_unbinned_chimeras(matches, 85.0), set(t("chimera")))
        self.assertEqual(find_unbinned_chimeras(matches, 93.0), set(), "Second gene is not similar enough")
        
        unbinned = {0: t("relative", "relative_b"), 1: t("distant"), 2: t("novel"), 3: t("partial")}
        self.assertEqual(join_unbinned_clusters(unbinned, matches, 93.0), {0: 4})
        self.assertEqual(join_unbinned_clusters(unbinned, matches, 85.0), {0: 4, 1: 7})
        self.assertEqual(join_unbinned_clusters({0: t("relative", "distant", "novel")}, matches, 85.0), {},
                         "Should need at least half of the sequences to agree")
        self.assertEqual(join_unbinned_clusters({0: t("relative", "novel")}, matches, 85.0), {0: 4})
    
    def test_chimera_genes_must_be_separate(self):
        match = lambda cluster, start, end, clusterCoverage=0.9: {"cluster": cluster, "identity": 99.0, "start": start,
                                                                 "end": end, "coverage": 0.5, "clusterCoverage": clusterCoverage}
        isChimera = lambda *x: find_unbinned_chimeras({"seq": list(x)}, 95.0) == {"seq"}
        self.assertTrue(isChimera(match(1, 1, 500), match(2, 501, 900)))
        self.assertTrue(isChimera(match(1, 1, 500), match(3, 10, 490), match(2, 501, 900)))
        self.assertFalse(isChimera(match(1, 1, 500), match(2, 400, 900)), "Matches overlap")
        self.assertFalse(isChimera(match(1, 1, 500), match(2, 501, 900, 0.4)), "Doesn't contain most of the second gene")
    
    def test_nothing_to_search(self):
        self.assertEqual(search_binned_sequences(set(), {0: {("a", "b")}}, None, None, 1, None, None), {})
        self.assertEqual(search_binned_sequences({("a", "b")}, {}, None, None, 1, None, None), {})
        self.assertEqual(join_unbinned_clusters({0: [("a", "b")]}, {}, 90.0), {})

class TestOrthologs(unittest.TestCase):
    @staticmethod
    def _mutate(seq, every, offset=0):
        "Substitutes one in this many amino acids"
        letters = "ACDEFGHIKLMNPQRSTVWY"
        return "".join( letters[(letters.index(x) + 7) % 20] if i % every == offset else x for i, x in enumerate(seq) )
    
    def test_get_genomes(self):
        # Arrange
        placementsList = []
        for names in [["a", "b"], ["b", "b"], ["c"]]:
            placements = GenomePlacements()
            for name in names:
                placements.add(("annotations1", name), "chr1", "+", [(1, 10)])
            placements.finalise()
            placementsList.append(placements)
        
        # Act
        placedGenomes = get_placed_genomes(placementsList)
        clusterGenomes = get_cluster_genomes({0: {("annotations1", "a"), ("annotations1", "c")}, 5: {("annotations1", "b")},
                                              6: {("annotations1", "unplaced")}}, placedGenomes)
        
        # Assert
        self.assertEqual({ seqID: x for (_, seqID), x in placedGenomes.items() }, {"a": 0b001, "b": 0b011, "c": 0b100})
        self.assertEqual(clusterGenomes, {0: 0b101, 5: 0b011, 6: 0})
    
    def test_join_orthologous_clusters(self):
        join = join_orthologous_clusters
        self.assertEqual(join({0: 1, 1: 2}, {(0, 1): 50}), {1: 0})
        self.assertEqual(join({0: 1, 1: 1}, {(0, 1): 50}), {}, "Shouldn't join if they were both placed on a genome")
        self.assertEqual(join({0: 1, 1: 3}, {(0, 1): 50}), {})
        self.assertEqual(join({0: 1, 1: 2, 2: 4}, {(0, 2): 50, (1, 2): 90}), {1: 0, 2: 0}, "Should follow a chain of joins")
        self.assertEqual(join({0: 1, 1: 2, 2: 2}, {(0, 1): 50, (0, 2): 90}), {2: 0}, "Should prioritise the most similar")
        self.assertEqual(join({0: 1, 1: 2, 2: 1}, {(0, 1): 90, (1, 2): 50}), {1: 0},
                         "Clusters 0 and 2 are on the same genome, and can't be joined through cluster 1")
        self.assertEqual(join({0: 0, 1: 0, 2: 7}, {(0, 2): 90, (1, 2): 80}), {1: 0, 2: 0}, "Clusters that weren't placed can join any")
        self.assertEqual(join({}, {}), {})
    
    def _find(self, clusters, clusterGenomes, proteins):
        "clusters have values of (input file, sequence ID) tuples, and proteins has the sequence for each ID"
        mmseqs = shutil.which("mmseqs")
        if mmseqs == None:
            self.skipTest("MMseqs2 is not installed")
        cleanup_working_directory()
        fastaFiles = {}
        for prefix, seqID in sorted(set().union(*clusters.values())):
            fastaFiles.setdefault(prefix, []).append(f">{seqID}\n{proteins[seqID]}\n")
        for prefix, entries in fastaFiles.items():
            with open(os.path.join(workDir, f"{prefix}.aa"), "w") as fileOut:
                fileOut.write("".join(entries))
        records = FastaCollection([ os.path.join(workDir, f"{prefix}.aa") for prefix in fastaFiles ])
        before = set(os.listdir(workDir))
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            result = find_orthologous_clusters(clusters, clusterGenomes, records, os.path.dirname(mmseqs), 1,
                                               os.path.join(workDir, "mmseqs_tmp"), workDir)
        self.assertEqual(set(os.listdir(workDir)) - before - {"mmseqs_tmp"}, set(), "Temporary files should be cleaned up")
        return set(result), output.getvalue().count("searching for orthologs")
    
    def test_find_orthologous_clusters(self):
        # Arrange
        random.seed(8)
        gene1, gene2, gene3 = ( "M" + "".join(random.choices("ACDEFGHIKLMNPQRSTVWY", k=300)) for _ in range(3) )
        proteins = {
            "human1": gene1, "human1_paralog": self._mutate(gene1, 3), "human2": gene2,
            "mouse1": self._mutate(gene1, 4), "mouse1_short": gene1[:50], "mouse2": self._mutate(gene2, 4), "mouse3": gene3,
            "mouse_partial": gene2[:100] + "".join(random.choices("ACDEFGHIKLMNPQRSTVWY", k=300))
        }
        h = lambda x: ("annotations1", f"human{x}")
        m = lambda x: ("annotations2", f"mouse{x}")
        
        # Act & Assert
        clusters = {0: {h("1")}, 1: {h("1_paralog")}, 2: {h("2")}, 3: {m("1"), m("1_short")}, 4: {m("2")}, 5: {m("3")}}
        apart = {0: 1, 1: 1, 2: 1, 3: 2, 4: 2, 5: 2}
        self.assertEqual(self._find(clusters, apart, proteins), ({(0, 3), (2, 4)}, 1), "Paralog and unrelated gene should not match")
        
        "A sequence which matches only part of another isn't an ortholog"
        self.assertEqual(self._find({0: {h("2")}, 1: {m("_partial")}}, {0: 1, 1: 2}, proteins)[0], set())
        
        "The best match is already in the same cluster"
        self.assertEqual(self._find({0: {h("1"), m("1")}, 1: {h("1_paralog")}}, {0: 0, 1: 0}, proteins)[0], set())
        
        "There's no need to search if clusters are on every genome, unless they match one that is on none"
        self.assertEqual(self._find(clusters, { x: 3 for x in clusters }, proteins), (set(), 0))
        self.assertEqual(self._find(clusters, {**{ x: 3 for x in clusters }, 3: 0}, proteins), ({(0, 3)}, 2))
        
        "Orthologs can't be found within one file"
        self.assertEqual(self._find({0: {h("1")}, 1: {h("1_paralog")}}, {0: 0, 1: 0}, proteins), (set(), 0))

class TestBINge_Results(unittest.TestCase):
    def test_parse(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        trueBinnedIDs = [("annotations1", f"g{i}") for i in range(1, 8)] # g1 through g7
        trueUnbinnedIDs = [("transcriptome1", f"g{i}") for i in range(8, 11)] # g8 through g10
        
        # Act
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        binnedIDs = [ v for values in bingeResults.binned.values() for v in values]
        unbinnedIDs = [ v for values in bingeResults.unbinned.values() for v in values]
        
        # Assert
        self.assertEqual(len(bingeResults.binned), 5, "Should have five binned clusters")
        self.assertEqual(len(bingeResults.unbinned), 2, "Should have two binned clusters")
        self.assertEqual(binnedIDs, trueBinnedIDs, f"Binned IDs should be {trueBinnedIDs}, not {binnedIDs}")
        self.assertEqual(unbinnedIDs, trueUnbinnedIDs, f"Unbinned IDs should be {trueUnbinnedIDs}, not {unbinnedIDs}")
    
    def test_set_1(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        
        # Act
        bingeResults2 = BINge_Results()
        bingeResults2.binned = bingeResults.binned
        bingeResults2.unbinned = bingeResults.unbinned
        
        # Assert
        self.assertEqual(bingeResults.binned, bingeResults2.binned, "Binned .parse should be equal to set data")
        self.assertEqual(bingeResults.unbinned, bingeResults2.unbinned, "Unbinned .parse should be equal to set data")
    
    def test_set_2(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        
        binnedClusters = {0: [('annotations1', 'g1')], 1: [('annotations1', 'g2')], 2: [('annotations1', 'g3')],
                          3: [('annotations1', 'g4'), ('annotations1', 'g5')],
                          4: [('annotations1', 'g6'), ('annotations1', 'g7')]}
        unbinnedClusters = {0: [('transcriptome1', 'g8'), ('transcriptome1', 'g9')], 1: [('transcriptome1', 'g10')]}
        
        # Act
        bingeResults2 = BINge_Results()
        bingeResults2.binned = binnedClusters
        bingeResults2.unbinned = bingeResults2.update_unbinned_ids(unbinnedClusters)
        
        # Assert
        self.assertEqual(bingeResults.binned, bingeResults2.binned, "Binned .parse should be equal to set data")
        self.assertEqual(bingeResults.unbinned, bingeResults2.unbinned, "Unbinned .parse should be equal to set data")
    
    def test_filter(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        
        binnedClusterKeys = [1,2,3,4,5]
        unbinnedClusterKeys = [6]
        toRemove = [0, 6] # 0: ['g1'] and 6: ['g10'] should be removed
        
        # Act
        bingeResults.filter(toRemove)
        
        # Assert
        self.assertEqual(len(bingeResults.binned), 4, "Should have four binned clusters")
        self.assertEqual(len(bingeResults.unbinned), 1, "Should have one binned cluster")
    
    def test_iterate(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        
        trueClusterIDs = list(range(0, 7)) # [0,1,2,3,4,5,6,]
        trueSeqKeys = [("annotations1" if i < 8 else "transcriptome1", f"g{i}") for i in range(1, 11)] # g1 through g10
        
        # Act
        foundClusterIDs = []
        foundSeqKeys = []
        for clusterID, seqKeys in bingeResults:
            foundClusterIDs.append(int(clusterID))
            foundSeqKeys.extend(seqKeys)
        
        # Assert
        self.assertEqual(foundClusterIDs, trueClusterIDs, f"Cluster IDs should be {trueClusterIDs}, not {foundClusterIDs}")
        self.assertEqual(foundSeqKeys, trueSeqKeys, f"Sequence IDs should be {trueSeqKeys}, not {foundSeqKeys}")
    
    def test_write(self):
        # Arrange
        resultFile = os.path.join(dataDir, "clustering_result_1.tsv")
        bingeResults = BINge_Results()
        bingeResults.parse(resultFile)
        
        tmpFile = os.path.join(dataDir, "TestBINge_Results.test_write.tsv")
        
        # Act
        bingeResults.write(tmpFile)
        bingeResults2 = BINge_Results()
        bingeResults2.parse(tmpFile)
        
        # Assert
        self.assertEqual(bingeResults.binned, bingeResults2.binned, "Binned .write should be equal to .parse data")
        self.assertEqual(bingeResults.unbinned, bingeResults2.unbinned, "Unbinned .write should be equal to .parse data")

    def test_write_shared_ids(self):
        'The same sequence ID from different files should survive a write and parse as distinct sequences'
        # Arrange
        bingeResults = BINge_Results()
        bingeResults.binned = {0: {("annotations1", "gene1"), ("annotations2", "gene1")}}
        bingeResults.unbinned = bingeResults.update_unbinned_ids({0: [("transcriptome1", "gene1")]})

        os.makedirs(workDir, exist_ok=True)
        tmpFile = os.path.join(workDir, "TestBINge_Results.test_write_shared_ids.tsv")

        # Act
        bingeResults.write(tmpFile)
        bingeResults2 = BINge_Results()
        bingeResults2.parse(tmpFile)

        # Assert
        self.assertEqual(set(bingeResults2.binned[0]), {("annotations1", "gene1"), ("annotations2", "gene1")},
                         "Both files' 'gene1' should be retained in the binned cluster")
        self.assertEqual(bingeResults2.unbinned[1], [("transcriptome1", "gene1")],
                         "The unbinned 'gene1' should be retained separately")

    def test_parse_legacy(self):
        'A results file lacking the sequence_file column should raise an informative error'
        # Arrange
        os.makedirs(workDir, exist_ok=True)
        tmpFile = os.path.join(workDir, "TestBINge_Results.test_parse_legacy.tsv")
        with open(tmpFile, "w") as fileOut:
            fileOut.write("#BINge clustering information file\ncluster_num\tsequence_id\tcluster_type\n0\tg1\tbinned\n")

        # Act & Assert
        with self.assertRaises(ValueError):
            BINge_Results().parse(tmpFile)

class TestSequenceKeys(unittest.TestCase):
    def test_namespaced_roundtrip(self):
        'Namespaced IDs should convert back to their original key, even when the seqID contains the separator'
        # Arrange
        seqKeys = [("transcriptome1", "TRINITY_DN1_c0_g1_i1"), ("annotations2", "Gene.1::TRINITY_DN1::g.1")]

        # Act
        roundtripped = [ str_to_key(key_to_str(seqKey)) for seqKey in seqKeys ]

        # Assert
        self.assertEqual(roundtripped, seqKeys, "Sequence keys should survive conversion to and from strings")

    def test_fasta_collection_shared_ids(self):
        'A FastaCollection should keep identical IDs from different files separate'
        # Arrange
        targetGenomes, annotatedGenomes, transcriptomes, locations = setup_working_directory()
        genomeCDS = targetGenomes[0].cds # genome1 and annotations1 are extracted from the same GFF3
        annotCDS = annotatedGenomes[0].cds

        # Act
        records = FastaCollection([genomeCDS, annotCDS])
        seqKeys = list(records)

        # Assert
        self.assertIn(("genome1", "genome1.1.mrna"), seqKeys, "Should contain genome1's genome1.1.mrna")
        self.assertIn(("annotations1", "genome1.1.mrna"), seqKeys, "Should contain annotations1's genome1.1.mrna")
        self.assertEqual(str(records[("genome1", "genome1.1.mrna")]), str(records[("annotations1", "genome1.1.mrna")]),
                         "Both keys should retrieve their own (identical) sequence")
        self.assertNotIn(("transcriptome1", "genome1.1.mrna"), records, "Unknown files should not be found")

class TestEvaluation(unittest.TestCase):
    HEADER = "#BINge clustering information file\ncluster_num\tsequence_id\tcluster_type"
    
    def _write(self, name, text):
        os.makedirs(workDir, exist_ok=True)
        tmpFile = os.path.join(workDir, f"TestEvaluation.{name}")
        with open(tmpFile, "w") as fileOut:
            fileOut.write(text)
        return tmpFile
    
    def test_binge_formats(self):
        'Old and new BINge formats should be parsed equivalently'
        # Arrange
        rows = ["0\tg1\tbinned", "0\tg2\tbinned", "1\tg3\tunbinned", "2\tother\tunbinned"]
        oldFile = self._write("old.tsv", "\n".join([self.HEADER] + rows))
        newFile = self._write("new.tsv", "\n".join([self.HEADER + "\tsequence_file"] +
                                                  [ f"{row}\tannotations1" for row in rows ]))
        
        # Act
        oldResult = parse_binge_clusters(oldFile, {"g1", "g2", "g3"})
        newResult = parse_binge_clusters(newFile, {"g1", "g2", "g3"})
        
        # Assert
        self.assertEqual(oldResult, ({"g1": 0, "g2": 0, "g3": 1}, 1), "Should find 3 sequences and drop 1")
        self.assertEqual(oldResult, newResult, "Formats should give the same result")
        with self.assertRaises(ValueError):
            parse_binge_clusters(oldFile, {"g1"}, ["annotations1"]) # not possible with the old format
    
    def test_binge_shared_ids(self):
        'IDs shared by files should only be an error if their clusters differ'
        # Arrange
        tmpFile = self._write("shared.tsv", self.HEADER + "\tsequence_file\n" +
                              "0\tg1\tbinned\tannotations1\n0\tg1\tbinned\tgenome1\n" +
                              "1\tg2\tbinned\tannotations1\n2\tg2\tbinned\tgenome1\n")
        
        # Act & Assert
        self.assertEqual(parse_binge_clusters(tmpFile, {"g1"})[0], {"g1": 0})
        with self.assertRaises(ValueError):
            parse_binge_clusters(tmpFile, {"g1", "g2"})
        self.assertEqual(parse_binge_clusters(tmpFile, {"g1", "g2"}, ["genome1"])[0], {"g1": 0, "g2": 2})
        with self.assertRaises(ValueError):
            parse_binge_clusters(tmpFile, {"g1", "g2"}, ["genome2"])
    
    def test_gff3_gene_clusters(self):
        'The lightweight GFF3 parser should find the same genes as GFF3Graph, even if misnamed as not gzipped'
        for name in ["genome1.gff3", "gmap_bad.gff3", "gmap_chimer.gff3"]:
            # Arrange
            gff3File = os.path.join(dataDir, name)
            graphObj = GFF3Graph(gff3File)
            genes = [ graphObj[geneID] for geneID in graphObj.ftypes["gene"] ]
            expected = sorted( sorted(m.ID for m in gene.mRNA) for gene in genes if hasattr(gene, "mRNA") )
            
            gzFile = self._write(name, "")
            with open(gff3File, "rb") as fileIn, gzip.open(gzFile, "wb") as fileOut:
                fileOut.write(fileIn.read())
            
            for inputFile in [gff3File, gzFile]:
                # Act
                trueDict, numGeneClusters, _ = parse_gff3_gene_clusters(inputFile)
                clusters = {}
                for mrnaID, clustNum in trueDict.items():
                    clusters.setdefault(clustNum, []).append(mrnaID)
                
                # Assert
                self.assertEqual(sorted(map(sorted, clusters.values())), expected)
                self.assertEqual(numGeneClusters, len(expected))
    
    def test_scores_match_sklearn(self):
        'Scores should be the same as those from scikit-learn'
        try:
            from sklearn import metrics
        except ImportError:
            self.skipTest("scikit-learn is not installed")
        
        random.seed(0)
        for n, numTrue, numTest in [(10, 3, 4), (500, 200, 150), (500, 5, 300), (2000, 1200, 3), (300, 2, 2)]:
            # Arrange
            trueLabels = [ random.randrange(numTrue) for _ in range(n) ]
            testLabels = [ x if random.random() < 0.7 else random.randrange(numTest) for x in trueLabels ]
            
            # Act
            scores = score_clusters(trueLabels, testLabels)
            
            # Assert
            self.assertAlmostEqual(scores["RI"], metrics.rand_score(trueLabels, testLabels), places=9)
            self.assertAlmostEqual(scores["ARI"], metrics.adjusted_rand_score(trueLabels, testLabels), places=9)
            self.assertAlmostEqual(scores["NMI"], metrics.normalized_mutual_info_score(trueLabels, testLabels), places=9)
            self.assertAlmostEqual(scores["AMI"], metrics.adjusted_mutual_info_score(trueLabels, testLabels), places=9)
    
    def test_scores_edge_cases(self):
        self.assertEqual(set(score_clusters([0, 0, 1], [5, 5, 3]).values()), {1.0}, "Identical clusters are perfect")
        self.assertEqual(set(score_clusters([0, 1, 2], [2, 1, 0]).values()), {1.0}, "Identical singletons are perfect")
        self.assertEqual(score_clusters([0, 1, 2], [0, 0, 1])["AMI"], 0.0, "Singleton truth is uninformative")
        self.assertEqual(score_clusters([0, 0, 0], [0, 0, 1])["AMI"], 0.0, "Single cluster truth is uninformative")
    
    def test_parse_orthologs(self):
        'Genes should be grouped if they are connected by any chain of orthology relationships'
        # Arrange
        header = "#tax_id\tGeneID\trelationship\tOther_tax_id\tOther_GeneID\n"
        pairs = [(1, 10), (1, 20), (30, 20), (2, 11)]
        tmpFile = self._write("orthologs", header + "".join( f"9606\t{x}\tOrtholog\t7955\t{y}\n" for x, y in pairs ))
        
        # Act
        geneIDs, groups, numGroups = parse_orthologs(tmpFile)
        groupDict = dict(zip(geneIDs.tolist(), groups.tolist()))
        
        # Assert
        self.assertEqual(numGroups, 2)
        self.assertEqual(set(groupDict), {1, 2, 10, 11, 20, 30})
        self.assertEqual(len({ groupDict[x] for x in [1, 10, 20, 30] }), 1)
        self.assertEqual(groupDict[2], groupDict[11])
        self.assertNotEqual(groupDict[1], groupDict[2])

class TestReadSeparability(unittest.TestCase):
    def test_hash_reads(self):
        "Hashes should be the same only for identical reads, regardless of where they are in a sequence"
        random.seed(3)
        seq = "".join(random.choices("ACGT", k=300))
        self.assertEqual(len(hash_reads(seq.encode(), 50)), 251)
        part, moved = seq[100:200], f"GATTACA{seq[100:200].lower()}"
        self.assertEqual(set(hash_reads(part.encode(), 50)), set(hash_reads(seq.encode(), 50)) & set(hash_reads(moved.encode(), 50)),
                         "Should ignore position and case")
        self.assertEqual(len(hash_reads(seq[:49].encode(), 50)), 0, "Sequence is shorter than a read")
        self.assertEqual(len(hash_reads((seq[:60] + "N" + seq[60:120]).encode(), 50)), 22, "Should leave out reads with ambiguous bases")
        self.assertEqual(len(hash_reads(b"A" * 100, 50)), 1, "Should only count distinct reads")
    
    def test_shared_reads_match_simple_implementation(self):
        # Arrange
        random.seed(4)
        gene1, gene2, gene3, repeat = ( "".join(random.choices("ACGT", k=k)) for k in [300, 200, 250, 60] )
        sequences = {"g1.1": gene1, "g1.2": gene1[:200] + repeat, "g2.1": gene2 + repeat, "g3.1": gene3,
                     "g4.1": gene3[:240] + "A" * 10, "g5.1": "ACGT", "other": gene1}
        geneDict = {"g1.1": 0, "g1.2": 0, "g2.1": 1, "g3.1": 2, "g4.1": 3, "g5.1": 4}
        reads = [set() for _ in range(5)]
        for seqID, gene in geneDict.items():
            seq = sequences[seqID]
            reads[gene].update( seq[i:i+30] for i in range(len(seq) - 29) )
        expected = { (i, j): len(reads[i] & reads[j]) / min(len(reads[i]), len(reads[j]))
                     for i, j in combinations(range(5), 2) if reads[i] & reads[j] }
        self.assertEqual(set(expected), {(0, 1), (2, 3)})
        
        # Act
        geneI, geneJ, shared, numFound = find_shared_reads(((x, y.encode()) for x, y in sequences.items()), geneDict, 30)
        
        # Assert
        self.assertEqual(numFound, 6)
        self.assertEqual(dict(zip(zip(geneI.tolist(), geneJ.tolist()), shared.tolist())), expected)
        self.assertEqual(len(set(group_genes(5, geneI, geneJ, shared, 0.75))), 4, "Only genes 2 and 3 are inseparable")
        self.assertEqual(len(set(group_genes(5, geneI, geneJ, shared, 0.01))), 3)
    
    def test_no_shared_reads(self):
        geneI, geneJ, shared, _ = find_shared_reads([("a", b"ACGTACGTAC"), ("b", b"GGGGGCCCCC")], {"a": 0, "b": 1}, 5)
        self.assertEqual(len(shared), 0)
        self.assertEqual(len(set(group_genes(2, geneI, geneJ, shared, 0.75))), 2)
    
    def test_script(self):
        "Genes which can't be told apart should be expected to cluster together"
        # Arrange
        cleanup_working_directory()
        random.seed(6)
        seq = "".join(random.choices("ACGT", k=300))
        gff3File, fastaFile, clusterFile, outputFile = ( os.path.join(workDir, x) for x in ["a.gff3", "a.cds", "a.tsv", "a.txt"] )
        with open(gff3File, "w") as fileOut:
            for gene in ["g1", "g2", "g3"]:
                fileOut.write(f"chr1\tx\tgene\t1\t9\t.\t+\t.\tID={gene}\n")
                for mrna in ["a", "b"]:
                    fileOut.write(f"chr1\tx\tmRNA\t1\t9\t.\t+\t.\tID={gene}{mrna};Parent={gene}\n")
        with open(fastaFile, "w") as fileOut:
            fileOut.write("".join( f">{gene}{mrna}\n{seq if gene != 'g3' else seq[::-1]}\n" for gene in ["g1", "g2", "g3"] for mrna in "ab" ))
        results = BINge_Results()
        results.binned = {0: { ("annotations1", x) for x in ["g1a", "g1b", "g2a", "g2b"] }}
        results.write(clusterFile)
        
        # Act
        returncode, stdout, stderr = run_subprocess([PYTHON_EXE, os.path.join(baseDir, "utilities", "evaluate_read_separability.py"),
                                                     "-g", gff3File, "-f", fastaFile, "-c", clusterFile, "-p", "binge", "-o", outputFile])
        
        # Assert
        self.assertEqual((returncode, stderr), (0, ""))
        with open(outputFile, "r") as fileIn:
            output = dict( line.rstrip("\n").split("\t") for line in fileIn if "\t" in line )
        self.assertEqual(output["Number of genes after grouping those with shared reads"], "2")
        self.assertEqual(output["Number of genes missing from clusters"], "1")
        self.assertEqual(float(output["Adjusted Rand Index Score"]), 1.0)

class TestClusterFilter(unittest.TestCase):
    A, B, C = [ ("annotations1", x) for x in "abc" ]
    RECORDS = {A: "A" * 1000, B: "A" * 1000, C: "A" * 100}
    
    def test_1x_coverage(self):
        "Coverage should be combined for all sequences in a cluster"
        has1x = lambda countsDict: determine_if_1x_filter(countsDict, self.RECORDS, 100)
        self.assertTrue(has1x({self.A: [10]}))
        self.assertTrue(has1x({self.A: [5, 5]}), "Samples should be combined")
        self.assertFalse(has1x({self.A: [9]}))
        self.assertTrue(has1x({self.A: [5], self.B: [5]}), "Reads can be divided between isoforms")
        self.assertFalse(has1x({self.A: [4], self.B: [5]}))
        self.assertTrue(has1x({self.C: [1]}))
        self.assertFalse(has1x({}), "Salmon might not have reported on any sequences")
    
    def test_expressed(self):
        self.assertTrue(determine_if_expressed({self.A: [11]}, 10))
        self.assertFalse(determine_if_expressed({self.A: [10]}, 10))
        self.assertFalse(determine_if_expressed({self.A: [11, 0, 5]}, 10), "Should need two samples")
        self.assertTrue(determine_if_expressed({self.A: [11, 0, 11]}, 10))
        self.assertTrue(determine_if_expressed({self.A: [6, 6], self.B: [6, 6]}, 10), "Reads can be divided between isoforms")
        self.assertFalse(determine_if_expressed({}, 10))
    
    def _filter(self, unbinned, quants, blast={}, length=600):
        "Runs 'filter' for clusters containing sequences with these lengths; quants has one dictionary for each sample"
        # Arrange
        cleanup_working_directory()
        locations = Locations(workDir)
        make_working_directory(locations)
        os.makedirs(locations.blastDir)
        fasta = os.path.join(workDir, "input")
        for suffix in ["mrna", "cds", "aa"]:
            with open(f"{fasta}.{suffix}", "w") as fileOut:
                fileOut.write("".join( f">{seqID}\n{'A' * n}\n" for cluster in unbinned for seqID, n in cluster.items() ))
        transcriptome = Transcriptome(1, locations, mrnaFasta=f"{fasta}.mrna", cdsFasta=f"{fasta}.cds", protFasta=f"{fasta}.aa")
        transcriptome.extract_sequences(1) # translationTable==1; need to extract to set .ok flags
        inputs_to_json(locations, [], [], [transcriptome], False)
        
        results = BINge_Results()
        results.unbinned = { i: { ("transcriptome1", seqID) for seqID in cluster } for i, cluster in enumerate(unbinned) }
        clusterFile = os.path.join(locations.analysisDir, locations.clusterFile)
        results.write(clusterFile)
        open(clusterFile + ".ok", "w").close()
        write_chimeras(os.path.join(locations.analysisDir, locations.chimeraFile), set())
        
        blastFile = os.path.join(locations.blastDir, locations.blastFile)
        with open(blastFile, "w") as fileOut:
            fileOut.write("".join( f"transcriptome1::{seqID}\thit\t0.9\t100\t0\t0\t1\t100\t1\t100\t{evalue}\t200\n" for seqID, evalue in blast.items() ))
        open(blastFile + ".ok", "w").close()
        for i, quant in enumerate(quants):
            sampleDir = os.path.join(locations.salmonDir, f"sample{i}")
            os.makedirs(sampleDir)
            open(sampleDir + ".ok", "w").close()
            with open(os.path.join(sampleDir, "quant.sf"), "w") as fileOut:
                fileOut.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
                fileOut.write("".join( f"transcriptome1::{seqID}\t1\t1\t1\t{n}\n" for seqID, n in quant.items() ))
        
        # Act
        returncode, stdout, stderr = run_subprocess([PYTHON_EXE, os.path.join(baseDir, "BINge_post.py"), "filter", "-d", workDir, "--useSalmon",
                                                     "--readLength", "100", "--length", str(length)] + (["--useBLAST"] if blast else []))
        self.assertEqual((returncode, stderr), (0, ""))
        filtered = BINge_Results()
        filtered.parse(os.path.join(locations.filterDir, locations.filteredClusterFile))
        return sorted(filtered.unbinned)
    
    def test_filter_program(self):
        clusters = [{"a": 900}, {"b": 900}, {"c": 900, "d": 900}]
        self.assertEqual(self._filter(clusters, [{"a": 9, "b": 8, "c": 5, "d": 4}]), [0, 2],
                         "Isoforms should have their coverage combined")
        self.assertEqual(self._filter(clusters, [{"a": 0, "b": 0, "c": 0, "d": 0}], blast={"b": 1e-50}), [1],
                         "BLAST hits should be retained regardless of coverage")
    
    def test_sequences_missing_from_salmon(self):
        "Read counts should be compared to the length of the right sequence, even if salmon left some out"
        clusters = [{"short": 100, "very_long": 5000}, {"x": 900}]
        self.assertEqual(self._filter(clusters, [{"very_long": 10, "x": 9}]), [1], "10 reads can't cover 5000 bp")

class TestCommandLine(unittest.TestCase):
    def test_help_formatting(self):
        parser = argparse.ArgumentParser(prog="x", formatter_class=ParagraphHelpFormatter, description="""Intro which
        continues.
        
        1) first item
        which continues
        2) second item
        
        
        Note 1: a note""")
        helpText = parser.format_help()
        self.assertIn("Intro which continues.\n\n1) first item which continues\n2) second item\n\nNote 1: a note\n\noptions", helpText)
        with patch.dict(os.environ, {"COLUMNS": "30"}):
            self.assertIn("1) first item which\n   continues\n", parser.format_help())
        self.assertTrue(all( len(line) <= 79 for line in helpText.splitlines() ))
    
    def test_expected_errors(self):
        "Only errors that BINge raises on purpose should have their traceback hidden"
        def catch(function, *args):
            try:
                function(*args)
            except Exception as error:
                return is_expected_error(error)
            self.fail("Should have raised an error")
        
        self.assertTrue(catch(_locate_raw_or_filtered_results, Locations(baseDir)))
        self.assertTrue(catch(run_program, [sys.executable, "-c", "import sys; sys.exit(1)"], "test"))
        self.assertFalse(catch(open, "/does/not/exist"), "Unexpectedly missing file")
        self.assertFalse(catch(int, "x"))
        self.assertFalse(catch(lambda: {}["x"]))
    
    def test_error_messages(self):
        for program, args in [("BINge.py", ["cluster", "-d", "/does/not/exist"]), ("BINge_post.py", ["dge", "-d", "/does/not/exist"])]:
            returncode, _, stderr = run_subprocess([PYTHON_EXE, os.path.join(baseDir, program)] + args)
            self.assertEqual(returncode, 1)
            self.assertTrue(stderr.startswith("ERROR: "), stderr)
            self.assertNotIn("Traceback", stderr)
    
    def test_memory_warning(self):
        # Arrange
        cleanup_working_directory()
        genomes = []
        for i, length in enumerate([100000000, 3300000000]):
            with open(os.path.join(workDir, f"genome{i+1}.lengths.pkl"), "wb") as fileOut:
                pickle.dump({"chr1": length}, fileOut)
            genomes.append(SimpleNamespace(prefix=f"genome{i+1}", directory=workDir))
        def warning(*args):
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                warn_if_memory_limited(*args)
            return output.getvalue()
        
        # Act & Assert
        self.assertIn("'genome2' (3.3 Gb) is expected to need at least 23 GB", warning(genomes, 32))
        self.assertEqual(warning(genomes, 128), "")
        self.assertEqual(warning(genomes[:1], 8), "")
        warning(genomes) # should work with the computer's actual memory
    
    def test_summary(self):
        # Arrange
        cleanup_working_directory()
        gff3File = os.path.join(workDir, "a.gff3")
        with open(gff3File, "w") as fileOut:
            for gene in ["g1", "g2"]:
                fileOut.write(f"chr1\tx\tgene\t1\t9\t.\t+\t.\tID={gene}\n")
                for mrna in ["a", "b"]:
                    fileOut.write(f"chr1\tx\tmRNA\t1\t9\t.\t+\t.\tID={gene}{mrna};Parent={gene}\n")
        results = BINge_Results()
        results.binned = {0: {("annotations1", "g1a"), ("transcriptome1", "t1")}, 1: {("transcriptome1", "t2")}}
        results.unbinned = {2: [("transcriptome1", "t3")]}
        chimeras = {("annotations1", x) for x in ["g1b", "g2a", "g2b"]} | {("transcriptome1", "t4")}
        
        # Act
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            print_summary(results, chimeras, [SimpleNamespace(prefix="annotations1", gff3=gff3File), SimpleNamespace(prefix="genome1", gff3=None)], False)
        
        # Assert
        self.assertEqual([ int(line.split(": ")[1]) for line in output.getvalue().splitlines() ], [2, 3, 1, 1, 1, 4, 1])

class TestExternalPrograms(unittest.TestCase):
    'External program messages change between versions, so success should be judged by exit code alone'
    def test_success_with_stderr(self):
        run_program([sys.executable, "-c", "import sys; print('WARN: unfamiliar message', file=sys.stderr)"], "test")
    
    def test_failure_with_reassuring_stderr(self):
        'A program which fails after saying it is writing its results has still failed'
        code = "import sys; print('details'); print('writing results to x', file=sys.stderr); sys.exit(3)"
        with self.assertRaises(ExternalProgramError) as context:
            run_program([sys.executable, "-c", code], "salmon quant")
        for text in ["salmon quant", "exit code 3", "details", "writing results to x"]:
            self.assertIn(text, str(context.exception))
    
    def test_memory_hint(self):
        "Programs that are killed for using too much memory should have this explained"
        for code, expected in [("import os; os.kill(os.getpid(), 9)", True), ("import sys; print('[morecore] insufficient memory', file=sys.stderr); sys.exit(1)", True),
                               ("import sys; sys.exit(1)", False)]:
            with self.assertRaises(ExternalProgramError) as context:
                run_program([sys.executable, "-c", code], "test")
            self.assertEqual("ran out of memory" in str(context.exception), expected)
    
    def test_stdin_stdout(self):
        'Files should be passed through a program, including where locations contain spaces'
        # Arrange
        os.makedirs(workDir, exist_ok=True)
        inputFile = os.path.join(workDir, "TestExternalPrograms input.txt")
        outputFile = os.path.join(workDir, "TestExternalPrograms output.txt")
        with open(inputFile, "w") as fileOut:
            fileOut.write("acgt")
        
        # Act
        with open(inputFile, "rb") as fileIn:
            run_program([sys.executable, "-c", "import sys; print(sys.stdin.read().upper(), end='')"], "test",
                        stdin=fileIn, stdout=outputFile)
        
        # Assert
        with open(outputFile, "r") as fileIn:
            self.assertEqual(fileIn.read(), "ACGT")

if __name__ == '__main__':
    unittest.main()
