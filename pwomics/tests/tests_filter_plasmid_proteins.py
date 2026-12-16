"""Offline regression tests for the plasmid protein filtering protocol."""

import os
import tempfile
import unittest
from unittest.mock import patch

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols.proteomics.protocol_filter_plasmid_proteins import ProtFilterPlasmidProteins
from pwomics.utils.utilsProteome import (countFastaRecords, getFastaIds, getPlasmidProteinIds,
                                        getPlasmidSeqIds, iterGffFeatures, mapProteinsToSeqIds,
                                        readStats)

CHROMOSOME = 'NC_000001.1'
PLASMID = 'NC_000002.1'

FASTA = ('>P_CHR1 chromosome protein\nMKTA\n'
         '>P_CHR2 another chromosome protein\nMGL\n'
         '>P_PLAS1 plasmid protein (plasmid)\nMAAT\n'
         '>P_SHARED shared protein\nMWW\n')


def buildGff(path, plasmidGenome='plasmid'):
    """Write a minimal NCBI-style GFF3 with one chromosome and one plasmid."""
    region = ('{seqId}\tRefSeq\tregion\t1\t1000\t.\t+\t.\t'
              'ID={seqId}:1..1000;gbkey=Src;genome={genome}\n')
    cds = ('{seqId}\tRefSeq\tCDS\t1\t99\t.\t+\t0\t'
           'ID=cds-{proteinId};gbkey=CDS;product=protein%2C putative;protein_id={proteinId}\n')

    with open(path, 'w', encoding='utf-8') as handle:
        handle.write('##gff-version 3\n')
        handle.write(region.format(seqId=CHROMOSOME, genome='chromosome'))
        handle.write(region.format(seqId=PLASMID, genome=plasmidGenome))
        for proteinId in ('P_CHR1', 'P_CHR2'):
            handle.write(cds.format(seqId=CHROMOSOME, proteinId=proteinId))
        handle.write(cds.format(seqId=PLASMID, proteinId='P_PLAS1'))
        # Encoded on both replicons, so it is not plasmid-borne.
        handle.write(cds.format(seqId=CHROMOSOME, proteinId='P_SHARED'))
        handle.write(cds.format(seqId=PLASMID, proteinId='P_SHARED'))


class TestProteomeGffParsing(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.gff = os.path.join(self.directory.name, 'genomic.gff')
        buildGff(self.gff)

    def testPlasmidRepliconsAndProteinMapping(self):
        self.assertEqual(getPlasmidSeqIds(self.gff), {PLASMID})
        proteins = mapProteinsToSeqIds(self.gff)
        self.assertEqual(proteins['P_CHR1'], {CHROMOSOME})
        self.assertEqual(proteins['P_SHARED'], {CHROMOSOME, PLASMID})

    def testOnlyPlasmidExclusiveProteinsAreReported(self):
        self.assertEqual(getPlasmidProteinIds(self.gff), {'P_PLAS1'})

    def testAssemblyWithoutPlasmidsDiscardsNothing(self):
        buildGff(self.gff, plasmidGenome='chromosome')
        self.assertEqual(getPlasmidSeqIds(self.gff), set())
        self.assertEqual(getPlasmidProteinIds(self.gff), set())

    def testAttributesArePercentDecoded(self):
        products = [attributes.get('product')
                    for _, _, attributes in iterGffFeatures(self.gff, ('CDS',))]
        self.assertEqual(products[0], 'protein, putative')


class TestFilterPlasmidProteins(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtFilterPlasmidProteins()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)

        self.inputDirectory = os.path.join(self.directory.name, 'input')
        os.makedirs(self.inputDirectory, exist_ok=True)

        self.proteinFile = os.path.join(self.inputDirectory, 'protein.faa')
        with open(self.proteinFile, 'w', encoding='utf-8') as handle:
            handle.write(FASTA)

        self.gffFile = os.path.join(self.inputDirectory, 'genomic.gff')
        buildGff(self.gffFile)

        self.inputProteomes = self._buildSet()
        self.addCleanup(self.inputProteomes.close)
        self.protocol.inputProteomes.set(self.inputProteomes)

    def _buildSet(self, proteinFile=None, gffFile=None, accession='GCF_000000001.1'):
        proteomes = SetOfProteomes().create(outputPath=self.directory.name,
                                            suffix=accession.replace('.', '_'))
        proteome = Proteome()
        proteome.setScientificName('Example bacterium')
        proteome.setAccession(accession)
        proteome.setAssembly('ASM1v1')
        proteome.setSource('RefSeq')
        proteome.setProteinFile(self.proteinFile if proteinFile is None else proteinFile)
        proteome.setGffFile(self.gffFile if gffFile is None else gffFile)
        proteome.setProteinCount(4)
        proteomes.append(proteome)
        return proteomes

    def _run(self):
        self.protocol.filterProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        return define.call_args.kwargs['outputProteomes']

    def testGffModeKeepsChromosomeAndSharedProteins(self):
        outputProteomes = self._run()
        try:
            self.assertEqual(outputProteomes.getSize(), 1)
            proteome = outputProteomes.getProteomeById(1)
            self.assertEqual(sorted(getFastaIds(proteome.getProteinFile())),
                             ['P_CHR1', 'P_CHR2', 'P_SHARED'])
            self.assertEqual(proteome.getProteinCount(), 3)
            self.assertEqual(proteome.getFilterStep(), 'plasmid')
            # Identity and annotation of the organism survive the filtering.
            self.assertEqual(proteome.getScientificName(), 'Example bacterium')
            self.assertEqual(proteome.getAccession(), 'GCF_000000001.1')
            self.assertEqual(proteome.getGffFile(), self.gffFile)
            # The input FASTA is never modified in place.
            self.assertNotEqual(proteome.getProteinFile(), self.proteinFile)
            self.assertEqual(countFastaRecords(self.proteinFile), 4)
        finally:
            outputProteomes.close()

        stats = readStats(self.protocol._getExtraPath('plasmid_stats.json'))
        self.assertEqual((stats[0]['total'], stats[0]['kept'], stats[0]['removed']), (4, 3, 1))
        self.assertEqual(stats[0]['percentageKept'], 75.0)
        self.assertEqual(stats[0]['plasmidReplicons'], 1)

    def testHeaderModeMatchesKeywordIgnoringCase(self):
        self.protocol.detectionMode.set(self.protocol.DETECT_HEADER)
        self.protocol.headerKeyword.set('(PLASMID)')
        outputProteomes = self._run()
        try:
            proteome = outputProteomes.getProteomeById(1)
            self.assertEqual(sorted(getFastaIds(proteome.getProteinFile())),
                             ['P_CHR1', 'P_CHR2', 'P_SHARED'])
        finally:
            outputProteomes.close()

    def testSequencesAreCopiedUnchanged(self):
        outputProteomes = self._run()
        try:
            with open(outputProteomes.getProteomeById(1).getProteinFile(), encoding='utf-8') as handle:
                content = handle.read()
        finally:
            outputProteomes.close()
        self.assertIn('>P_CHR1 chromosome protein\nMKTA\n', content)
        self.assertNotIn('MAAT', content)

    def testMissingFilesAreReportedAndAbortTheOutput(self):
        for proteinFile, gffFile in ((os.path.join(self.inputDirectory, 'absent.faa'), None),
                                     (None, os.path.join(self.inputDirectory, 'absent.gff'))):
            with self.subTest(proteinFile=proteinFile, gffFile=gffFile):
                proteomes = self._buildSet(proteinFile=proteinFile, gffFile=gffFile,
                                           accession='GCF_000000002.1')
                self.addCleanup(proteomes.close)
                self.protocol.inputProteomes.set(proteomes)
                self.protocol.filterProteomesStep()
                stats = readStats(self.protocol._getExtraPath('plasmid_stats.json'))
                self.assertIn('not found', stats[0]['error'])
                with patch.object(self.protocol, '_defineOutputs') as define:
                    with self.assertRaisesRegex(RuntimeError, 'No input kept'):
                        self.protocol.createOutputStep()
                    define.assert_not_called()

    def testFullyPlasmidProteomeIsExcluded(self):
        proteinFile = os.path.join(self.inputDirectory, 'only_plasmid.faa')
        with open(proteinFile, 'w', encoding='utf-8') as handle:
            handle.write('>P_PLAS1 plasmid protein\nMAAT\n')
        proteomes = self._buildSet(proteinFile=proteinFile, accession='GCF_000000003.1')
        self.addCleanup(proteomes.close)
        self.protocol.inputProteomes.set(proteomes)

        self.protocol.filterProteomesStep()
        stats = readStats(self.protocol._getExtraPath('plasmid_stats.json'))
        self.assertIn('Every protein was discarded', stats[0]['error'])
        # No empty FASTA is left behind for the downstream searches.
        self.assertFalse(os.path.exists(
            self.protocol._getExtraPath('GCF_000000003_1_chromosome.faa')))

    def testValidationRequiresAnnotationAndKeyword(self):
        self.assertEqual(self.protocol._validate(), [])

        self.protocol.detectionMode.set(self.protocol.DETECT_HEADER)
        self.protocol.headerKeyword.set('   ')
        self.assertTrue(self.protocol._validate())

        proteomes = self._buildSet(gffFile='', accession='GCF_000000004.1')
        self.addCleanup(proteomes.close)
        self.protocol.inputProteomes.set(proteomes)
        self.protocol.detectionMode.set(self.protocol.DETECT_GFF)
        errors = self.protocol._validate()
        self.assertTrue(any('no GFF3 annotation' in error for error in errors))

    def testProtocolRegistration(self):
        from pwem import Domain
        self.assertIs(Domain.getProtocols()['ProtFilterPlasmidProteins'],
                      ProtFilterPlasmidProteins)
