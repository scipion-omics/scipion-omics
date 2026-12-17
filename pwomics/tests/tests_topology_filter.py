"""Offline regression tests for the DeepTMHMM topology filtering protocol and its viewer."""

import os
import shlex
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols.proteomics.protocol_topology_filter import ProtTopologyFilter
from pwomics.utils.utilsProteome import (TOPOLOGY_CLASSES, classifyTmbedLabels,
                                        countTopologySegments, getFastaIds, iterThreeLine,
                                        iterTmbedPredictions, readStats, splitFastaChunks)
from pwomics.viewers.viewer_proteome_filters import (filterTableRows, plotFilterBarplot,
                                                    plotRetentionHeatmap, topologyClassLabel,
                                                    topologyClassRows)

FASTA = ('>P_TM1 two helix protein\nMKTAYIAKQRQISFVKSHFSRQ\n'
         '>P_GLOB cytoplasmic protein\nMGLSDGEWQQVLNVWGKVEAD\n'
         '>P_SPTM signal peptide and helix\nMKKLLPTAAAGLLLLAAQPAMA\n'
         '>P_BETA outer membrane barrel\nMKKTAIAIAVALAGFATVAQAA\n'
         '>P_TM2 one helix protein\nMSTNPKPQRKTKRNTNRRPQDV\n')

# Class and per-residue topology DeepTMHMM would report for each protein.
PREDICTIONS = {
    'P_TM1': ('TM', 'IIIMMMMMOOOMMMMMIIIIII'),
    'P_GLOB': ('GLOB', 'IIIIIIIIIIIIIIIIIIIII'),
    'P_SPTM': ('SP+TM', 'SSSSSOOOOMMMMMMIIIIIII'),
    'P_BETA': ('BETA', 'SSSSSPPPBBBBBBOOOBBBBB'),
    'P_TM2': ('TM', 'OOOOOMMMMMMMMIIIIIIIII'),
}


TMBED_LABELS = {
    'P_TM1': 'iiiHHHHHooohhhhhiiiiii',
    'P_GLOB': 'iiiiiiiiiiiiiiiiiiiii',
    'P_SPTM': 'SSSSSooooHHHHHHiiiiiii',
    'P_BETA': 'SSSSSiiiBBBBBBooobbbbb',
    'P_TM2': 'ooooohhhhhhhhiiiiiiiii',
}


def fakeTMbed(arguments):
    """Write the prediction file TMbed would write for a chunk (--out-format=4)."""
    arguments = shlex.split(arguments)
    chunk = arguments[arguments.index('-f') + 1]
    output = arguments[arguments.index('-p') + 1]
    os.makedirs(os.path.dirname(output), exist_ok=True)
    with open(output, 'w') as handle:
        for proteinId in getFastaIds(chunk):
            labels = TMBED_LABELS[proteinId]
            handle.write('>{}\n{}\n{}\n'.format(proteinId, 'A' * len(labels), labels))


def fakeDeepTMHMM(arguments, outputDir=None):
    """Write the DeepTMHMM outputs for a chunk, as predict.py would."""
    arguments = shlex.split(arguments)
    chunk = arguments[arguments.index('--fasta') + 1]
    if outputDir is None:
        outputDir = arguments[arguments.index('--output-dir') + 1]
    os.makedirs(outputDir, exist_ok=True)
    with open(os.path.join(outputDir, 'predicted_topologies.3line'), 'w') as handle:
        for proteinId in getFastaIds(chunk):
            tag, topology = PREDICTIONS[proteinId]
            handle.write('>{} | {}\n{}\n{}\n'.format(proteinId, tag, 'M' * len(topology), topology))
    with open(os.path.join(outputDir, 'TMRs.gff3'), 'w') as handle:
        handle.write('##gff-version 3\n//\n')


class TestTopologyHelpers(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.fasta = os.path.join(self.directory.name, 'protein.faa')
        with open(self.fasta, 'w') as handle:
            handle.write(FASTA)

    def testChunksKeepOrderSizeAndOnlyIdentifiers(self):
        chunks = splitFastaChunks(self.fasta, os.path.join(self.directory.name, 'chunks'), 2)
        self.assertEqual([os.path.basename(c) for c in chunks],
                         ['chunk_0.fasta', 'chunk_1.fasta', 'chunk_2.fasta'])
        self.assertEqual([getFastaIds(c) for c in chunks],
                         [['P_TM1', 'P_GLOB'], ['P_SPTM', 'P_BETA'], ['P_TM2']])
        with open(chunks[0]) as handle:
            self.assertEqual(handle.read(), '>P_TM1\nMKTAYIAKQRQISFVKSHFSRQ\n>P_GLOB\nMGLSDGEWQQVLNVWGKVEAD\n')
        with self.assertRaises(ValueError):
            splitFastaChunks(self.fasta, self.directory.name, 0)

    def testThreeLineParsingAndHelixCount(self):
        path = os.path.join(self.directory.name, 'topology.3line')
        with open(path, 'w') as handle:
            handle.write('>sp|P1|NAME | sp+tm\nMKV\nSMM\n\n>P2 | GLOB\nMKV\nIII\n')
        records = list(iterThreeLine(path))
        self.assertEqual([(r[0], r[1]) for r in records], [('sp|P1|NAME', 'SP+TM'), ('P2', 'GLOB')])
        self.assertEqual(countTopologySegments('IIMMMOOMMIMM'), 3)
        self.assertEqual(countTopologySegments('IIIOOO'), 0)
        with open(path, 'w') as handle:
            handle.write('>P1 | TM\nMKV\n')
        with self.assertRaisesRegex(ValueError, 'Malformed'):
            list(iterThreeLine(path))


class TestTmbedParsing(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = os.path.join(self.directory.name, 'topology.pred')

    def _write(self, content):
        with open(self.path, 'w') as handle:
            handle.write(content)

    def testClassesDerivedFromResidueLabels(self):
        # Helices win over strands and signal peptides, as DeepTMHMM reports them.
        self.assertEqual(classifyTmbedLabels('iiiHHHHHooo'), ('TM', 1))
        self.assertEqual(classifyTmbedLabels('SSSooHHHHiii'), ('SP+TM', 1))
        self.assertEqual(classifyTmbedLabels('iiiBBBBooobbbb'), ('BETA', 0))
        self.assertEqual(classifyTmbedLabels('SSSSSiiiii'), ('SP', 0))
        self.assertEqual(classifyTmbedLabels('iiiiiiiiii'), ('GLOB', 0))

    def testHelicesAreCountedPerSegmentAndOrientation(self):
        self.assertEqual(classifyTmbedLabels('HHHooohhhiiiHHH'), ('TM', 3))
        # A change of orientation with no loop between is still two helices.
        self.assertEqual(classifyTmbedLabels('iiHHhhii'), ('TM', 2))
        self.assertEqual(countTopologySegments('iiBBooBB', 'Bb'), 2)

    def testRecordsAreReadAndMismatchesRejected(self):
        self._write('>P1 some description\nMKV\niHi\n>P2\nMKVA\niiii\n')
        self.assertEqual([(r[0], r[2]) for r in iterTmbedPredictions(self.path)],
                         [('P1', 'iHi'), ('P2', 'iiii')])
        self._write('>P1\nMKVAA\niHi\n')
        with self.assertRaisesRegex(ValueError, 'labelled 3 residues of the 5'):
            list(iterTmbedPredictions(self.path))
        self._write('>P1\nMKV\n')
        with self.assertRaisesRegex(ValueError, 'Malformed TMbed record'):
            list(iterTmbedPredictions(self.path))


class TestTopologyFilter(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtTopologyFilter()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.protocol.chunkSize.set(2)

        self.proteinFile = os.path.join(self.directory.name, 'protein.faa')
        with open(self.proteinFile, 'w') as handle:
            handle.write(FASTA)
        self.inputProteomes = self._buildSet()
        self.addCleanup(self.inputProteomes.close)
        self.protocol.inputProteomes.set(self.inputProteomes)

    def _buildSet(self, proteinFile=None, accession='GCF_000000001.1', count=1):
        proteomes = SetOfProteomes().create(outputPath=self.directory.name,
                                            suffix=accession.replace('.', '_'))
        for i in range(count):
            proteome = Proteome()
            proteome.setScientificName('Example bacterium')
            proteome.setAccession(accession)
            proteome.setProteinFile(proteinFile or self.proteinFile)
            proteome.setGffFile('/data/genomic.gff')
            proteome.setProteinCount(5)
            proteome.setFilterStep('plasmid')
            proteomes.append(proteome)
        return proteomes

    @staticmethod
    def _fakeRun(protocol, args, condaDic, program, cwd=None, **kwargs):
        if program == 'tmbed':
            fakeTMbed(args)
        elif program == 'biolib':
            fakeDeepTMHMM(args, os.path.join(cwd, 'biolib_results'))
        else:
            fakeDeepTMHMM(args)

    def _predict(self):
        with patch('pwomics.protocols.proteomics.protocol_topology_filter.Plugin.runCondaCommand',
                   side_effect=self._fakeRun) as run:
            for proteome in self.protocol.inputProteomes.get().iterProteomes():
                self.protocol.predictStep(proteome.getObjId())
        return run

    def _run(self):
        self._predict()
        self.protocol.filterProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputProteomes']
        self.addCleanup(output.close)
        return output

    def testDefaultKeepsOnlyTmProteins(self):
        output = self._run()
        proteome = output.getProteomeById(1)
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_TM1', 'P_TM2'])
        self.assertEqual(proteome.getProteinCount(), 2)
        self.assertEqual(proteome.getFilterStep(), 'topology')
        self.assertEqual(proteome.getScientificName(), 'Example bacterium')
        self.assertEqual(proteome.getGffFile(), '/data/genomic.gff')

        stats = readStats(self.protocol._statsPath())[0]
        self.assertEqual((stats['total'], stats['kept'], stats['removed']), (5, 2, 3))
        self.assertEqual(stats['classCounts'], {'TM': 2, 'SP+TM': 1, 'GLOB': 1, 'BETA': 1})
        # Merged predictions cover every protein, chunk by chunk.
        topology = self.protocol.getTopologyFile(proteome)
        self.assertTrue(topology.endswith('topology.pred'))
        self.assertEqual([r[0] for r in iterTmbedPredictions(topology)],
                         ['P_TM1', 'P_GLOB', 'P_SPTM', 'P_BETA', 'P_TM2'])
        # TMbed writes no membrane-region GFF3, so none is left behind.
        self.assertFalse(os.path.exists(self.protocol.getTmrsFile(proteome)))

    def testOptionalClassesAndMinimumHelices(self):
        self.protocol.keepSPTM.set(True)
        self.protocol.keepBETA.set(True)
        self.protocol.minHelices.set(2)
        proteome = self._run().getProteomeById(1)
        # P_TM2 and P_SPTM have a single helix; the BETA barrel has no helices but is kept.
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_TM1', 'P_BETA'])

    def testTMbedCommand(self):
        with patch('pwomics.protocols.proteomics.protocol_topology_filter.Plugin.getTMbedModelDir',
                   return_value='/models/t5'):
            run = self._predict()
        arguments = shlex.split(run.call_args.args[1])
        self.assertEqual(arguments[0], 'predict')
        self.assertEqual(arguments[arguments.index('--out-format') + 1], '4')
        self.assertEqual(arguments[arguments.index('--model-dir') + 1], '/models/t5')
        self.assertIn('--no-use-gpu', arguments)
        self.assertEqual(run.call_args.args[3], 'tmbed')

    def testTMbedUsesTheGpuWhenAsked(self):
        self.protocol.useGpu.set(True)
        run = self._predict()
        self.assertIn('--use-gpu', shlex.split(run.call_args.args[1]))

    def testTMbedAndDeepTMHMMAgreeOnTheSameProteins(self):
        tmbed = getFastaIds(self._run().getProteomeById(1).getProteinFile())
        self.protocol.engine.set(self.protocol.ENGINE_DEEPTMHMM)
        with patch.object(ProtTopologyFilter, 'getPredictorDir', return_value='/opt/DeepTMHMM'):
            deeptmhmm = getFastaIds(self._run().getProteomeById(1).getProteinFile())
        self.assertEqual(tmbed, deeptmhmm)

    def testDeepTMHMMLocalCommandAndResume(self):
        self.protocol.engine.set(self.protocol.ENGINE_DEEPTMHMM)
        with patch.object(ProtTopologyFilter, 'getPredictorDir', return_value='/opt/DeepTMHMM'):
            run = self._predict()
        self.assertEqual(run.call_count, 3)
        args, kwargs = run.call_args
        self.assertIn('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 python predict.py', args[3])
        self.assertEqual(kwargs['cwd'], '/opt/DeepTMHMM')

        # A chunk without results is cleaned and repeated; finished chunks are not.
        proteome = self.inputProteomes.getProteomeById(1)
        lost = self.protocol._proteomeDir(proteome, 'predictions', 'chunk_1')
        os.remove(os.path.join(lost, 'predicted_topologies.3line'))
        with open(os.path.join(lost, 'partial.tmp'), 'w'):
            pass
        run = self._predict()
        self.assertEqual(run.call_count, 1)
        self.assertIn('chunk_1.fasta', run.call_args.args[1])
        self.assertFalse(os.path.exists(os.path.join(lost, 'partial.tmp')))

    def testBiolibResultsAreMovedIntoTheChunkFolder(self):
        self.protocol.engine.set(self.protocol.ENGINE_BIOLIB)
        run = self._predict()
        self.assertEqual(run.call_args.args[3], 'biolib')
        self.assertTrue(run.call_args.args[1].startswith('run DTU/DeepTMHMM --fasta '))
        chunk = self.protocol._proteomeDir(self.inputProteomes.getProteomeById(1), 'predictions', 'chunk_0')
        self.assertTrue(os.path.isfile(os.path.join(chunk, 'predicted_topologies.3line')))
        self.assertFalse(os.path.exists(os.path.join(chunk, 'biolib_results')))
        self.assertTrue(any('external server' in w for w in self.protocol._warnings()))

    def testFailedRunStopsAndMissingPredictionsAreReported(self):
        with patch('pwomics.protocols.proteomics.protocol_topology_filter.Plugin.runCondaCommand'):
            with self.assertRaisesRegex(RuntimeError, 'TMbed produced no tmbed.pred'):
                self.protocol.predictStep(self.inputProteomes.getProteomeById(1).getObjId())

        self._predict()
        proteome = self.inputProteomes.getProteomeById(1)
        topology = self.protocol.getTopologyFile(proteome)
        with open(topology) as handle:
            kept = handle.read().split('\n')[:-4]  # drop the last record (3 lines + newline)
        with open(topology, 'w') as handle:
            handle.write('\n'.join(kept) + '\n')
        self.protocol.filterProteomesStep()
        self.assertIn('no prediction for 1 of 5', readStats(self.protocol._statsPath())[0]['error'])
        with patch.object(self.protocol, '_defineOutputs') as define:
            with self.assertRaisesRegex(RuntimeError, 'No input kept'):
                self.protocol.createOutputStep()
            define.assert_not_called()

    def testOrganismWithoutMembraneProteinsIsExcluded(self):
        globular = os.path.join(self.directory.name, 'globular.faa')
        with open(globular, 'w') as handle:
            handle.write('>P_GLOB cytoplasmic\nMGLSDGEWQQVLNVWGKVEAD\n')
        proteomes = self._buildSet(proteinFile=globular, accession='GCF_000000002.1')
        self.addCleanup(proteomes.close)
        self.protocol.inputProteomes.set(proteomes)
        self._predict()
        self.protocol.filterProteomesStep()
        self.assertIn('No protein passed', readStats(self.protocol._statsPath())[0]['error'])
        self.assertFalse(os.path.exists(
            self.protocol._getExtraPath('GCF_000000002.1_transmembrane.faa')))

    def testValidation(self):
        # The default engine needs no licensed predictor, so it validates as it comes.
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.engine.set(self.protocol.ENGINE_BIOLIB)
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.engine.set(self.protocol.ENGINE_DEEPTMHMM)
        with patch.object(ProtTopologyFilter, 'getPredictorDir', return_value=''):
            self.assertTrue(any('DeepTMHMM was not found' in e for e in self.protocol._validate()))
        self.protocol.engine.set(self.protocol.ENGINE_TMBED)
        self.protocol.keepTM.set(False)
        self.assertTrue(any('at least one topology class' in e for e in self.protocol._validate()))
        self.protocol.keepTM.set(True)
        repeated = self._buildSet(accession='GCF_000000003.1', count=2)
        self.addCleanup(repeated.close)
        self.protocol.inputProteomes.set(repeated)
        self.assertTrue(any('share the name' in e for e in self.protocol._validate()))


class TestProteomeFilterViewerData(unittest.TestCase):
    ENTRIES = [
        dict(scientificName='Bug one', accession='GCF_1.1', name='GCF_1.1', total=10, kept=4,
             removed=6, percentageKept=40.0, classCounts={'TM': 4, 'GLOB': 6}, error=None),
        dict(scientificName='Bug two', accession='GCF_2.1', error='No protein passed'),
        dict(scientificName=None, accession='GCF_3.1', name='GCF_3.1', total=5, kept=5,
             removed=0, percentageKept=100.0, classCounts={'TM': 5, 'BETA': 0}, error=None),
    ]

    def testTableRowsIncludeErrors(self):
        rows = filterTableRows(self.ENTRIES)
        self.assertEqual(rows[0], ('Bug one (GCF_1.1)', 10, 4, 6, '40.00', ''))
        self.assertEqual(rows[1][0], 'Bug two (GCF_2.1)')
        self.assertEqual(rows[1][-1], 'No protein passed')
        self.assertEqual(rows[2][0], 'GCF_3.1')

    def testTopologyClassRowsSkipFailedOrganisms(self):
        classes, rows = topologyClassRows(self.ENTRIES)
        self.assertEqual(classes, ['TM', 'GLOB', 'BETA'])
        self.assertEqual(rows, [('Bug one (GCF_1.1)', 4, 6, 0), ('GCF_3.1', 5, 0, 0)])

    def testClassesAreNamedInFull(self):
        self.assertEqual(topologyClassLabel('TM'), 'Transmembrane (helix)')
        self.assertEqual(topologyClassLabel('SP+TM'), 'Transmembrane + signal peptide')
        self.assertEqual(topologyClassLabel('GLOB'), 'Globular (soluble)')
        # Every class the predictors report has a name.
        for name in TOPOLOGY_CLASSES:
            self.assertNotEqual(topologyClassLabel(name), name)
        # An unknown class is shown as it comes.
        self.assertEqual(topologyClassLabel('NEW'), 'NEW')

    def testPlotsOnlyFilteredOrganisms(self):
        figure, ax = plt.subplots()
        self.addCleanup(plt.close, figure)
        totalBars, keptBars = plotFilterBarplot(ax, self.ENTRIES)
        self.assertEqual([b.get_height() for b in totalBars], [10, 5])
        self.assertEqual([b.get_height() for b in keptBars], [4, 5])
        image = plotRetentionHeatmap(ax, self.ENTRIES)
        self.assertEqual(image.get_array().tolist(), [[40.0], [100.0]])
