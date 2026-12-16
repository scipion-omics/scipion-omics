"""Tests for the shared input handling of the protein filtering protocols.

Every filter of the antimicrobial target workflow takes its proteins either
as a ``SetOfProteomes``, one item per organism, or as a plain
``SetOfSequences`` coming from any other protocol, and outputs sequences as
well as proteomes. These tests cover that common behaviour, so each
protocol can be used on its own and chained in any order.
"""

import os
import tempfile
import unittest
from unittest.mock import patch

from pwem.objects import Sequence, SetOfSequences
from pyworkflow.object import String

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols.proteomics.protocol_cluster_proteomes import ProtClusterProteomes
from pwomics.protocols.proteomics.protocol_eggnog_mapper import ProtEggNOGMapper
from pwomics.protocols.proteomics.protocol_filter_plasmid_proteins import ProtFilterPlasmidProteins
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin, safeName
from pwomics.protocols.proteomics.protocol_topology_filter import ProtTopologyFilter
from pwomics.utils.utilsProteome import (getFastaIds, iterFastaRecords, iterSequenceRecords,
                                        readStats)

# (id, residues, description, organism)
SEQUENCES = [
    ('P_CHR1', 'MKTA', 'chromosome protein', 'Escherichia coli'),
    ('P_PLAS1', 'MAAT', 'replication protein (plasmid)', 'Escherichia coli'),
    ('P_CHR2', 'MGLW', 'chromosome protein', 'Klebsiella pneumoniae'),
]


def buildSequences(directory, proteins=SEQUENCES, withOrganism=True, suffix='input'):
    """A SetOfSequences, optionally tagged with the organism as the filters do."""
    sequences = SetOfSequences().create(outputPath=directory, suffix=suffix)
    sequences.setObjLabel('Input proteins')
    for proteinId, residues, description, organism in proteins:
        sequence = Sequence(id=proteinId, name=proteinId, sequence=residues,
                            description=description, isAminoacids=True)
        if withOrganism:
            sequence._organism = String(organism)
        sequences.append(sequence)
    return sequences


class TestSequenceRecords(unittest.TestCase):
    """The FASTA records a set of sequences is exported to."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.sequences = buildSequences(self.directory.name)
        self.addCleanup(self.sequences.close)

    def testIdentifiersAndDescriptionsAreKept(self):
        records = list(iterSequenceRecords(self.sequences))
        self.assertEqual([header for header, _ in records],
                         ['P_CHR1 chromosome protein', 'P_PLAS1 replication protein (plasmid)',
                          'P_CHR2 chromosome protein'])
        self.assertEqual(records[0][1], ['MKTA\n'])

    def testBlanksInIdentifiersAreReplaced(self):
        # BLAST, CD-HIT and eggNOG-mapper all cut the identifier at the first blank.
        sequences = buildSequences(self.directory.name, proteins=[
            ('sp P0A6Y8 DNAK', 'MGKI', '', 'Escherichia coli')], suffix='blanks')
        self.addCleanup(sequences.close)
        self.assertEqual(list(iterSequenceRecords(sequences))[0][0], 'sp_P0A6Y8_DNAK')

    def testSequencesWithoutResiduesAreSkippedAndNamesNumbered(self):
        sequences = SetOfSequences().create(outputPath=self.directory.name, suffix='empty')
        self.addCleanup(sequences.close)
        sequences.append(Sequence(id=None, name=None, sequence='MKT', isAminoacids=True))
        sequences.append(Sequence(id='P_EMPTY', name='P_EMPTY', sequence='', isAminoacids=True))
        records = list(iterSequenceRecords(sequences, prefix='reference'))
        self.assertEqual([header for header, _ in records], ['reference_1'])


class TestProteomeInputMixin(unittest.TestCase):
    """The input abstraction itself, through one of the protocols using it."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtFilterPlasmidProteins()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)

    def _useSequences(self, **kwargs):
        sequences = buildSequences(self.directory.name, **kwargs)
        self.addCleanup(sequences.close)
        self.protocol.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)
        self.protocol.inputSequences.set(sequences)
        return sequences

    def testSequencesBecomeOneProteomeWithTheSetLabel(self):
        sequences = self._useSequences()
        self.assertFalse(self.protocol.usesProteomes())
        self.assertIs(self.protocol.getInputSet(), sequences)

        proteomes = self.protocol.getInputProteomes()
        self.assertEqual(len(proteomes), 1)
        self.assertEqual(proteomes[0].getScientificName(), 'Input proteins')
        self.assertEqual(proteomes[0].getProteinCount(), 3)
        # The path is known before the FASTA is written, which step insertion needs.
        self.assertEqual(proteomes[0].getProteinFile(), self.protocol.getSequencesFile())
        self.assertFalse(os.path.exists(proteomes[0].getProteinFile()))

        self.protocol.convertInputStep()
        self.assertEqual(getFastaIds(proteomes[0].getProteinFile()),
                         ['P_CHR1', 'P_PLAS1', 'P_CHR2'])

    def testProteomesAreUsedAsTheyAre(self):
        proteinFile = os.path.join(self.directory.name, 'protein.faa')
        with open(proteinFile, 'w', encoding='utf-8') as handle:
            handle.write('>P_CHR1\nMKTA\n')
        proteomes = SetOfProteomes().create(outputPath=self.directory.name, suffix='proteomes')
        self.addCleanup(proteomes.close)
        proteome = Proteome()
        proteome.setScientificName('Escherichia coli')
        proteome.setAccession('GCF_000000001.1')
        proteome.setProteinFile(proteinFile)
        proteomes.append(proteome)

        self.protocol.inputProteomes.set(proteomes)
        self.assertTrue(self.protocol.usesProteomes())
        self.assertEqual(self.protocol.getProteomeName(self.protocol.getInputProteomes()[0]),
                         'GCF_000000001.1')
        # With proteomes as input, the conversion step has nothing to do.
        self.protocol.convertInputStep()
        self.assertFalse(os.path.exists(self.protocol.getSequencesFile()))

    def testEmptyOrMissingInputIsRejected(self):
        self.assertEqual(self.protocol._validateInputProteins(),
                         ['Select the input set of proteomes.'])
        self.protocol.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)
        self.assertEqual(self.protocol._validateInputProteins(),
                         ['Select the input set of sequences.'])

        empty = SetOfSequences().create(outputPath=self.directory.name, suffix='void')
        self.addCleanup(empty.close)
        self.protocol.inputSequences.set(empty)
        self.assertEqual(self.protocol._validateInputProteins(),
                         ['The input set of sequences is empty.'])
        self.protocol.inputSequences.set(buildSequences(self.directory.name, suffix='full'))
        self.addCleanup(self.protocol.inputSequences.get().close)
        self.assertEqual(self.protocol._validateInputProteins(), [])

    def testSequencesAreNotSplitUnlessTheProtocolAsksFor(self):
        # The plasmid filter does not compare organisms, so the tagged organisms
        # are irrelevant to it and every protein goes into a single group.
        self._useSequences()
        self.assertEqual(self.protocol.getSequenceOrganisms(), [None])


class TestOrganismGrouping(unittest.TestCase):
    """A set of sequences split back into organisms, as the clustering needs."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtClusterProteomes()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.protocol.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)

    def _useSequences(self, **kwargs):
        sequences = buildSequences(self.directory.name, **kwargs)
        self.addCleanup(sequences.close)
        self.protocol.inputSequences.set(sequences)
        return sequences

    def testTaggedSequencesBecomeOneProteomePerOrganism(self):
        self._useSequences()
        self.assertEqual(self.protocol.getSequenceOrganisms(),
                         ['Escherichia coli', 'Klebsiella pneumoniae'])

        proteomes = self.protocol.getInputProteomes()
        self.assertEqual([proteome.getScientificName() for proteome in proteomes],
                         ['Escherichia coli', 'Klebsiella pneumoniae'])
        self.assertEqual([proteome.getObjId() for proteome in proteomes], [1, 2])

        self.protocol.convertInputStep()
        self.assertEqual(getFastaIds(proteomes[0].getProteinFile()), ['P_CHR1', 'P_PLAS1'])
        self.assertEqual(getFastaIds(proteomes[1].getProteinFile()), ['P_CHR2'])
        # Each organism is looked up by the id its steps were inserted with.
        self.assertEqual(self.protocol._getProteome(2).getScientificName(),
                         'Klebsiella pneumoniae')

    def testOrganismsNameTheirOwnFileSafely(self):
        self._useSequences(proteins=[('P1', 'MKT', '', 'Escherichia coli/K-12 (B)')])
        self.assertEqual(safeName('Escherichia coli/K-12 (B)'), 'Escherichia_coli_K-12_B_')
        fastaFile = self.protocol.getInputProteomes()[0].getProteinFile()
        self.assertEqual(os.path.basename(fastaFile), 'input_Escherichia_coli_K-12_B_.faa')
        self.protocol.convertInputStep()
        self.assertTrue(os.path.isfile(fastaFile))

    def testUntaggedSequencesCountAsOneOrganism(self):
        self._useSequences(withOrganism=False)
        self.assertEqual(self.protocol.getSequenceOrganisms(), [None])
        self.assertEqual(len(self.protocol.getInputProteomes()), 1)

        self.protocol.identity.set(0.9)
        self.protocol.minProteins.set(2)
        self.protocol.minOrganisms.set(5)
        errors = self.protocol._validate()
        self.assertTrue(any('carry no organism' in error for error in errors), errors)

        self.protocol.minOrganisms.set(1)
        self.assertEqual(self.protocol._validate(), [])

    def testMergedFastaKeepsTheOrganismPrefix(self):
        self._useSequences()
        self.protocol.convertInputStep()
        self.protocol.mergeStep()
        merged = self.protocol._getExtraPath('merged.faa')
        self.assertEqual(getFastaIds(merged),
                         ['Escherichia_coli|P_CHR1', 'Escherichia_coli|P_PLAS1',
                          'Klebsiella_pneumoniae|P_CHR2'])

    def testEmptySequenceSetIsReported(self):
        empty = SetOfSequences().create(outputPath=self.directory.name, suffix='void')
        self.addCleanup(empty.close)
        self.protocol.inputSequences.set(empty)
        with self.assertRaisesRegex(RuntimeError, 'no protein sequence'):
            self.protocol.convertInputStep()


class TestFilterOutputsFromSequences(unittest.TestCase):
    """A filter run on a set of sequences, end to end: the plasmid filter."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtFilterPlasmidProteins()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.sequences = buildSequences(self.directory.name)
        self.addCleanup(self.sequences.close)
        self.protocol.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)
        self.protocol.inputSequences.set(self.sequences)
        self.protocol.detectionMode.set(ProtFilterPlasmidProteins.DETECT_HEADER)
        self.protocol.headerKeyword.set('(plasmid)')

    def _run(self):
        self.protocol.convertInputStep()
        self.protocol.filterProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        outputs = define.call_args.kwargs
        for output in outputs.values():
            self.addCleanup(output.close)
        return outputs

    def testOnlySequencesAreOutputAndTheyCarryTheFilterStep(self):
        outputs = self._run()
        # No organism to carry forward, so no set of proteomes is produced.
        self.assertEqual(sorted(outputs), ['outputSequences'])

        output = outputs['outputSequences']
        self.assertEqual(output.getSize(), 2)
        kept = list(output.iterItems(iterate=False))
        self.assertEqual([sequence.getId() for sequence in kept], ['P_CHR1', 'P_CHR2'])
        self.assertEqual(kept[0].getSequence(), 'MKTA')
        self.assertEqual(kept[0].getDescription(), 'chromosome protein')
        self.assertEqual(str(kept[0]._filterStep), 'plasmid')
        # The organism of the whole set, since the input carried no proteome.
        self.assertEqual(str(kept[0]._organism), 'Input proteins')

    def testStatisticsAreWrittenAsForAnyOrganism(self):
        self._run()
        stats = readStats(self.protocol._statsPath())
        self.assertEqual(len(stats), 1)
        self.assertEqual((stats[0]['total'], stats[0]['kept'], stats[0]['removed']), (3, 2, 1))
        self.assertEqual(stats[0]['scientificName'], 'Input proteins')
        self.assertIsNone(stats[0]['error'])

    def testGffDetectionIsRejectedForSequences(self):
        self.protocol.detectionMode.set(ProtFilterPlasmidProteins.DETECT_GFF)
        errors = self.protocol._validate()
        self.assertTrue(any('carries no annotation' in error for error in errors), errors)

    def testSequenceOutputIsAlsoProducedFromProteomes(self):
        proteinFile = os.path.join(self.directory.name, 'protein.faa')
        with open(proteinFile, 'w', encoding='utf-8') as handle:
            handle.write('>P_CHR1 chromosome protein\nMKTA\n>P_PLAS1 a (plasmid) protein\nMAAT\n')
        proteomes = SetOfProteomes().create(outputPath=self.directory.name, suffix='proteomes')
        self.addCleanup(proteomes.close)
        proteome = Proteome()
        proteome.setScientificName('Escherichia coli')
        proteome.setAccession('GCF_000000001.1')
        proteome.setProteinFile(proteinFile)
        proteomes.append(proteome)

        self.protocol.inputType.set(ProteomeInputMixin.INPUT_PROTEOMES)
        self.protocol.inputProteomes.set(proteomes)
        outputs = self._run()

        self.assertEqual(sorted(outputs), ['outputProteomes', 'outputSequences'])
        sequence = list(outputs['outputSequences'].iterItems(iterate=False))[0]
        self.assertEqual(sequence.getId(), 'P_CHR1')
        self.assertEqual(str(sequence._organism), 'Escherichia coli')
        self.assertEqual(str(sequence._accession), 'GCF_000000001.1')
        self.assertEqual(outputs['outputProteomes'].getProteomeById(1).getFilterStep(), 'plasmid')


class TestTopologyFilterFromSequences(unittest.TestCase):
    """The topology filter taking sequences, with the prediction simulated."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtTopologyFilter()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.sequences = buildSequences(self.directory.name, proteins=[
            ('P_TM', 'MKTAW', 'a membrane protein', 'Escherichia coli'),
            ('P_GLOB', 'MGLWK', 'a globular protein', 'Escherichia coli')])
        self.addCleanup(self.sequences.close)
        self.protocol.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)
        self.protocol.inputSequences.set(self.sequences)

    def testOneProteomeIsPredictedAndFiltered(self):
        proteome = self.protocol.getInputProteomes()[0]
        self.protocol.convertInputStep()
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_TM', 'P_GLOB'])

        # TMbed labels: a membrane helix for the first protein, nothing for the second.
        topologyFile = self.protocol.getTopologyFile(proteome)
        os.makedirs(os.path.dirname(topologyFile), exist_ok=True)
        with open(topologyFile, 'w', encoding='utf-8') as handle:
            handle.write('>P_TM\nMKTAW\nHHHHH\n>P_GLOB\nMGLWK\n.....\n')

        self.protocol.filterProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        outputs = define.call_args.kwargs
        for output in outputs.values():
            self.addCleanup(output.close)

        self.assertEqual(sorted(outputs), ['outputSequences'])
        kept = list(outputs['outputSequences'].iterItems(iterate=False))
        self.assertEqual([sequence.getId() for sequence in kept], ['P_TM'])
        self.assertEqual(str(kept[0]._filterStep), 'topology')
        stats = readStats(self.protocol._statsPath())
        self.assertEqual(stats[0]['classCounts'], {'TM': 1, 'GLOB': 1})


class TestEggnogProteomeInput(unittest.TestCase):
    """eggNOG-mapper annotating whole proteomes instead of single sequences."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtEggNOGMapper()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)

        self.proteomes = SetOfProteomes().create(outputPath=self.directory.name, suffix='proteomes')
        self.addCleanup(self.proteomes.close)
        for accession, organism, fasta in (
                ('GCF_000000001.1', 'Escherichia coli', '>P_A dnaK protein\nMKTA\n'),
                ('GCF_000000002.1', 'Klebsiella pneumoniae', '>P_A dnaK protein\nMKTT\n')):
            proteinFile = os.path.join(self.directory.name, '{}.faa'.format(accession))
            with open(proteinFile, 'w', encoding='utf-8') as handle:
                handle.write(fasta)
            proteome = Proteome()
            proteome.setScientificName(organism)
            proteome.setAccession(accession)
            proteome.setProteinFile(proteinFile)
            self.proteomes.append(proteome)

        self.protocol.inputType.set(ProteomeInputMixin.INPUT_PROTEOMES)
        self.protocol.inputProteomes.set(self.proteomes)

    def testQueriesOfSeveralProteomesKeepTheOrganismPrefix(self):
        # The same protein id in two organisms would collide without the prefix.
        self.assertEqual(self.protocol._writeQueries(), 2)
        self.assertEqual(getFastaIds(self.protocol._queryFile()),
                         ['GCF_000000001.1|P_A', 'GCF_000000002.1|P_A'])

    def testAnnotationIsAttachedToTheProteinsOfEveryProteome(self):
        self.protocol._writeQueries()
        with open(self.protocol.getAnnotationsFile(), 'w', encoding='utf-8') as handle:
            handle.write('##\n#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\t'
                         'COG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\t'
                         'KEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\t'
                         'KEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\n')
            handle.write('GCF_000000001.1|P_A\t511145.b0014\t1e-100\t500.0\tCOG0443@1\t2|Bacteria\t'
                         'O\tchaperone DnaK\tdnaK\tGO:0005524\t-\tko:K04043\tko03018\t-\t-\t-\t-\t'
                         '-\t-\t-\tHSP70\n')

        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputSequences']
        self.addCleanup(output.close)

        proteins = list(output.iterItems(iterate=False))
        self.assertEqual([sequence.getId() for sequence in proteins],
                         ['GCF_000000001.1|P_A', 'GCF_000000002.1|P_A'])
        self.assertEqual([str(sequence._organism) for sequence in proteins],
                         ['Escherichia coli', 'Klebsiella pneumoniae'])
        self.assertEqual(str(proteins[0]._preferredName), 'dnaK')
        self.assertTrue(proteins[0]._eggnogAnnotated.get())
        # The unannotated protein is kept, with empty annotation.
        self.assertFalse(proteins[1]._eggnogAnnotated.get())
        self.assertEqual(str(proteins[1]._GOs), '')
        self.assertEqual(readStats(self.protocol._statsPath())['annotated'], 1)


class TestChainedProtocols(unittest.TestCase):
    """The sequences one filter outputs are a valid input for the next one."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

    def testFilterOutputFeedsTheClusteringGroupedByOrganism(self):
        first = ProtFilterPlasmidProteins()
        first.setWorkingDir(os.path.join(self.directory.name, 'first'))
        os.makedirs(first._getExtraPath(), exist_ok=True)

        proteomes = SetOfProteomes().create(outputPath=self.directory.name, suffix='proteomes')
        self.addCleanup(proteomes.close)
        for accession, organism in (('GCF_000000001.1', 'Escherichia coli'),
                                    ('GCF_000000002.1', 'Klebsiella pneumoniae')):
            proteinFile = os.path.join(self.directory.name, '{}.faa'.format(accession))
            with open(proteinFile, 'w', encoding='utf-8') as handle:
                handle.write('>P_DNAK dnaK\nMKTA\n>P_REP replication (plasmid)\nMAAT\n')
            proteome = Proteome()
            proteome.setScientificName(organism)
            proteome.setAccession(accession)
            proteome.setProteinFile(proteinFile)
            proteomes.append(proteome)

        first.inputProteomes.set(proteomes)
        first.detectionMode.set(ProtFilterPlasmidProteins.DETECT_HEADER)
        first.headerKeyword.set('(plasmid)')
        first.convertInputStep()
        first.filterProteomesStep()
        with patch.object(first, '_defineOutputs') as define, \
                patch.object(first, '_defineSourceRelation'):
            first.createOutputStep()
        filtered = define.call_args.kwargs['outputSequences']
        self.addCleanup(filtered.close)
        self.addCleanup(define.call_args.kwargs['outputProteomes'].close)

        # The organism travels with the sequences, so the clustering can still
        # tell the organisms apart when it is chained on the sequence output.
        second = ProtClusterProteomes()
        second.setWorkingDir(os.path.join(self.directory.name, 'second'))
        os.makedirs(second._getExtraPath(), exist_ok=True)
        second.inputType.set(ProteomeInputMixin.INPUT_SEQUENCES)
        second.inputSequences.set(filtered)
        self.assertEqual(second.getSequenceOrganisms(),
                         ['Escherichia coli', 'Klebsiella pneumoniae'])

        second.convertInputStep()
        second.mergeStep()
        self.assertEqual(getFastaIds(second._getExtraPath('merged.faa')),
                         ['Escherichia_coli|P_DNAK', 'Klebsiella_pneumoniae|P_DNAK'])
        # The descriptions survive the round trip through the sequence set.
        self.assertEqual([header for header, _ in
                          iterFastaRecords(second._getExtraPath('merged.faa'))][0],
                         'Escherichia_coli|P_DNAK dnaK')


if __name__ == '__main__':
    unittest.main()
