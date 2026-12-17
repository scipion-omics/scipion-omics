"""Regression tests for the CD-HIT conservation clustering protocol and its viewer data.

CD-HIT is simulated, except in ``TestClusterProteomesWithCdHit``, which runs the real
one from the amrtargets environment and is skipped without it.
"""

import os
import shlex
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from pwem.objects import Sequence, SetOfSequences
from pyworkflow.object import String

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols.proteomics.protocol_cluster_proteomes import ProtClusterProteomes
from pwomics.utils.utilsProteome import (cdhitWordSize, getFastaIds, iterFastaRecords,
                                        parseCdHitClusters, readStats, splitOrganismId)
from pwomics.viewers.viewer_proteome_filters import (conservedClusterRows, plotClusterHistograms,
                                                    readClusters)

RUN_CONDA = 'pwomics.protocols.proteomics.protocol_cluster_proteomes.Plugin.runCondaCommand'

# Unrelated sequences: each family is identical across organisms, so any CD-HIT
# threshold groups exactly the members of one family.
FAMILY_1 = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQCGVWPAACRESVPALLAAMKALEERNA'
FAMILY_2 = 'MSDNGPQNQRNAPRITFGGPSDSTGSNQNGERSGARSKQRRPQGLPNNTASWFTALTQHGKEDLKFPRGQGVPINTNSSPDDQIGYYRRATRRIRGGDGKMKDLSPRWYFYYLGTGPEAGLPYGANKDGIIWVATEGALNTPKDHIGTRNPANNAAIVLQLPQGTTLPKGFYAEGSRGGSQASSRSSSRSRNSSRNSTPGSSRGTSPARMAGNGGDAALALLLLDRLNQLESKMSGKGQQQQGQTVTKKSAAEASKKPRQKRTATKAYNVTQAFGRRGPEQTQGNFGDQELIRQGTDYKHWPQIAQFAPSASAFFGMSRIGMEVTPSGTWLTYTGAIKLDDKDPNFKDQVILLNKHIDAYKTFPPTEPKKDKKKKADETQALPQRQKKQQTVTLLPAADLDDFSKQLQQSMSSADSTQA'
UNIQUE = 'MAHHHHHHVGTGSNDDDDKSPDLGTDDDDKAMADIGSEFELRRQACGRTRAPPPPPLRSGCWGNPLLARGLRGQGSPRPGLWLPPPTLGPCPQPPEPGLRSRAKRSAWSCRAA'

PROTEOMES = {
    'GCF_A.1': [('X1', FAMILY_1), ('X1b', FAMILY_1), ('Y1', FAMILY_2), ('SHORT', 'MKVLA')],
    'GCF_B.1': [('X2', FAMILY_1), ('Y2', FAMILY_2), ('U2', UNIQUE)],
    'GCF_C.1': [('sp|P0X3|FAM1_BUG', FAMILY_1)],
}


def writeClstr(fasta, output):
    """Write the .clstr CD-HIT writes with -d 0, grouping identical sequences."""
    families = {}
    for header, lines in iterFastaRecords(fasta):
        sequence = ''.join(line.strip() for line in lines)
        if len(sequence) > 10:
            families.setdefault(sequence, []).append(header.split()[0])
    with open(output, 'w') as handle:
        for number, (sequence, members) in enumerate(
                sorted(families.items(), key=lambda item: -len(item[0]))):
            handle.write('>Cluster {}\n'.format(number))
            for i, member in enumerate(members):
                handle.write('{}\t{}aa, >{}... {}\n'.format(
                    i, len(sequence), member, '*' if i == 0 else 'at 100.00%'))


def fakeCdHit(protocol, args, condaDic, program, cwd=None, **kwargs):
    arguments = shlex.split(args)
    output = arguments[arguments.index('-o') + 1]
    writeClstr(arguments[arguments.index('-i') + 1], output + '.clstr')
    open(output, 'w').close()


class TestCdHitHelpers(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.clstr = os.path.join(self.directory.name, 'cdhit.faa.clstr')

    def testRealClusterFormatIsParsed(self):
        with open(self.clstr, 'w') as handle:
            handle.write('>Cluster 0\n0\t638aa, >GCF_1.1|P0A6Y8... *\n'
                         '1\t417aa, >GCF_3.1|sp|P1|X... at 93.05%\n'
                         '>Cluster 1\n0\t383aa, >GCF_2.1|P0A9A6... *\n')
        clusters = parseCdHitClusters(self.clstr)
        self.assertEqual([c['clusterId'] for c in clusters], [0, 1])
        self.assertEqual(clusters[0]['members'][1], dict(
            id='GCF_3.1|sp|P1|X', length=417, representative=False, identity=93.05))
        self.assertEqual(clusters[0]['members'][0]['identity'], 100.0)
        self.assertEqual(splitOrganismId('GCF_3.1|sp|P1|X'), ('GCF_3.1', 'sp|P1|X'))

    def testMalformedClustersAreRejected(self):
        with open(self.clstr, 'w') as handle:
            handle.write('>Cluster 0\n0\t638aa, >A|P1... at 90.00%\n')
        with self.assertRaisesRegex(ValueError, 'no single representative'):
            parseCdHitClusters(self.clstr)
        with open(self.clstr, 'w') as handle:
            handle.write('0\t638aa, >A|P1... *\n')
        with self.assertRaisesRegex(ValueError, 'Unexpected line 1'):
            parseCdHitClusters(self.clstr)

    def testWordSizeFollowsTheIdentity(self):
        self.assertEqual([cdhitWordSize(c) for c in (1, 0.9, 0.7, 0.65, 0.55, 0.4)], [5, 5, 5, 4, 3, 2])
        with self.assertRaises(ValueError):
            cdhitWordSize(0.3)


class ClusterCase(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtClusterProteomes()
        self.protocol.setWorkingDir(os.path.join(self.directory.name, 'run'))
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.protocol.minProteins.set(3)
        self.protocol.minOrganisms.set(3)
        self.proteomes = self._buildSet(PROTEOMES)
        self.protocol.inputProteomes.set(self.proteomes)

    def _buildSet(self, proteomes):
        items = SetOfProteomes().create(outputPath=self.directory.name)
        self.addCleanup(items.close)
        for accession, proteins in proteomes.items():
            path = os.path.join(self.directory.name, accession + '.faa')
            with open(path, 'w') as handle:
                for proteinId, sequence in proteins:
                    handle.write('>{} protein of {}\n{}\n'.format(proteinId, accession, sequence))
            proteome = Proteome()
            proteome.setScientificName('Bug ' + accession[4])
            proteome.setAccession(accession)
            proteome.setProteinFile(path)
            proteome.setProteinCount(len(proteins))
            proteome.setFilterStep('blastp-include')
            items.append(proteome)
        return items

    def _run(self, runner=fakeCdHit):
        self.protocol.convertInputStep()
        self.protocol.mergeStep()
        with patch(RUN_CONDA, side_effect=runner) as run:
            self.protocol.clusterStep()
        self.protocol.filterClustersStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        outputs = define.call_args.kwargs
        for output in outputs.values():
            self.addCleanup(output.close)
        return outputs, run

    # Overridden by the case taking sequences, where the organism is the tag they carry.
    expectedOrganism = 'Bug A'

    def assertConservedFamily(self, outputs):
        sequences = list(outputs['outputSequences'].iterItems(iterate=False))
        self.assertEqual(len(sequences), 1)
        representative = sequences[0]
        self.assertEqual(representative.getId(), 'GCF_A.1|X1')
        self.assertEqual(representative.getSeqName(), 'X1')
        self.assertEqual(representative.getSequence(), FAMILY_1)
        self.assertEqual(representative.getDescription(), 'protein of GCF_A.1')
        self.assertEqual(representative._clusterSize.get(), 4)
        self.assertEqual(representative._numOrganisms.get(), 3)
        self.assertEqual(representative._organisms.get(), 'GCF_A.1,GCF_B.1,GCF_C.1')
        self.assertEqual(representative._organism.get(), self.expectedOrganism)
        self.assertEqual(representative._conservation.get(), 100.0)

        conserved = {p.getAccession() or p.getScientificName(): getFastaIds(p.getProteinFile())
                     for p in outputs['outputProteomes'].iterProteomes()}
        self.assertEqual(conserved, {'GCF_A.1': ['X1', 'X1b'], 'GCF_B.1': ['X2'],
                                     'GCF_C.1': ['sp|P0X3|FAM1_BUG']})
        clusterId = representative._clusterId.get()
        self.assertEqual(getFastaIds(self.protocol.getClusterFasta(clusterId)),
                         ['GCF_A.1|X1', 'GCF_A.1|X1b', 'GCF_B.1|X2', 'GCF_C.1|sp|P0X3|FAM1_BUG'])

        summary = readStats(self.protocol._summaryPath())
        self.assertEqual((summary['proteins'], summary['shortProteins'], summary['totalClusters'],
                          summary['keptClusters'], summary['proteinsKept']), (8, 1, 3, 1, 4))


class TestClusterProteomes(ClusterCase):
    def testConservedFamilyAndOutputs(self):
        outputs, run = self._run()
        self.assertConservedFamily(outputs)
        arguments = shlex.split(run.call_args.args[1])
        self.assertEqual(run.call_args.args[3], 'cd-hit')
        for option, value in (('-c', '0.9'), ('-n', '5'), ('-d', '0'), ('-M', '0')):
            self.assertEqual(arguments[arguments.index(option) + 1], value)

        stats = {entry['accession']: entry for entry in readStats(self.protocol._statsPath())}
        self.assertEqual((stats['GCF_A.1']['total'], stats['GCF_A.1']['kept']), (4, 2))
        self.assertEqual(stats['GCF_C.1']['percentageKept'], 100.0)
        for proteome in outputs['outputProteomes'].iterProteomes():
            self.assertEqual(proteome.getFilterStep(), 'conservation')

    def testThresholdsKeepMoreFamilies(self):
        self.protocol.minProteins.set(2)
        self.protocol.minOrganisms.set(2)
        outputs, _ = self._run()
        self.assertEqual(sorted(s.getSeqName() for s in outputs['outputSequences'].iterItems(iterate=False)),
                         ['X1', 'Y1'])

    def testOrganismWithoutConservedProteinsIsLeftOut(self):
        self.protocol.minProteins.set(4)
        outputs, _ = self._run()
        self.assertEqual(outputs['outputProteomes'].getSize(), 3)
        self.protocol.minOrganisms.set(2)
        self.protocol.minProteins.set(2)
        proteomes = self._buildSet({'GCF_A.1': PROTEOMES['GCF_A.1'], 'GCF_B.1': PROTEOMES['GCF_B.1'],
                                    'GCF_D.1': [('Z', UNIQUE[:40] + 'W' * 40)]})
        self.protocol.inputProteomes.set(proteomes)
        os.remove(self.protocol._clstrPath())
        outputs, _ = self._run()
        self.assertEqual([p.getAccession() for p in outputs['outputProteomes'].iterProteomes()],
                         ['GCF_A.1', 'GCF_B.1'])
        stats = {entry['accession']: entry for entry in readStats(self.protocol._statsPath())}
        self.assertIn('No protein in a conserved cluster', stats['GCF_D.1']['error'])

    def testNoConservedClusterFailsCleanly(self):
        self.protocol.minProteins.set(10)
        self.protocol.mergeStep()
        with patch(RUN_CONDA, side_effect=fakeCdHit):
            self.protocol.clusterStep()
        self.protocol.filterClustersStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            with self.assertRaisesRegex(RuntimeError, 'No cluster has at least 10 proteins'):
                self.protocol.createOutputStep()
            define.assert_not_called()

    def testFinishedClusteringIsNotRepeated(self):
        self._run()
        with patch(RUN_CONDA) as run:
            self.protocol.clusterStep()
        run.assert_not_called()

    def testViewerData(self):
        self.protocol.minProteins.set(2)
        self.protocol.minOrganisms.set(2)
        self._run()
        clusters = readClusters(self.protocol.getClustersFile())
        self.assertEqual(sorted((c['size'], c['organisms'], c['kept']) for c in clusters),
                         [(1, 1, False), (2, 2, True), (4, 3, True)])
        rows = conservedClusterRows(clusters)
        self.assertEqual([row[1:4] for row in rows], [(4, 3, 'GCF_A.1|X1'), (2, 2, 'GCF_A.1|Y1')])
        self.assertEqual(rows[0][4], 'protein of GCF_A.1')
        figure, (sizeAx, organismAx) = plt.subplots(1, 2)
        self.addCleanup(plt.close, figure)
        plotClusterHistograms(sizeAx, organismAx, clusters, 2, 2)
        self.assertEqual(sum(patch.get_height() for patch in sizeAx.patches), 3)

    def testValidation(self):
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.minOrganisms.set(4)
        self.assertTrue(any('exceeds the 3 input' in e for e in self.protocol._validate()))
        self.protocol.minOrganisms.set(3)
        self.protocol.identity.set(0.3)
        self.assertTrue(any('between 0.4 and 1' in e for e in self.protocol._validate()))
        self.protocol.identity.set(0.6)
        self.protocol.wordSize.set(5)
        self.assertTrue(any('too long' in e for e in self.protocol._validate()))
        self.protocol.wordSize.set(0)
        self.assertEqual(self.protocol.getWordSize(), 4)


class SequenceInputCase(ClusterCase):
    """The same clustering, with the proteins arriving as a set of sequences.

    A filter of the workflow tags every sequence it outputs with the organism
    it came from, so the clustering can still tell the organisms apart when it
    is chained on a sequence output instead of on a set of proteomes.
    """

    expectedOrganism = 'GCF_A.1'

    def setUp(self):
        super().setUp()
        self.sequences = self._buildSequences(PROTEOMES)
        self.protocol.inputType.set(ProtClusterProteomes.INPUT_SEQUENCES)
        self.protocol.inputSequences.set(self.sequences)

    def _buildSequences(self, proteomes):
        sequences = SetOfSequences().create(outputPath=self.directory.name, suffix='sequences')
        self.addCleanup(sequences.close)
        for accession, proteins in proteomes.items():
            for proteinId, residues in proteins:
                sequence = Sequence(id=proteinId, name=proteinId, sequence=residues,
                                    description='protein of {}'.format(accession),
                                    isAminoacids=True)
                sequence._organism = String(accession)
                sequences.append(sequence)
        return sequences


class TestClusterSequences(SequenceInputCase):
    def testSequencesAreSplitByOrganismAndClusteredTheSame(self):
        outputs, _ = self._run()
        # Only sequences in, so the organisms come from the _organism attribute.
        self.assertEqual([proteome.getScientificName()
                          for proteome in self.protocol.getInputProteomes()],
                         ['GCF_A.1', 'GCF_B.1', 'GCF_C.1'])
        self.assertConservedFamily(outputs)


def amrtargetsActivation():
    try:
        from pwomics import Plugin
        from pwomics.constants import AMRTARGETS_DIC
        activation = Plugin.getEnvActivationCommand(AMRTARGETS_DIC)
        subprocess.run('{} && which cd-hit'.format(activation), shell=True, check=True,
                       executable='/bin/bash', capture_output=True)
        return activation
    except Exception:
        return None


ACTIVATION = amrtargetsActivation()


@unittest.skipUnless(ACTIVATION, 'CD-HIT from the amrtargets environment is not installed')
class TestClusterProteomesWithCdHit(ClusterCase):
    """End to end with the real CD-HIT."""

    @staticmethod
    def _realCdHit(protocol, args, condaDic, program, cwd=None, **kwargs):
        subprocess.run('{} && {} {}'.format(ACTIVATION, program, args), shell=True, check=True,
                       executable='/bin/bash', cwd=cwd, capture_output=True)

    def testRealCdHitFindsTheConservedFamily(self):
        outputs, _ = self._run(self._realCdHit)
        self.assertConservedFamily(outputs)


@unittest.skipUnless(ACTIVATION, 'CD-HIT from the amrtargets environment is not installed')
class TestClusterSequencesWithCdHit(SequenceInputCase):
    """End to end with the real CD-HIT, from a set of sequences."""

    def testRealCdHitClustersSequencesByOrganism(self):
        outputs, _ = self._run(TestClusterProteomesWithCdHit._realCdHit)
        self.assertConservedFamily(outputs)


if __name__ == '__main__':
    unittest.main()
