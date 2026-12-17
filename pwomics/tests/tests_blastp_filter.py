"""Regression tests for the BLASTP homology filtering protocol and its viewer data.

The BLAST programs are simulated, except in ``TestBlastpFilterWithBlast``, which
runs the real ones from the amrtargets environment and is skipped without it.
"""

import os
import shlex
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from pwem.objects import Sequence, SetOfSequences

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols.proteomics.protocol_blastp_filter import ProtBlastpFilter
from pwomics.utils.utilsProteome import (BLAST_COLUMNS, getBestHits, getFastaIds,
                                        getHomologousIds, iterBlastHits, readStats)
from pwomics.viewers.viewer_proteome_filters import bestHitRows

RUN_CONDA = 'pwomics.protocols.proteomics.protocol_blastp_filter.Plugin.runCondaCommand'

FASTA = ('>P_HUMAN_LIKE kinase\nMKTAYIAKQRQISFVKSHFSRQ\n'
         '>P_UNIQUE bacterial only\nMGLSDGEWQQVLNVWGKVEAD\n'
         '>P_WEAK low identity\nMKKLLPTAAAGLLLLAAQPAMA\n'
         '>P_PARTIAL short alignment\nMKKTAIAIAVALAGFATVAQAA\n')

REFERENCE = '>H1 human kinase\nMKTAYIAKQRQISFVKSHFSRQ\n>H2 other\nMKKLLPTAAAGLLLLAAQPAMA\n'

# Hits BLASTP would report: (query, subject, identity, e-value, bit score, query coverage).
HITS = [
    ('P_HUMAN_LIKE', 'H1', 98.5, 1e-40, 150.0, 100),
    ('P_HUMAN_LIKE', 'H2', 20.0, 1e-4, 30.0, 40),
    ('P_WEAK', 'H2', 30.0, 1e-5, 40.0, 95),
    ('P_PARTIAL', 'H1', 60.0, 1e-6, 45.0, 25),
]


def hitLine(query, subject, identity, evalue, bitscore, coverage):
    values = dict(qseqid=query, sseqid=subject, pident=identity, length=50, mismatch=1,
                  gapopen=0, qstart=1, qend=50, sstart=1, send=50, evalue=evalue,
                  bitscore=bitscore, qcovs=coverage)
    return '\t'.join(str(values[column]) for column in BLAST_COLUMNS) + '\n'


def fakeBlast(protocol, args, condaDic, program, cwd=None, **kwargs):
    """Write what makeblastdb and blastp would write for the test data."""
    arguments = shlex.split(args)
    if program == 'makeblastdb':
        with open(arguments[arguments.index('-out') + 1] + '.pin', 'w'):
            pass
        return
    queries = set(getFastaIds(arguments[arguments.index('-query') + 1]))
    with open(arguments[arguments.index('-out') + 1], 'w') as handle:
        for hit in HITS:
            if hit[0] in queries:
                handle.write(hitLine(*hit))


class TestBlastHelpers(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.hits = os.path.join(self.directory.name, 'blastp.tsv')
        with open(self.hits, 'w') as handle:
            handle.writelines(hitLine(*hit) for hit in HITS)

    def testHitsAreParsedWithNumericColumns(self):
        hits = list(iterBlastHits(self.hits))
        self.assertEqual(len(hits), 4)
        self.assertEqual(hits[0]['qseqid'], 'P_HUMAN_LIKE')
        self.assertEqual(hits[0]['pident'], 98.5)
        self.assertEqual(hits[3]['qcovs'], 25.0)

    def testHomologuesByIdentityAndCoverage(self):
        # Identity alone, as in the original workflow: 35 % or more.
        self.assertEqual(getHomologousIds(self.hits, 35), {'P_HUMAN_LIKE', 'P_PARTIAL'})
        self.assertEqual(getHomologousIds(self.hits, 25), {'P_HUMAN_LIKE', 'P_WEAK', 'P_PARTIAL'})
        # A coverage threshold drops the hit that aligns a quarter of the query.
        self.assertEqual(getHomologousIds(self.hits, 35, 50), {'P_HUMAN_LIKE'})

    def testBestHitIsTheHighestBitScore(self):
        best = getBestHits(self.hits)
        self.assertEqual(list(best), ['P_HUMAN_LIKE', 'P_WEAK', 'P_PARTIAL'])
        self.assertEqual(best['P_HUMAN_LIKE']['sseqid'], 'H1')

    def testWrongNumberOfColumnsIsRejected(self):
        with open(self.hits, 'w') as handle:
            handle.write('P1\tH1\t99.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t100\n')
        with self.assertRaisesRegex(ValueError, 'has 12 columns, expected 13'):
            list(iterBlastHits(self.hits))


class BlastpFilterCase(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtBlastpFilter()
        self.protocol.setWorkingDir(self.directory.name)
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)

        self.proteinFile = self._write('protein.faa', FASTA)
        self.inputProteomes = self._buildSet([('GCF_000000001.1', self.proteinFile)])
        self.protocol.inputProteomes.set(self.inputProteomes)
        self.reference = self._buildSet([('GCF_000001405.40', self._write('human.faa', REFERENCE))],
                                        name='Homo sapiens')
        self.protocol.referenceProteomes.set(self.reference)

    def _write(self, name, content):
        path = os.path.join(self.directory.name, name)
        with open(path, 'w') as handle:
            handle.write(content)
        return path

    def _buildSet(self, items, name='Example bacterium'):
        proteomes = SetOfProteomes().create(outputPath=self.directory.name,
                                            suffix=items[0][0].replace('.', '_'))
        self.addCleanup(proteomes.close)
        for accession, proteinFile in items:
            proteome = Proteome()
            proteome.setScientificName(name)
            proteome.setAccession(accession)
            proteome.setProteinFile(proteinFile)
            proteome.setGffFile('/data/genomic.gff')
            proteome.setProteinCount(len(getFastaIds(proteinFile)))
            proteome.setFilterStep('topology')
            proteomes.append(proteome)
        return proteomes

    def _search(self, runner=fakeBlast):
        with patch(RUN_CONDA, side_effect=runner) as run:
            self.protocol.buildDatabaseStep()
            for proteome in self.protocol.inputProteomes.get().iterProteomes():
                self.protocol.searchStep(proteome.getObjId())
        return run

    def _run(self, runner=fakeBlast):
        self._search(runner)
        self.protocol.filterProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputProteomes']
        self.addCleanup(output.close)
        return output


class TestBlastpFilter(BlastpFilterCase):
    def testExcludeModeKeepsProteinsWithoutHomologues(self):
        proteome = self._run().getProteomeById(1)
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_UNIQUE', 'P_WEAK'])
        self.assertEqual(proteome.getProteinCount(), 2)
        self.assertEqual(proteome.getFilterStep(), 'blastp-exclude')
        self.assertEqual(proteome.getScientificName(), 'Example bacterium')
        self.assertEqual(proteome.getGffFile(), '/data/genomic.gff')
        stats = readStats(self.protocol._statsPath())[0]
        self.assertEqual((stats['total'], stats['kept'], stats['removed'], stats['homologues']),
                         (4, 2, 2, 2))
        self.assertTrue(os.path.isfile(stats['hitsFile']))

    def testIncludeModeKeepsOnlyHomologues(self):
        self.protocol.filterMode.set(self.protocol.MODE_INCLUDE)
        proteome = self._run().getProteomeById(1)
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_HUMAN_LIKE', 'P_PARTIAL'])
        self.assertEqual(proteome.getFilterStep(), 'blastp-include')

    def testCoverageThreshold(self):
        self.protocol.filterMode.set(self.protocol.MODE_INCLUDE)
        self.protocol.minCoverage.set(50)
        proteome = self._run().getProteomeById(1)
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['P_HUMAN_LIKE'])

    def testCommands(self):
        self.protocol.evalue.set(1e-5)
        self.protocol.numberOfThreads.set(8)
        run = self._search()
        (_, makeArgs, _, makeProgram), _ = run.call_args_list[0]
        (_, blastArgs, _, blastProgram), _ = run.call_args_list[1]
        self.assertEqual(makeProgram, 'makeblastdb')
        self.assertNotIn('-parse_seqids', makeArgs)
        self.assertEqual(blastProgram, 'blastp')
        arguments = shlex.split(blastArgs)
        self.assertEqual(arguments[arguments.index('-evalue') + 1], '1e-05')
        self.assertEqual(arguments[arguments.index('-num_threads') + 1], '8')
        self.assertEqual(arguments[arguments.index('-outfmt') + 1].split(),
                         ['6'] + list(BLAST_COLUMNS))
        # Every reference protein goes into the database FASTA.
        self.assertEqual(getFastaIds(self.protocol._getExtraPath('database', 'reference.faa')),
                         ['H1', 'H2'])

    def testFinishedSearchesAreNotRepeated(self):
        self._search()
        run = self._search()
        self.assertEqual([call.args[3] for call in run.call_args_list], ['makeblastdb'])

    def testFailedSearchLeavesNoResults(self):
        def noOutput(protocol, args, condaDic, program, cwd=None, **kwargs):
            if program == 'makeblastdb':
                fakeBlast(protocol, args, condaDic, program)

        with self.assertRaisesRegex(RuntimeError, 'BLASTP produced no results'):
            self._search(noOutput)
        self.assertFalse(os.path.exists(self.protocol.getHitsFile(self.inputProteomes.getProteomeById(1))))

    def testSequencesAsReference(self):
        sequences = SetOfSequences.create(self.directory.name, suffix='ref')
        self.addCleanup(sequences.close)
        for name, residues in (('H1', 'MKTAYIAKQRQISFVKSHFSRQ'), ('H2 with blanks', 'MKKLL'), ('', '')):
            sequence = Sequence(sequence=residues, id=name, name=name)
            sequences.append(sequence)
        self.protocol.referenceType.set(self.protocol.REF_SEQUENCES)
        self.protocol.referenceSequences.set(sequences)
        self._search()
        self.assertEqual(getFastaIds(self.protocol._getExtraPath('database', 'reference.faa')),
                         ['H1', 'H2_with_blanks'])

    def testOrganismWithoutSurvivorsIsExcluded(self):
        onlyHomologue = self._write('homologue.faa', '>P_HUMAN_LIKE\nMKTAYIAKQRQISFVKSHFSRQ\n')
        proteomes = self._buildSet([('GCF_000000001.1', self.proteinFile),
                                    ('GCF_000000002.1', onlyHomologue)])
        self.protocol.inputProteomes.set(proteomes)
        output = self._run()
        self.assertEqual(output.getSize(), 1)
        entries = readStats(self.protocol._statsPath())
        self.assertIn('No protein passed', entries[1]['error'])

        rows = bestHitRows(entries, 35)
        self.assertEqual([row[1] for row in rows], ['P_HUMAN_LIKE', 'P_WEAK', 'P_PARTIAL'])
        self.assertEqual(rows[0][2:4], ('H1', '98.50'))
        self.assertEqual([row[-1] for row in rows], ['yes', 'no', 'yes'])

    def testValidation(self):
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.referenceType.set(self.protocol.REF_SEQUENCES)
        self.assertTrue(any('reference' in error for error in self.protocol._validate()))
        self.protocol.referenceType.set(self.protocol.REF_PROTEOMES)
        self.protocol.minIdentity.set(120)
        self.protocol.evalue.set(0)
        errors = self.protocol._validate()
        self.assertTrue(any('identity' in error for error in errors))
        self.assertTrue(any('e-value' in error for error in errors))


def amrtargetsActivation():
    try:
        from pwomics import Plugin
        from pwomics.constants import AMRTARGETS_DIC
        activation = Plugin.getEnvActivationCommand(AMRTARGETS_DIC)
        subprocess.run('{} && blastp -version'.format(activation), shell=True, check=True,
                       executable='/bin/bash', capture_output=True)
        return activation
    except Exception:
        return None


ACTIVATION = amrtargetsActivation()


@unittest.skipUnless(ACTIVATION, 'BLAST+ from the amrtargets environment is not installed')
class TestBlastpFilterWithBlast(BlastpFilterCase):
    """End to end with the real makeblastdb and blastp."""

    LACY = ('MYYLKNTNFWMFGLFFFFYFFIMGAYFPFFPIWLHDINHISKSDTGIIFAAISLFSLLFQPLFGLLSDKLGLRKYLLWIITGM'
            'LVMFAPFFIFIFGPLLQYNILVGSIVGGIYLGFCFNAGAPAVEAFIEKVSRRSNFEFGRARMFGCVGWALCASIVGIMFTI')
    DNAK = ('MGKIIGIDLGTTNSCVAIMDGTTPRVLENAEGDRTTPSIIAYTQDGETLVGQPAKRQAVTNPQNTLFAIKRLIGRRFQDEEV'
            'QRDVSIMPFKIIAADNGDAWVEVKGQKMAPPQISAEVLKKMKKTAEDYLGEPVTEAVITVPAYFNDAQRQATKDAGRIAG')

    @staticmethod
    def _realBlast(protocol, args, condaDic, program, cwd=None, **kwargs):
        subprocess.run('{} && {} {}'.format(ACTIVATION, program, args), shell=True, check=True,
                       executable='/bin/bash', cwd=cwd, capture_output=True)

    def setUp(self):
        super().setUp()
        query = self._write('query.faa', '>LACY permease\n{}\n>DNAK chaperone\n{}\n'.format(
            self.LACY, self.DNAK))
        self.protocol.inputProteomes.set(self._buildSet([('GCF_000005845.2', query)]))
        # The reference repeats an identifier, as two proteomes sharing a RefSeq protein do.
        reference = self._write('reference.faa', '>WP_1 Hsp70\n{}\n>WP_1 Hsp70\n{}\n'.format(
            self.DNAK, self.DNAK))
        self.protocol.referenceProteomes.set(self._buildSet([('DEG', reference)], name='DEG'))

    def testRealBlastKeepsOnlyTheEssentialHomologue(self):
        self.protocol.filterMode.set(self.protocol.MODE_INCLUDE)
        proteome = self._run(self._realBlast).getProteomeById(1)
        self.assertEqual(getFastaIds(proteome.getProteinFile()), ['DNAK'])
        best = getBestHits(self.protocol.getHitsFile(proteome))
        self.assertEqual(best['DNAK']['sseqid'], 'WP_1')
        self.assertEqual(best['DNAK']['pident'], 100.0)
        self.assertEqual(best['DNAK']['qcovs'], 100.0)


if __name__ == '__main__':
    unittest.main()
