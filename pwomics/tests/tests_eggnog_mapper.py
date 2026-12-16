"""Offline tests for the eggNOG-mapper annotation protocol and its viewer data.

eggNOG-mapper and the database download are simulated: the database is about 50 GB.
"""

import gzip
import io
import os
import shlex
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from pwem.objects import Sequence, SetOfSequences
from pyworkflow.object import Integer

from pwomics.constants import EGGNOG_DB_FILES, EGGNOG_DB_URL
from pwomics.protocols.proteomics.protocol_eggnog_mapper import (ProtEggNOGMapper,
                                                               missingEggnogFiles)
from pwomics.utils.utilsProteome import (getFastaIds, iterEggnogAnnotations, readStats,
                                        splitEggnogTerms)
from pwomics.viewers.viewer_eggnog import annotationRows, plotCogCategories

RUN_CONDA = 'pwomics.protocols.proteomics.protocol_eggnog_mapper.Plugin.runCondaCommand'

COLUMNS = ('query', 'seed_ortholog', 'evalue', 'score', 'eggNOG_OGs', 'max_annot_lvl',
           'COG_category', 'Description', 'Preferred_name', 'GOs', 'EC', 'KEGG_ko',
           'KEGG_Pathway', 'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass', 'BRITE', 'KEGG_TC',
           'CAZy', 'BiGG_Reaction', 'PFAMs')

# What eggNOG-mapper 2.1.15 annotates for the test proteins; the third gets no orthologue.
ANNOTATIONS = {
    'ORG_A|sp|P0A6Y8|DNAK_ECOLI': dict(
        seed_ortholog='316407.85676645', evalue='0.0', score='1206.0',
        max_annot_lvl='1236|Gammaproteobacteria', COG_category='O',
        Description='Acts as a chaperone', Preferred_name='dnaK',
        GOs='GO:0005524,GO:0005737,GO:0016020', KEGG_ko='ko:K04043',
        KEGG_Pathway='ko03018,ko04212,map03018,map04212', PFAMs='HSP70'),
    'ORG_B|LacY_with_blanks': dict(
        seed_ortholog='316385.ECDH10B_0398', evalue='1.2e-250', score='782.3',
        COG_category='EGP', Description='Lactose permease', Preferred_name='lacY',
        GOs='GO:0055085', KEGG_ko='ko:K02532', KEGG_Pathway='-', PFAMs='LacY_symp'),
}


def writeAnnotations(path, annotations=ANNOTATIONS):
    with open(path, 'w') as handle:
        handle.write('## Tue Dec  9 12:00:00 2026\n## emapper-2.1.15\n## command: emapper.py ...\n##\n')
        handle.write('#' + '\t'.join(COLUMNS) + '\n')
        for query, values in annotations.items():
            row = dict(values, query=query)
            handle.write('\t'.join(row.get(column) or '-' for column in COLUMNS) + '\n')
        handle.write('## 2 queries scanned\n## Total time (seconds): 12.3\n')


def fakeEmapper(protocol, args, condaDic, program, cwd=None, **kwargs):
    arguments = shlex.split(args)
    outputDir = arguments[arguments.index('--output_dir') + 1]
    prefix = arguments[arguments.index('--output') + 1]
    queries = set(getFastaIds(arguments[arguments.index('-i') + 1]))
    writeAnnotations(os.path.join(outputDir, prefix + '.emapper.annotations'),
                     {query: values for query, values in ANNOTATIONS.items() if query in queries})


class FakeResponse(io.BytesIO):
    def __init__(self, content, status=200):
        super().__init__(content)
        self.status = status


def databaseArchives():
    """Small stand-ins for the three eggNOG archives, as the mirror serves them."""
    archives = {'eggnog.db.gz': gzip.compress(b'sqlite eggnog.db' * 1000),
                'eggnog_proteins.dmnd.gz': gzip.compress(b'diamond database' * 1000)}
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode='w:gz') as tar:
        for name, content in (('./eggnog.taxa.db', b'taxa'), ('./eggnog.taxa.db.traverse.pkl', b'pkl')):
            info = tarfile.TarInfo(name)
            info.size = len(content)
            tar.addfile(info, io.BytesIO(content))
    archives['eggnog.taxa.tar.gz'] = buffer.getvalue()
    return archives


class TestEggnogParsing(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = os.path.join(self.directory.name, 'x.emapper.annotations')

    def testAnnotationsFollowTheHeaderAndBlankMissingValues(self):
        writeAnnotations(self.path)
        rows = list(iterEggnogAnnotations(self.path))
        self.assertEqual([row['query'] for row in rows], list(ANNOTATIONS))
        self.assertEqual(rows[0]['Preferred_name'], 'dnaK')
        self.assertEqual(rows[1]['KEGG_Pathway'], '')
        self.assertEqual(splitEggnogTerms(rows[0]['GOs']), ['GO:0005524', 'GO:0005737', 'GO:0016020'])
        self.assertEqual(splitEggnogTerms('-'), [])

    def testMalformedTablesAreRejected(self):
        with open(self.path, 'w') as handle:
            handle.write('P1\tx\n')
        with self.assertRaisesRegex(ValueError, 'no #query header'):
            list(iterEggnogAnnotations(self.path))
        with open(self.path, 'w') as handle:
            handle.write('#query\tseed_ortholog\nP1\n')
        with self.assertRaisesRegex(ValueError, 'has 1 columns, expected 2'):
            list(iterEggnogAnnotations(self.path))


class EggnogCase(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.dataDir = os.path.join(self.directory.name, 'eggnog-data')
        self.protocol = ProtEggNOGMapper()
        self.protocol.setWorkingDir(os.path.join(self.directory.name, 'run'))
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.protocol.useDefaultData.set(False)
        self.protocol.dataDir.set(self.dataDir)

        self.sequences = SetOfSequences.create(self.directory.name, suffix='input')
        self.addCleanup(self.sequences.close)
        for i, (name, residues) in enumerate((('ORG_A|sp|P0A6Y8|DNAK_ECOLI', 'MGKIIGIDLGTT'),
                                              ('ORG_B|LacY with blanks', 'MYYLKNTNFW*'),
                                              ('ORG_C|UNKNOWN', 'MSTNPKPQRK')), start=1):
            sequence = Sequence(id=name, name=name.split('|')[-1], sequence=residues)
            sequence._clusterId = Integer(i * 10)
            self.sequences.append(sequence)
        self.protocol.inputSequences.set(self.sequences)

    def _installDatabase(self):
        os.makedirs(self.dataDir, exist_ok=True)
        for names in EGGNOG_DB_FILES.values():
            for name in names:
                open(os.path.join(self.dataDir, name), 'w').close()


class TestEggnogAnnotation(EggnogCase):
    def setUp(self):
        super().setUp()
        self._installDatabase()

    def _run(self):
        self.protocol.prepareDatabaseStep()
        with patch(RUN_CONDA, side_effect=fakeEmapper) as run:
            self.protocol.annotateStep()
        with patch.object(self.protocol, '_defineOutputs') as define, \
                patch.object(self.protocol, '_defineSourceRelation'):
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputSequences']
        self.addCleanup(output.close)
        return {s.getId(): s for s in output.iterItems(iterate=False)}, run

    def testAnnotationIsAddedAndInputAttributesKept(self):
        sequences, run = self._run()
        self.assertEqual(len(sequences), 3)
        dnak = sequences['ORG_A|sp|P0A6Y8|DNAK_ECOLI']
        self.assertEqual(dnak._preferredName.get(), 'dnaK')
        self.assertEqual(dnak._COG_category.get(), 'O')
        self.assertEqual(dnak._KEGG_Pathway.get(), 'ko03018,ko04212,map03018,map04212')
        self.assertEqual(dnak._eggnogEvalue.get(), 0.0)
        self.assertEqual(dnak._eggnogScore.get(), 1206.0)
        self.assertTrue(dnak._eggnogAnnotated.get())
        self.assertEqual(dnak._clusterId.get(), 10)
        # Blanks in the id are replaced in the query, and matched back.
        self.assertEqual(sequences['ORG_B|LacY with blanks']._preferredName.get(), 'lacY')
        unknown = sequences['ORG_C|UNKNOWN']
        self.assertFalse(unknown._eggnogAnnotated.get())
        self.assertEqual(unknown._GOs.get(), '')
        self.assertIsNone(unknown._eggnogEvalue.get())
        self.assertEqual(unknown._clusterId.get(), 30)

        stats = readStats(self.protocol._statsPath())
        self.assertEqual((stats['total'], stats['annotated'], stats['withGO'], stats['withPathway']),
                         (3, 2, 2, 1))
        self.assertEqual(stats['cogCategories'], {'E': 1, 'G': 1, 'O': 1, 'P': 1})

    def testCommand(self):
        self.protocol.numberOfThreads.set(6)
        _, run = self._run()
        self.assertEqual(run.call_args.args[3], 'emapper.py')
        arguments = shlex.split(run.call_args.args[1])
        for option, value in (('--itype', 'proteins'), ('-m', 'diamond'), ('--sensmode', 'sensitive'),
                              ('--target_taxa', '2'), ('--cpu', '6'), ('--output', 'eggnog_annotation'),
                              ('--data_dir', os.path.abspath(self.dataDir))):
            self.assertEqual(arguments[arguments.index(option) + 1], value)
        self.assertIn('--override', arguments)
        self.assertNotIn('--dbmem', arguments)
        # Stop codons are dropped and blanks in ids replaced.
        with open(self.protocol._queryFile()) as handle:
            self.assertIn('>ORG_B|LacY_with_blanks\nMYYLKNTNFW\n', handle.read())

    def testOptionalTaxaAndMemory(self):
        self.protocol.targetTaxa.set(' ')
        self.protocol.dbInMemory.set(True)
        _, run = self._run()
        arguments = shlex.split(run.call_args.args[1])
        self.assertNotIn('--target_taxa', arguments)
        self.assertIn('--dbmem', arguments)

    def testFinishedAnnotationIsNotRepeated(self):
        self._run()
        with patch(RUN_CONDA) as run:
            self.protocol.annotateStep()
        run.assert_not_called()

    def testViewerData(self):
        self._run()
        rows = annotationRows(self.protocol.getAnnotationsFile())
        self.assertEqual(rows[0], ('ORG_A|sp|P0A6Y8|DNAK_ECOLI', 'dnaK', 'Acts as a chaperone', 'O',
                                   3, 'ko:K04043', 'map03018,map04212'))
        figure, ax = plt.subplots()
        self.addCleanup(plt.close, figure)
        bars = plotCogCategories(ax, readStats(self.protocol._statsPath())['cogCategories'])
        self.assertEqual(len(bars), 4)


class TestEggnogDatabase(EggnogCase):
    def setUp(self):
        super().setUp()
        self.archives = databaseArchives()
        self.requests = []

    def _serve(self, url, offset):
        self.requests.append((os.path.basename(url), offset))
        content = self.archives[os.path.basename(url)]
        self.assertEqual(url, '{}/{}'.format(EGGNOG_DB_URL, os.path.basename(url)))
        return FakeResponse(content[offset:], 206) if offset else FakeResponse(content)

    def testDatabaseIsDownloadedResumedAndUnpacked(self):
        # A download cut half way left a partial file behind.
        os.makedirs(self.dataDir)
        dmnd = self.archives['eggnog_proteins.dmnd.gz']
        with open(os.path.join(self.dataDir, 'eggnog_proteins.dmnd.gz.part'), 'wb') as handle:
            handle.write(dmnd[:len(dmnd) // 2])

        with patch.object(ProtEggNOGMapper, '_openUrl', side_effect=self._serve):
            self.protocol.prepareDatabaseStep()
        self.assertEqual(missingEggnogFiles(self.dataDir), [])
        self.assertIn(('eggnog_proteins.dmnd.gz', len(dmnd) // 2), self.requests)
        with open(os.path.join(self.dataDir, 'eggnog_proteins.dmnd'), 'rb') as handle:
            self.assertEqual(handle.read(), b'diamond database' * 1000)
        with open(os.path.join(self.dataDir, 'eggnog.taxa.db.traverse.pkl'), 'rb') as handle:
            self.assertEqual(handle.read(), b'pkl')
        # Archives and partial files are removed once unpacked.
        self.assertEqual(sorted(f for f in os.listdir(self.dataDir) if not f.startswith('.')),
                         ['eggnog.db', 'eggnog.taxa.db', 'eggnog.taxa.db.traverse.pkl',
                          'eggnog_proteins.dmnd'])

        # A complete database is not downloaded again.
        self.requests.clear()
        with patch.object(ProtEggNOGMapper, '_openUrl', side_effect=self._serve):
            self.protocol.prepareDatabaseStep()
        self.assertEqual(self.requests, [])

    def testServerIgnoringTheRangeRestartsTheFile(self):
        os.makedirs(self.dataDir)
        with open(os.path.join(self.dataDir, 'eggnog.db.gz.part'), 'wb') as handle:
            handle.write(b'stale bytes')

        def fullOnly(url, offset):
            return FakeResponse(self.archives[os.path.basename(url)])

        with patch.object(ProtEggNOGMapper, '_openUrl', side_effect=fullOnly):
            self.protocol.prepareDatabaseStep()
        with open(os.path.join(self.dataDir, 'eggnog.db'), 'rb') as handle:
            self.assertEqual(handle.read(), b'sqlite eggnog.db' * 1000)

    def testFailedDownloadsAreRetriedThenReported(self):
        with patch.object(ProtEggNOGMapper, '_openUrl', side_effect=OSError('timed out')) as fetch, \
                patch('time.sleep'):
            with self.assertRaisesRegex(RuntimeError, 'Could not download .*eggnog.db.gz: timed out'):
                self.protocol.prepareDatabaseStep()
        self.assertEqual(fetch.call_count, ProtEggNOGMapper.RETRIES)
        self.assertTrue(missingEggnogFiles(self.dataDir))

    def testMissingDatabaseWithoutDownload(self):
        self.protocol.downloadData.set(False)
        self.assertTrue(any('incomplete' in error for error in self.protocol._validate()))
        with self.assertRaisesRegex(RuntimeError, 'incomplete'):
            self.protocol.prepareDatabaseStep()
        self.protocol.downloadData.set(True)
        self.assertEqual(self.protocol._validate(), [])
        self.assertTrue(any('downloads 12 GB' in warning for warning in self.protocol._warnings()))

    def testValidation(self):
        self.protocol.targetTaxa.set('2, Bacteria')
        self.assertTrue(any('taxonomy ids' in error for error in self.protocol._validate()))
        self.protocol.targetTaxa.set('2,1224')
        self.assertEqual(self.protocol._validate(), [])
        repeated = Sequence(id='ORG_C|UNKNOWN', sequence='MKV')
        repeated._clusterId = Integer(40)
        self.sequences.append(repeated)
        self.assertTrue(any('share the id ORG_C|UNKNOWN' in e for e in self.protocol._validate()))

    def testMissingInputIsReported(self):
        """The scheduler only waits for an input the protocol says is missing."""
        self.protocol.inputSequences.set(None)
        self.assertTrue(any('Select the input set of sequences' in e
                            for e in self.protocol._validate()))
        self.protocol.inputType.set(ProtEggNOGMapper.INPUT_PROTEOMES)
        self.assertTrue(any('Select the input set of proteomes' in e
                            for e in self.protocol._validate()))


if __name__ == '__main__':
    unittest.main()
