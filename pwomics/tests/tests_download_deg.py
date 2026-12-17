"""Offline tests for the DEG download protocol: the download is simulated with a small archive."""

import os
import shutil
import tempfile
import unittest
import zipfile
from unittest.mock import patch

from pwomics.protocols.proteomics.protocol_download_deg import (DEG_URL, ProtDownloadDEG,
                                                              parseDegArchiveName)
from pwomics.utils.utilsProteome import iterFastaRecords

PROTEINS = ('>DEG10010001\nMENILDLWNQALAQIEKK\nLSKPSFETWMK\n'
            '>DEG10010002\nMKFTIQKDRLVESVQDV\n'
            '>DEG10020001\nMSLKSLL\n')
ANNOTATION = ('#DEG_AC\t#Gene_Name\t#Gene_Ref\t#COG\t#Class\t#Function\t#Organism\t#Refseq\t#Condition\n'
              'DEG1001\tDEG10010001\tdnaA\t16077069\tCOG0593L\tDNA replication\t'
              'initiation of chromosome replication\tBacillus subtilis 168\tNC_000964\tRich\t-\tGO:1\tP05648\n'
              'DEG1001\tDEG10010002\tdnaN\t16077070\tCOG0592L\tDNA replication\t-\t'
              'Bacillus subtilis 168\tNC_000964\tRich\t-\tGO:2\tP05649\n')


class TestDownloadDEG(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtDownloadDEG()
        self.protocol.setWorkingDir(os.path.join(self.directory.name, 'run'))
        os.makedirs(self.protocol._getExtraPath(), exist_ok=True)
        self.archive = self._zip({'degaa-p.dat': PROTEINS, 'degannotation-p.dat': ANNOTATION,
                                  'degseq-p.dat': '>DEG10010001\nATG\n'})

    def _zip(self, members, name='source.zip'):
        path = os.path.join(self.directory.name, name)
        with zipfile.ZipFile(path, 'w') as archive:
            for member, content in members.items():
                archive.writestr(member, content)
        return path

    def _fetchFrom(self, archive):
        return patch.object(ProtDownloadDEG, '_fetch',
                            side_effect=lambda url, destination: shutil.copy(archive, destination))

    def _run(self, archive=None):
        with self._fetchFrom(archive or self.archive) as fetch:
            self.protocol.downloadStep()
            self.protocol.extractStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputProteomes']
        self.addCleanup(output.close)
        return output, fetch

    def testArchiveNameGivesDomainAndVersion(self):
        self.assertEqual(parseDegArchiveName(DEG_URL), ('prokaryotic', '15.2'))
        self.assertEqual(parseDegArchiveName('http://x/deg-e-16.0.zip?dl=1'), ('eukaryotic', '16.0'))
        self.assertEqual(parseDegArchiveName('http://x/essential.zip'), (None, None))

    def testSingleProteomeWithAnnotatedHeaders(self):
        output, _ = self._run()
        self.assertEqual(output.getSize(), 1)
        proteome = output.getFirstItem()
        self.assertEqual(proteome.getScientificName(), 'DEG prokaryotic essential genes')
        self.assertEqual(proteome.getAccession(), 'DEG-15.2')
        self.assertEqual(proteome.getSource(), 'DEG')
        self.assertEqual(proteome.getProteinCount(), 3)
        records = list(iterFastaRecords(proteome.getProteinFile()))
        self.assertEqual([header for header, _ in records], [
            'DEG10010001 dnaA | initiation of chromosome replication [Bacillus subtilis 168]',
            'DEG10010002 dnaN [Bacillus subtilis 168]',
            'DEG10020001'])
        # Sequence lines are kept as they come.
        self.assertEqual(records[0][1], ['MENILDLWNQALAQIEKK\n', 'LSKPSFETWMK\n'])
        # Only the files needed are extracted.
        self.assertEqual(sorted(os.listdir(self.protocol._getExtraPath('archive'))),
                         ['degaa-p.dat', 'degannotation-p.dat'])

    def testHeadersCanBeLeftUnannotated(self):
        self.protocol.annotateHeaders.set(False)
        output, _ = self._run()
        self.assertEqual([header for header, _ in iterFastaRecords(output.getFirstItem().getProteinFile())],
                         ['DEG10010001', 'DEG10010002', 'DEG10020001'])

    def testDownloadedArchiveIsReused(self):
        self._run()
        with self._fetchFrom(self.archive) as fetch:
            self.protocol.downloadStep()
        fetch.assert_not_called()

    def testFailedDownloadsAreRetriedAndLeaveNothing(self):
        notZip = os.path.join(self.directory.name, 'page.html')
        with open(notZip, 'w') as handle:
            handle.write('<html>maintenance</html>')
        with self._fetchFrom(notZip) as fetch, patch('time.sleep'):
            with self.assertRaisesRegex(RuntimeError, 'not a ZIP archive'):
                self.protocol.downloadStep()
        self.assertEqual(fetch.call_count, 3)
        self.assertEqual(os.listdir(self.protocol._getExtraPath()), [])

    def testArchiveWithoutProteinsIsRejected(self):
        with self.assertRaisesRegex(RuntimeError, 'no degaa'):
            self._run(self._zip({'degseq-p.dat': '>x\nATG\n'}, 'nucleotides.zip'))

    def testValidation(self):
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.url.set('https://tubic.org/deg/download/page.html')
        self.assertTrue(self.protocol._validate())
        self.protocol.url.set(' ')
        self.assertTrue(self.protocol._validate())


if __name__ == '__main__':
    unittest.main()
