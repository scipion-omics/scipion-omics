"""Offline regression tests for the NCBI Datasets proteome protocol."""

import csv
import json
import os
import shlex
import stat
import tempfile
import unittest
import zipfile
from unittest.mock import patch

from pwomics.protocols.proteomics.protocol_download_proteome import ProtDownloadProteome


class TestDownloadProteome(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.protocol = ProtDownloadProteome(customSpecies='Homo sapiens')
        self.protocol.setWorkingDir(self.directory.name)
        for path in (self.protocol._getExtraPath(), self.protocol._getTmpPath()):
            os.makedirs(path, exist_ok=True)

    @staticmethod
    def _bundle(path, accession='GCF_000001405.40', fasta='>P1 first protein\nMKTA\n>P2 second\nMGL\n',
                gff='##gff-version 3\n', extra=()):
        root = 'ncbi_dataset/data/{}/'.format(accession)
        with zipfile.ZipFile(path, 'w') as bundle:
            if fasta is not None:
                bundle.writestr(root + 'protein.faa', fasta)
            if gff is not None:
                bundle.writestr(root + 'genomic.gff', gff)
            for name, content in extra:
                bundle.writestr(name, content)

    def _download(self, arguments):
        arguments = shlex.split(arguments)
        self.assertEqual(arguments[:3], ['download', 'genome', 'accession'])
        self.assertEqual(arguments[arguments.index('--include') + 1], 'protein,gff3')
        destination = arguments[arguments.index('--filename') + 1]
        self._bundle(destination, accession=arguments[3])

    def testSelectionAndValidation(self):
        self.protocol.customSpecies.set('Homo sapiens;Mus musculus,homo sapiens')
        self.assertEqual(self.protocol._species(), ['Homo sapiens', 'Mus musculus'])
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.ncbiAssemblies.set('GCF_000001405.40;GCA_000001635.9')
        self.assertEqual(self.protocol._validate(), [])
        self.protocol.ncbiAssemblies.set('GCF_000001405;NC_002516.2')
        self.assertTrue(self.protocol._validate())
        self.protocol.ncbiAssemblies.set('Latest;Latest;Latest')
        self.assertTrue(self.protocol._validate())
        self.protocol.speciesSelection.set(self.protocol.SPECIES_COMMON)
        self.protocol.commonSpecies.set('Unknown species')
        self.assertTrue(self.protocol._validate())

    def testLatestPrefersRefSeqAndUsesReleaseDate(self):
        reports = [
            dict(accession='GCF_000000001.1', assemblyInfo=dict(releaseDate='2025-03-01')),
            dict(accession='GCF_000000002.1', assembly_info=dict(submission_date='2026-01-01')),
            dict(accession='GCF_invalid', assemblyInfo=dict(releaseDate='2027-01-01'))]
        with patch.object(self.protocol, '_summaryReports', return_value=reports) as summary:
            accession, report = self.protocol._resolve('Homo sapiens', 'Latest')
        self.assertEqual(accession, 'GCF_000000002.1')
        summary.assert_called_once_with('Homo sapiens', 'RefSeq')

    def testGenBankFallbackAndNoAssembly(self):
        report = dict(accession='GCA_000000001.2', assembly_info=dict(assembly_name='Example'))
        with patch.object(self.protocol, '_summaryReports', side_effect=[[], [report]]) as summary:
            self.assertEqual(self.protocol._resolve('Example bacterium', 'Latest'), ('GCA_000000001.2', report))
            self.assertEqual(summary.call_args_list[1].args, ('Example bacterium', 'GenBank'))
        with patch.object(self.protocol, '_summaryReports', return_value=[]):
            with self.assertRaisesRegex(RuntimeError, 'No RefSeq or GenBank'):
                self.protocol._resolve('Unknown species', 'Latest')

    def testExplicitAccessionNeverSubstituted(self):
        accession = 'GCF_000001405.40'
        def response(arguments):
            output = shlex.split(arguments)[-1]
            with open(output, 'w') as handle:
                handle.write(json.dumps(dict(accession='GCF_000001405.41')) + '\n')
        with patch.object(self.protocol, '_datasets', side_effect=response):
            with self.assertRaisesRegex(RuntimeError, 'did not resolve'):
                self.protocol._resolve('Homo sapiens', accession)
        with patch.object(self.protocol, '_accessionReport', return_value=dict(accession=accession)) as summary, \
                patch.object(self.protocol, '_summaryReports') as bySpecies:
            self.assertEqual(self.protocol._resolve('User label', accession.lower())[0], accession)
            summary.assert_called_once_with(accession)
            bySpecies.assert_not_called()

    def testSummaryQuotesSpeciesAndClearsStaleFile(self):
        species = "Example O'Brien"
        output = self.protocol._getTmpPath('ncbi_{}_refseq.jsonl'.format(self.protocol.safeName(species)))
        with open(output, 'w') as handle:
            handle.write('stale content')
        def response(arguments):
            arguments = shlex.split(arguments)
            self.assertEqual(arguments[3], species)
            self.assertIn('--tax-exact-match', arguments)
            self.assertFalse(os.path.exists(output))
            with open(arguments[-1], 'w') as handle:
                handle.write(json.dumps(dict(accession='GCF_000000001.1')) + '\n')
        with patch.object(self.protocol, '_datasets', side_effect=response):
            self.assertEqual(self.protocol._summaryReports(species, 'RefSeq')[0]['accession'], 'GCF_000000001.1')

    def testFastaRejectsEmptyIdsAndSequences(self):
        path = os.path.join(self.directory.name, 'protein.faa')
        for invalid in ('', '>\nMKT\n', '>P1\n', '>P1\n>P2\nMKT\n', 'not FASTA\n'):
            with self.subTest(fasta=invalid):
                with open(path, 'w') as handle:
                    handle.write(invalid)
                with self.assertRaises(RuntimeError):
                    self.protocol._countFasta(path)
        with open(path, 'w') as handle:
            handle.write('>P1 description\nMK\nTA\n\n>P2 description\nMGL\n')
        self.assertEqual(self.protocol._countFasta(path), 2)

    def testArchiveExtractionAndWrongAssembly(self):
        archive = os.path.join(self.directory.name, 'dataset.zip')
        destination = os.path.join(self.directory.name, 'package')
        self._bundle(archive)
        protein, gff = self.protocol._extractZip(archive, destination, 'GCF_000001405.40')
        self.assertEqual(self.protocol._countFasta(protein), 2)
        self.assertTrue(self.protocol.isNonemptyFile(gff))
        with self.assertRaisesRegex(RuntimeError, 'Unexpected assembly'):
            self.protocol._extractZip(archive, destination, 'GCA_000000001.1')

    def testInvalidArchivesDoNotReplaceExistingFiles(self):
        archive = os.path.join(self.directory.name, 'dataset.zip')
        destination = os.path.join(self.directory.name, 'package')
        self._bundle(archive)
        protein, gff = self.protocol._extractZip(archive, destination)
        with open(protein) as handle:
            original = handle.read()
        for options in (dict(gff=None), dict(gff=''), dict(fasta='>empty\n'),
                        dict(extra=[('ncbi_dataset/data/GCF_000001405.40/nested/protein.faa', '>P3\nMKT\n')])):
            with self.subTest(options=options):
                self._bundle(archive, **options)
                with self.assertRaises(RuntimeError):
                    self.protocol._extractZip(archive, destination)
                with open(protein) as handle:
                    self.assertEqual(handle.read(), original)
                self.assertFalse(any(name.startswith('.proteome-') for name in os.listdir(destination)))

    def testTraversalAndSymlinkMembersAreRejected(self):
        archive = os.path.join(self.directory.name, 'dataset.zip')
        destination = os.path.join(self.directory.name, 'package')
        self._bundle(archive, extra=[('ncbi_dataset/data/../../protein.faa', '>P3\nMKT\n')])
        with self.assertRaisesRegex(RuntimeError, 'Unsafe ZIP member'):
            self.protocol._extractZip(archive, destination)
        member = zipfile.ZipInfo('ncbi_dataset/data/GCF_000001405.40/protein.faa')
        member.create_system = 3
        member.external_attr = (stat.S_IFLNK | 0o777) << 16
        with zipfile.ZipFile(archive, 'w') as bundle:
            bundle.writestr(member, '/tmp/target')
            bundle.writestr('ncbi_dataset/data/GCF_000001405.40/genomic.gff', '##gff-version 3\n')
        with self.assertRaisesRegex(RuntimeError, 'Unsupported ZIP member type'):
            self.protocol._extractZip(archive, destination)

    def testManifestRejectsForeignAccessionsAndPaths(self):
        inside = self.protocol._getExtraPath('ncbi_GCF_000001405.40', 'protein.faa')
        good = dict(scientificName='Homo sapiens', accession='GCF_000001405.40',
                    proteinFile=inside, gffFile=None, error=None)
        failed = dict(good, accession=None, proteinFile=None, error='Not found')
        self.protocol._writeManifest([good, failed])
        self.assertEqual(self.protocol._readManifest(), [good, failed])
        self.protocol._writeManifest([dict(good, accession='--help')])
        with self.assertRaisesRegex(RuntimeError, 'Invalid assembly accession'):
            self.protocol._readManifest()
        for path in ('/etc/passwd', self.protocol._getExtraPath('..', 'logs', 'run.log')):
            self.protocol._writeManifest([dict(good, gffFile=path)])
            with self.assertRaisesRegex(RuntimeError, 'outside the protocol folder'):
                self.protocol._readManifest()

    def testWorkflowPartialFailureCacheAndOverwrite(self):
        self.protocol.customSpecies.set('Homo sapiens;Unknown species')
        report = dict(accession='GCF_000001405.40', assemblyInfo=dict(assemblyName='GRCh38'))
        with patch.object(self.protocol, '_resolve', side_effect=[('GCF_000001405.40', report), RuntimeError('Not found')]):
            self.protocol.resolveAssembliesStep()
        with patch.object(self.protocol, '_datasets', side_effect=self._download) as download:
            self.protocol.downloadProteomesStep()
            self.protocol.downloadProteomesStep()
            self.assertEqual(download.call_count, 1)
            self.protocol.overwrite.set(True)
            self.protocol.downloadProteomesStep()
            self.assertEqual(download.call_count, 2)
        entries = self.protocol._readManifest()
        self.assertEqual(entries[0]['proteinCount'], 2)
        self.assertEqual(entries[1]['error'], 'Not found')
        with patch.object(self.protocol, '_defineOutputs') as define:
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputSequences']
        try:
            self.assertEqual(output.getSize(), 2)
            self.assertEqual(output.getFirstItem().getDescription(), 'P1 first protein')
            with open(self.protocol._getExtraPath('protein_provenance.tsv')) as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([row['protein_id'] for row in rows], ['P1', 'P2'])
            self.assertEqual(rows[0]['assembly_accession'], 'GCF_000001405.40')
        finally:
            output.close()

    def testSharedProteinIdsRetainAssemblyProvenance(self):
        self.protocol.customSpecies.set('Homo sapiens;Mus musculus')
        reports = [('GCF_000001405.40', dict(accession='GCF_000001405.40')),
                   ('GCF_000001635.27', dict(accession='GCF_000001635.27'))]
        with patch.object(self.protocol, '_resolve', side_effect=reports):
            self.protocol.resolveAssembliesStep()
        with patch.object(self.protocol, '_datasets', side_effect=self._download):
            self.protocol.downloadProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            self.protocol.createOutputStep()
        output = define.call_args.kwargs['outputSequences']
        try:
            self.assertEqual(output.getSize(), 4)
            self.assertEqual([item.getId() for item in output], ['P1', 'P2', 'P1', 'P2'])
            with open(self.protocol._getExtraPath('protein_provenance.tsv')) as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(len({row['assembly_accession'] for row in rows if row['protein_id'] == 'P1'}), 2)
        finally:
            output.close()

    def testMissingGffSkipsEntryAndAllFailuresAbortOutput(self):
        with patch.object(self.protocol, '_resolve', return_value=('GCF_000001405.40', dict(accession='GCF_000001405.40'))):
            self.protocol.resolveAssembliesStep()
        def download(arguments):
            tokens = shlex.split(arguments)
            self._bundle(tokens[tokens.index('--filename') + 1], gff=None)
        with patch.object(self.protocol, '_datasets', side_effect=download):
            self.protocol.downloadProteomesStep()
        entry = self.protocol._readManifest()[0]
        self.assertIsNotNone(entry['error'])
        self.assertIsNone(entry['proteinFile'])
        self.assertFalse(os.path.exists(self.protocol._getExtraPath('ncbi_GCF_000001405.40', 'ncbi_dataset.zip.part')))
        with patch.object(self.protocol, '_defineOutputs') as define:
            with self.assertRaisesRegex(RuntimeError, 'No complete proteomes'):
                self.protocol.createOutputStep()
            define.assert_not_called()

    def testProteomesKeepPerOrganismMetadataAndFiles(self):
        self.protocol.customSpecies.set('Mycobacterium tuberculosis;Mus musculus')
        reports = [('GCF_000195955.2', dict(accession='GCF_000195955.2', assemblyInfo=dict(assemblyName='ASM19595v2'))),
                   ('GCA_000001635.9', dict(accession='GCA_000001635.9', assemblyInfo=dict(assemblyName='GRCm39')))]
        with patch.object(self.protocol, '_resolve', side_effect=reports):
            self.protocol.resolveAssembliesStep()
        with patch.object(self.protocol, '_datasets', side_effect=self._download):
            self.protocol.downloadProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            self.protocol.createOutputStep()
        proteomes = define.call_args.kwargs['outputProteomes']
        sequences = define.call_args.kwargs['outputSequences']
        try:
            self.assertEqual(proteomes.getSize(), 2)
            self.assertEqual(proteomes.getTotalProteins(), sequences.getSize())
            first, second = proteomes.iterProteomes()
            self.assertEqual(first.getScientificName(), 'Mycobacterium tuberculosis')
            self.assertEqual(first.getAccession(), 'GCF_000195955.2')
            self.assertEqual(first.getAssembly(), 'ASM19595v2')
            self.assertEqual((first.getSource(), second.getSource()), ('RefSeq', 'GenBank'))
            self.assertEqual(first.getProteinCount(), 2)
            # Each organism keeps its own files, so later steps can filter them apart.
            self.assertNotEqual(first.getProteinFile(), second.getProteinFile())
            for proteome in (first, second):
                self.assertEqual(len(proteome.getFiles()), 2)
                for path in proteome.getFiles():
                    self.assertTrue(self.protocol.isNonemptyFile(path))
            self.assertEqual(proteomes.getProteomeByAccession('gca_000001635.9').getScientificName(),
                             'Mus musculus')
            self.assertIsNone(proteomes.getProteomeByAccession('GCF_000000000.1'))
        finally:
            proteomes.close()
            sequences.close()

    def testFailedOrganismsAreNotPublishedAsProteomes(self):
        self.protocol.customSpecies.set('Homo sapiens;Unknown species')
        report = dict(accession='GCF_000001405.40', assemblyInfo=dict(assemblyName='GRCh38'))
        with patch.object(self.protocol, '_resolve',
                          side_effect=[('GCF_000001405.40', report), RuntimeError('Not found')]):
            self.protocol.resolveAssembliesStep()
        with patch.object(self.protocol, '_datasets', side_effect=self._download):
            self.protocol.downloadProteomesStep()
        with patch.object(self.protocol, '_defineOutputs') as define:
            self.protocol.createOutputStep()
        proteomes = define.call_args.kwargs['outputProteomes']
        sequences = define.call_args.kwargs['outputSequences']
        try:
            self.assertEqual([proteome.getScientificName() for proteome in proteomes.iterProteomes()],
                             ['Homo sapiens'])
        finally:
            proteomes.close()
            sequences.close()

    def testProtocolAndWizardRegistration(self):
        from pwem import Domain
        from pwomics.wizards.wizard_genomes import SelectCommonSpeciesWizard
        self.assertIs(Domain.getProtocols()['ProtDownloadProteome'], ProtDownloadProteome)
        self.assertIn((ProtDownloadProteome, ['commonSpecies']), SelectCommonSpeciesWizard._targets)
