# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import io
import os
import random
import subprocess
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from pwomics.objects import VCFFile, VEPCache
from pwomics.protocols import ProtDownloadVEPCache, ProtImportVEPCache, ProtVEP
from pwomics.utils import utilsVEPCache as vepCache

INFO = '# fixture\nspecies\tmus_musculus\nassembly\tGRCm39\nsource_gencode\tGENCODE M37\nsift\tb\n'


def writeCache(root, speciesDir='mus_musculus', version='116_GRCm39', info=INFO):
    directory = os.path.join(root, speciesDir, version)
    os.makedirs(os.path.join(directory, '1'))
    with open(os.path.join(directory, 'info.txt'), 'w') as handle:
        handle.write(info)
    with open(os.path.join(directory, '1', '1-1000000.gz'), 'wb') as handle:
        handle.write(b'fixture')
    return directory


def addMember(tar, name, data=b'', kind=tarfile.REGTYPE, linkname=''):
    member = tarfile.TarInfo(name)
    member.type = kind
    member.linkname = linkname
    member.size = len(data) if kind == tarfile.REGTYPE else 0
    tar.addfile(member, io.BytesIO(data) if kind == tarfile.REGTYPE else None)


def validMembers():
    return [('mus_musculus', b'', tarfile.DIRTYPE), ('mus_musculus/116_GRCm39', b'', tarfile.DIRTYPE),
            ('mus_musculus/116_GRCm39/info.txt', INFO.encode()),
            ('mus_musculus/116_GRCm39/1/1-1000000.gz', b'fixture')]


class TestVEPCacheHelpers(unittest.TestCase):
    """Archive names, checksums, info.txt parsing and safe unpacking."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='test_vep_cache_')
        self.addCleanup(self.work.cleanup)

    def path(self, *parts):
        return os.path.join(self.work.name, *parts)

    def testArchiveNames(self):
        self.assertEqual(vepCache.parseArchiveName('homo_sapiens_merged_vep_116_GRCh38.tar.gz'),
                         {'species': 'homo_sapiens', 'cacheType': 'merged', 'release': 116, 'assembly': 'GRCh38'})
        self.assertEqual(vepCache.parseArchiveName('canis_lupus_familiaris_vep_116_ROS_Cfam_1.0.tar.gz')['species'],
                         'canis_lupus_familiaris')
        self.assertEqual(vepCache.parseArchiveName('/x/mus_musculus_vep_116_GRCm39.tar.gz')['cacheType'], 'ensembl')
        self.assertIsNone(vepCache.parseArchiveName('mus_musculus_116_GRCm39.tar.gz'))
        self.assertEqual(vepCache.getArchiveName('homo_sapiens', 116, 'GRCh38', 'refseq'),
                         'homo_sapiens_refseq_vep_116_GRCh38.tar.gz')
        self.assertEqual(vepCache.parseSpeciesDirName('homo_sapiens_refseq'), ('homo_sapiens', 'refseq'))
        self.assertEqual(vepCache.getScientificName('mus_musculus'), 'Mus musculus')
        self.assertEqual(vepCache.getScientificName('canis_lupus_familiaris'), 'Canis lupus familiaris')

    def testArchiveListing(self):
        # Shape of the Ensembl FTP folder listing (Apache index).
        html = ('<a href="?C=N;O=D">Name</a> <a href="/pub/release-116/variation/">Parent Directory</a>\n'
                '<a href="CHECKSUMS">CHECKSUMS</a>\n'
                '<a href="saccharomyces_cerevisiae_vep_116_R64-1-1.tar.gz">saccharomyces_cer..&gt;</a>\n'
                '<a href="homo_sapiens_refseq_vep_116_GRCh38.tar.gz">homo_sapiens_ref..&gt;</a>\n')
        self.assertEqual(vepCache.parseArchiveListing(html), {'saccharomyces_cerevisiae_vep_116_R64-1-1.tar.gz',
                                                              'homo_sapiens_refseq_vep_116_GRCh38.tar.gz'})
        self.assertEqual(vepCache.parseArchiveListing(''), set())

    def testChecksums(self):
        text = ('56036 26996736 homo_sapiens_vep_116_GRCh38.tar.gz\n'
                '46365 2736190 mus_musculus_vep_116_GRCm39.tar.gz\nnot a checksum line\n')
        self.assertEqual(vepCache.parseChecksums(text)['mus_musculus_vep_116_GRCm39.tar.gz'], (46365, 2736190))
        path = self.path('random.bin')
        rng = random.Random(7)
        with open(path, 'wb') as handle:
            handle.write(bytes(rng.getrandbits(8) for _ in range(5000)))
        expected = subprocess.run(['sum', '-r', path], stdout=subprocess.PIPE, universal_newlines=True,
                                  check=True).stdout.split()
        self.assertEqual(vepCache.bsdSumPython(path), (int(expected[0]), int(expected[1])))
        self.assertEqual(vepCache.bsdSum(path), vepCache.bsdSumPython(path))

    def testLocateAndValidate(self):
        root = self.path('root')
        mouse = writeCache(root)
        writeCache(root, 'homo_sapiens_merged', '116_GRCh38', info='species\thomo_sapiens\nassembly\tGRCh38\n')
        caches = vepCache.locateCaches(root)
        self.assertEqual(len(caches), 2)
        self.assertEqual(vepCache.locateCaches(os.path.join(root, 'mus_musculus'))[0]['directory'], mouse)
        self.assertEqual(vepCache.locateCaches(mouse)[0]['root'], root)
        human = vepCache.filterCaches(caches, cacheType='merged')
        self.assertEqual([(c['species'], c['release'], c['assembly']) for c in human],
                         [('homo_sapiens', 116, 'GRCh38')])
        statistics, errors = vepCache.validateCacheDirectory(mouse)
        self.assertEqual(errors, [])
        self.assertEqual((statistics['regions'], statistics['files']), (1, 1))
        self.assertEqual(statistics['info']['source_gencode'], 'GENCODE M37')
        bad = writeCache(self.path('bad'), info='species\tmus_musculus\nassembly\tGRCm38\n')
        self.assertTrue(any('assembly' in error for error in vepCache.validateCacheDirectory(bad)[1]))

    def makeArchive(self, name, members):
        path = self.path(name)
        with tarfile.open(path, 'w:gz') as tar:
            for member in members:
                addMember(tar, *member)
        return path

    def testExtract(self):
        archive = self.makeArchive('mus_musculus_vep_116_GRCm39.tar.gz', validMembers())
        root = self.path('dest')
        writeCache(root, 'mus_musculus', '115_GRCm39')
        directory = vepCache.extractCacheArchive(archive, root, expected=('mus_musculus', '116_GRCm39'))
        self.assertEqual(directory, os.path.join(root, 'mus_musculus', '116_GRCm39'))
        self.assertTrue(os.path.isfile(os.path.join(root, 'mus_musculus', '115_GRCm39', 'info.txt')))
        self.assertEqual([name for name in os.listdir(root) if name.startswith('.')], [])
        with self.assertRaisesRegex(RuntimeError, 'already exists'):
            vepCache.extractCacheArchive(archive, root)
        self.assertEqual(vepCache.extractCacheArchive(archive, root, overwrite=True), directory)

    def testUnsafeArchives(self):
        cases = {'traversal': [('mus_musculus/116_GRCm39/../../evil.txt', b'x')],
                 'absolute': [('/tmp/evil.txt', b'x')],
                 'symlink': [('mus_musculus/116_GRCm39/link', b'', tarfile.SYMTYPE, '/etc/passwd')],
                 'other cache': [('homo_sapiens/116_GRCh38/info.txt', b'x')],
                 'top file': [('evil.txt', b'x')]}
        for label, members in cases.items():
            with self.subTest(label):
                archive = self.makeArchive(label + '.tar.gz', validMembers() + members)
                root = self.path('dest_' + label.replace(' ', '_'))
                with self.assertRaises(RuntimeError):
                    vepCache.extractCacheArchive(archive, root)
                self.assertFalse(os.path.exists(os.path.join(root, 'mus_musculus')))
                self.assertFalse(os.path.exists(self.path('evil.txt')))
        archive = self.makeArchive('noinfo.tar.gz', validMembers()[:2] + [validMembers()[3]])
        with self.assertRaisesRegex(RuntimeError, 'info.txt'):
            vepCache.extractCacheArchive(archive, self.path('dest_noinfo'))


class FakeResponse(io.BytesIO):
    def __init__(self, data, status=200, headers=None):
        super().__init__(data)
        self.status = status
        self.headers = headers or {}


class TestDownloadVEPCache(unittest.TestCase):
    """Release selection, resumed download, checksum and unpacking (network mocked)."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='test_download_vep_cache_')
        self.addCleanup(self.work.cleanup)
        self.protocol = ProtDownloadVEPCache(workingDir=self.work.name)
        os.makedirs(self.protocol._getExtraPath())
        self.protocol.speciesSelection.set(ProtDownloadVEPCache.COMMON_NAMES.index('Mus musculus'))
        source = os.path.join(self.work.name, 'source')
        os.makedirs(source)
        self.archive = os.path.join(source, 'mus_musculus_vep_116_GRCm39.tar.gz')
        with tarfile.open(self.archive, 'w:gz') as tar:
            for member in validMembers():
                addMember(tar, *member)
        with open(self.archive, 'rb') as handle:
            self.data = handle.read()
        checksum, blocks = vepCache.bsdSum(self.archive)
        self.checksums = ('{} {} mus_musculus_vep_116_GRCm39.tar.gz\n'
                          '1 1 homo_sapiens_vep_116_GRCh38.tar.gz\n'.format(checksum, blocks))
        self.listing = ''.join('<a href="{0}">{0}</a>\n'.format(name) for name in (
            'CHECKSUMS', 'mus_musculus_vep_116_GRCm39.tar.gz', 'homo_sapiens_vep_116_GRCh38.tar.gz'))
        self.requests = []

    def fakeOpen(self, url, headers=None, method=None, timeout=None):
        self.requests.append((url, dict(headers or {})))
        if url.endswith('CHECKSUMS'):
            return FakeResponse(self.checksums.encode())
        if url.endswith('/'):
            return FakeResponse(self.listing.encode())
        rangeHeader = (headers or {}).get('Range')
        if rangeHeader:
            start = int(rangeHeader.split('=')[1].rstrip('-'))
            return FakeResponse(self.data[start:], 206, {'Content-Range': 'bytes {}-{}/{}'.format(
                start, len(self.data) - 1, len(self.data))})
        return FakeResponse(self.data, 200, {'Content-Length': str(len(self.data))})

    def run(self, result=None):
        with patch('pwomics.protocols.transcriptomics.protocol_download_vep_cache.ProtDownloadVCF._openRemoteRequest',
                   side_effect=self.fakeOpen):
            return super().run(result)

    def runSteps(self):
        outputs = {}
        with patch.object(self.protocol, '_defineOutputs', side_effect=lambda **kw: outputs.update(kw)):
            self.protocol.resolveStep()
            self.protocol.downloadStep()
            self.protocol.extractStep()
            self.protocol.createOutputStep()
        return outputs['outputCache']

    def testDownloadIntoProject(self):
        self.assertEqual(self.protocol._validate(), [])
        cache = self.runSteps()
        self.assertEqual((cache.getSpecies(), cache.getAssembly(), cache.getCacheVersion(), cache.getCacheType()),
                         ('mus_musculus', 'GRCm39', 116, 'ensembl'))
        self.assertTrue(os.path.isfile(cache.getInfoFile()))
        self.assertTrue(cache.getCacheRoot().startswith(os.path.abspath(self.protocol._getExtraPath())))
        self.assertEqual(cache.getVepArguments()[-2:], ['--assembly', 'GRCm39'])
        self.assertFalse(os.path.exists(os.path.join(cache.getCacheRoot(), '.vep_downloads')))
        self.assertTrue(self.requests[1][0].endswith('/release-116/variation/indexed_vep_cache/'
                                                     'mus_musculus_vep_116_GRCm39.tar.gz'))

    def testResumeAndReuseSharedCache(self):
        shared = os.path.join(self.work.name, 'shared')
        self.protocol.destination.set(ProtDownloadVEPCache.DEST_SHARED)
        self.protocol.sharedRoot.set(shared)
        self.protocol.keepArchive.set(True)
        partial = os.path.join(shared, '.vep_downloads', 'mus_musculus_vep_116_GRCm39.tar.gz.part')
        os.makedirs(os.path.dirname(partial))
        with open(partial, 'wb') as handle:
            handle.write(self.data[:100])
        cache = self.runSteps()
        self.assertEqual(self.requests[1][1].get('Range'), 'bytes=100-')
        self.assertEqual(cache.getCacheRoot(), shared)
        self.assertTrue(os.path.isfile(partial[:-len('.part')]))
        self.requests.clear()
        self.runSteps()
        self.assertEqual(len(self.requests), 1)  # only CHECKSUMS: existing cache reused

    def testChecksumMismatchAndMissingAssembly(self):
        self.checksums = '1 1 mus_musculus_vep_116_GRCm39.tar.gz\n'
        self.protocol.resolveStep()
        with self.assertRaisesRegex(RuntimeError, 'Checksum mismatch'):
            self.protocol.downloadStep()
        self.protocol.assembly.set('GRCm38')
        with self.assertRaisesRegex(RuntimeError, 'offers: GRCm39'):
            self.protocol.resolveStep()
        self.protocol.cacheType.set(2)
        self.protocol.assembly.set('')
        with self.assertRaisesRegex(RuntimeError, 'no merged VEP cache'):
            self.protocol.resolveStep()

    def testArchiveMissingFromChecksums(self):
        # Ensembl's CHECKSUMS can leave out an archive the folder holds (yeast in release 116).
        self.checksums = '1 1 homo_sapiens_vep_116_GRCh38.tar.gz\n'
        cache = self.runSteps()
        self.assertEqual((cache.getSpecies(), cache.getAssembly()), ('mus_musculus', 'GRCm39'))
        self.assertIsNone(cache.getChecksum())
        self.assertIn('no published checksum', cache.getSource())
        self.assertTrue(self.requests[1][0].endswith('/indexed_vep_cache/'))
        self.assertTrue(self.requests[2][0].endswith('mus_musculus_vep_116_GRCm39.tar.gz'))
        self.listing = ''
        with self.assertRaisesRegex(RuntimeError, 'no ensembl VEP cache for mus_musculus'):
            self.protocol.resolveStep()

    def testValidation(self):
        self.protocol.speciesSelection.set(ProtDownloadVEPCache.SPECIES_CUSTOM)
        self.protocol.customSpecies.set('Canis lupus familiaris')
        self.assertEqual(self.protocol._getSpecies(), 'canis_lupus_familiaris')
        self.protocol.customSpecies.set('../etc')
        self.protocol.destination.set(ProtDownloadVEPCache.DEST_SHARED)
        self.assertEqual(len(self.protocol._validate()), 2)
        self.protocol.release.set(115)
        self.assertEqual(len(self.protocol._warnings()), 1)
        root = os.path.join(self.work.name, 'root')
        self.assertEqual(ProtDownloadVEPCache._insideRoot(root, 'mus_musculus', '116_GRCm39'),
                         os.path.join(os.path.realpath(root), 'mus_musculus', '116_GRCm39'))
        with self.assertRaisesRegex(RuntimeError, 'outside the VEP cache directory'):
            ProtDownloadVEPCache._insideRoot(root, '..', 'etc')


class TestImportVEPCache(unittest.TestCase):
    """Folder (in place / copy) and archive imports."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='test_import_vep_cache_')
        self.addCleanup(self.work.cleanup)
        self.protocol = ProtImportVEPCache(workingDir=os.path.join(self.work.name, 'run'))
        os.makedirs(self.protocol._getExtraPath())
        self.root = os.path.join(self.work.name, 'cache')
        self.mouse = writeCache(self.root)
        writeCache(self.root, 'homo_sapiens', '116_GRCh38', info='species\thomo_sapiens\nassembly\tGRCh38\n')

    def runSteps(self):
        outputs = {}
        with patch.object(self.protocol, '_defineOutputs', side_effect=lambda **kw: outputs.update(kw)):
            self.protocol.importStep()
            self.protocol.createOutputStep()
        return outputs['outputCache']

    def testFolderInPlace(self):
        self.protocol.cachePath.set(self.root)
        self.assertTrue(any('Several' in error for error in self.protocol._validate()))
        self.protocol.species.set('mus_musculus')
        self.assertEqual(self.protocol._validate(), [])
        cache = self.runSteps()
        self.assertEqual(cache.getCacheDirectory(), self.mouse)
        self.assertEqual(cache.getCacheRoot(), self.root)
        self.assertEqual(cache.getRegions(), 1)

    def testFolderCopy(self):
        self.protocol.cachePath.set(self.mouse)
        self.protocol.importMode.set(ProtImportVEPCache.MODE_COPY)
        cache = self.runSteps()
        self.assertTrue(cache.getCacheDirectory().startswith(os.path.abspath(self.protocol._getExtraPath())))
        self.assertTrue(os.path.isfile(cache.getInfoFile()))

    def testArchive(self):
        archive = os.path.join(self.work.name, 'mus_musculus_vep_116_GRCm39.tar.gz')
        with tarfile.open(archive, 'w:gz') as tar:
            tar.add(os.path.join(self.root, 'mus_musculus'), arcname='mus_musculus')
        self.protocol.importFrom.set(ProtImportVEPCache.FROM_ARCHIVE)
        self.protocol.archivePath.set(archive)
        self.protocol.species.set('homo_sapiens')
        self.assertTrue(any('filters' in error for error in self.protocol._validate()))
        self.protocol.species.set('')
        self.assertEqual(self.protocol._validate(), [])
        cache = self.runSteps()
        self.assertEqual((cache.getSpecies(), cache.getAssembly()), ('mus_musculus', 'GRCm39'))
        self.assertTrue(cache.getCacheDirectory().startswith(os.path.abspath(self.protocol._getExtraPath())))


class TestVEPWithCacheObject(unittest.TestCase):
    """ProtVEP takes root, species, assembly, release and flags from a VEPCache."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='test_vep_cache_object_')
        self.addCleanup(self.work.cleanup)
        root = os.path.join(self.work.name, 'cache')
        writeCache(root, 'homo_sapiens_merged', '116_GRCh38', info='species\thomo_sapiens\nassembly\tGRCh38\n')
        self.protocol = ProtVEP(workingDir=os.path.join(self.work.name, 'run'))
        vcf = os.path.join(self.work.name, 'input.vcf')
        with open(vcf, 'w') as handle:
            handle.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
                         '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        self.protocol.inputVCF.set(VCFFile(filename=vcf, scientificName='Homo sapiens', assembly='GRCh38'))
        self.cache = VEPCache(cacheRoot=root, species='homo_sapiens', assembly='GRCh38', cacheVersion=116,
                              cacheType='merged')
        self.protocol.inputCache.set(self.cache)

    def testSettingsAndValidation(self):
        self.assertEqual(self.protocol.cacheSource.get(), ProtVEP.CACHE_FROM_OBJECT)
        self.assertEqual(self.protocol._validate(), [])
        settings = self.protocol._getCacheSettings()
        self.assertEqual(settings['flags'], ['--merged'])
        self.assertEqual(settings['speciesDir'], 'homo_sapiens_merged')
        self.assertIn('--merged', self.cache.getVepArguments())
        self.cache._assembly.set('GRCh37')
        errors = self.protocol._validate()
        self.assertIn('VCF and VEP assemblies differ.', errors)
        self.protocol.inputCache.set(None)
        self.assertEqual(self.protocol._validate(), ['Select a VEP cache.'])


class TestVEPCacheViewer(unittest.TestCase):
    """Rows shown by the VEP cache viewer."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='test_vep_cache_viewer_')
        self.addCleanup(self.work.cleanup)

    def testRows(self):
        from pwomics.viewers.viewer_vep_cache import VEP_RELEASE, VEPCacheViewer, cacheRows, regionRows
        directory = writeCache(self.work.name, version='{}_GRCm39'.format(VEP_RELEASE - 1))
        os.makedirs(os.path.join(directory, '2'))
        for name in ('2-1000000.gz', '2-2000000.gz', 'notes.txt'):
            with open(os.path.join(directory, '2', name), 'wb') as handle:
                handle.write(b'fixture')
        os.makedirs(os.path.join(directory, 'empty'))
        self.assertEqual(regionRows(directory), [('2', 2), ('1', 1)])

        cache = VEPCache(cacheRoot=self.work.name, species='mus_musculus', scientificName='Mus musculus',
                         assembly='GRCm39', cacheVersion=VEP_RELEASE - 1, cacheType='ensembl',
                         source='Imported', regions=2, files=3, cacheInfo='{"sift": "b"}')
        rows = dict(cacheRows(cache))
        self.assertEqual(rows['info.txt'], 'present')
        self.assertIn('different from the installed VEP', rows['Compatibility'])
        self.assertEqual(rows['Published checksum (BSD sum, KiB)'], 'none published')
        self.assertEqual(rows['info.txt: sift'], 'b')
        self.assertIn('--dir_cache', rows['VEP arguments'])
        self.assertNotIn('URL', rows)
        self.assertEqual(set(VEPCacheViewer._targets), {ProtDownloadVEPCache, ProtImportVEPCache})
