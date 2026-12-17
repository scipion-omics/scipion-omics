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

import fcntl
import http.client
import json
import os
import re
import shutil
import urllib.error

from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.object import Integer, String
from pyworkflow.protocol.params import BooleanParam, EnumParam, IntParam, PathParam, StringParam

from pwomics.constants import VEP_DIC
from pwomics.objects import VEPCache
from pwomics.protocols.transcriptomics.protocol_download_vcf import ProtDownloadVCF
from pwomics.utils.utilsSpecies import COMMON_SPECIES, getProviderSpeciesName
from pwomics.utils import utilsVEPCache as vepCache

VEP_RELEASE = int(VEP_DIC['version'].split('.')[0])
CACHE_TYPE_CHOICES = ['Ensembl', 'RefSeq', 'Merged (Ensembl + RefSeq)']


class VEPCacheDestinationMixin:
    """Shared destination parameters: project folder or a reusable cache root."""

    DEST_PROJECT = 0
    DEST_SHARED = 1

    @classmethod
    def _defineDestinationParams(cls, form, condition=None):
        form.addParam('destination', EnumParam, choices=['Inside the project', 'Shared cache directory'],
                      default=cls.DEST_PROJECT, condition=condition, label='Store cache: ',
                      help='Caches are large (human: about 27 GB; mouse: about 3 GB). A shared cache '
                           'directory can be reused by every project and by later runs: an existing '
                           'cache for the same species, release and assembly is reused instead of '
                           'being downloaded or unpacked again.')
        sharedCondition = 'destination == %d' % cls.DEST_SHARED
        if condition:
            sharedCondition = '(%s) and %s' % (condition, sharedCondition)
        form.addParam('sharedRoot', PathParam, condition=sharedCondition, label='Shared cache directory: ',
                      help='VEP --dir_cache folder, for example /data/vep_cache. It is created if needed.')
        form.addParam('overwrite', BooleanParam, default=False, condition=condition,
                      label='Replace an existing cache: ',
                      help='Replace a cache with the same species, release and assembly in the destination.')

    def _getDestinationRoot(self):
        if self.destination.get() == self.DEST_SHARED:
            return os.path.abspath(self.sharedRoot.get() or '')
        return os.path.abspath(self._getExtraPath('vep_cache'))

    def _validateDestination(self, errors):
        if self.destination.get() == self.DEST_SHARED:
            root = self.sharedRoot.get()
            if not root:
                errors.append('Select the shared cache directory.')
            elif os.path.exists(root) and not os.path.isdir(root):
                errors.append('The shared cache path is not a directory: {}'.format(root))

    @staticmethod
    def _insideRoot(root, *parts):
        """Join parts below root and refuse any result that escapes it."""
        root = os.path.realpath(root)
        path = os.path.realpath(os.path.join(root, *parts))
        if os.path.commonpath([root, path]) != root:
            raise RuntimeError('Path outside the VEP cache directory: {}'.format(path))
        return path

    @staticmethod
    def _checkFreeSpace(root, required):
        probe = root
        while not os.path.exists(probe):
            probe = os.path.dirname(probe)
        free = shutil.disk_usage(probe).free
        if free < required:
            raise RuntimeError('Not enough free space in {}: {:.1f} GB needed, {:.1f} GB free.'.format(
                probe, required / 1e9, free / 1e9))

    def _cacheOutput(self, cacheDirectory, source, url=None, checksum=None):
        statistics, errors = vepCache.validateCacheDirectory(cacheDirectory)
        if errors:
            raise RuntimeError('; '.join(errors))
        cache = VEPCache(cacheRoot=statistics['root'], species=statistics['species'],
                         scientificName=vepCache.getScientificName(statistics['species']),
                         assembly=statistics['assembly'], cacheVersion=statistics['release'],
                         cacheType=statistics['cacheType'], source=source, url=url, checksum=checksum,
                         regions=statistics['regions'], files=statistics['files'],
                         cacheInfo=json.dumps(statistics['info'], sort_keys=True))
        self._defineOutputs(outputCache=cache)
        return cache

    def _cacheSummary(self):
        if not hasattr(self, 'outputCache'):
            return []
        cache = self.outputCache
        lines = ['Cache: {} ({}), assembly {}, release {}, type {}.'.format(
                     cache.getScientificName(), cache.getSpecies(), cache.getAssembly(),
                     cache.getCacheVersion(), cache.getCacheType()),
                 'Location: {}'.format(cache.getCacheDirectory()),
                 'Sequence regions: {}; files: {}.'.format(cache.getRegions(), cache.getFileCount()),
                 'Source: {}'.format(cache.getSource())]
        if cache.getCacheVersion() != VEP_RELEASE:
            lines.append('Warning: the installed VEP is release {}; use a matching cache.'.format(VEP_RELEASE))
        return lines


class ProtDownloadVEPCache(VEPCacheDestinationMixin, OmicsProtocol):
    """Download an Ensembl VEP indexed cache for offline annotation.

    The archive <species>[_refseq|_merged]_vep_<release>_<assembly>.tar.gz
    is downloaded over HTTPS from the Ensembl FTP site. Interrupted
    transfers are resumed. Its size and BSD checksum are checked against
    the release CHECKSUMS file before it is unpacked. A few archives are
    missing from CHECKSUMS (release 116: yeast, C. elegans, Drosophila);
    they are found in the folder listing and downloaded unverified, with a
    warning. Unpacking accepts
    only regular files below one species/release_assembly folder; the cache
    is published with a rename once info.txt and the sequence regions are
    validated. outputCache (VEPCache) feeds the VEP annotation protocol.

    Leave the assembly empty to use the current reference assembly of a
    common species (GRCh38, GRCm39...) or the only one Ensembl publishes. RefSeq and merged
    caches are generally available for human only. Use a cache release
    matching the installed VEP (116).
    """

    _label = 'download vep cache'

    COMMON_NAMES = list(COMMON_SPECIES)
    SPECIES_CUSTOM = len(COMMON_NAMES)
    PROGRESS_BYTES = 1 << 30

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        # Decided by resolveStep and kept in the project database for the later steps.
        self.resolvedAssembly = String()
        self.archiveUrl = String()
        self.archiveChecksum = Integer()
        self.archiveBlocks = Integer()

    def _defineParams(self, form):
        form.addSection(label='Cache')
        form.addParam('speciesSelection', EnumParam, choices=self.COMMON_NAMES + ['Other species'],
                      default=0, label='Species: ')
        form.addParam('customSpecies', StringParam, default='',
                      condition='speciesSelection == %d' % self.SPECIES_CUSTOM,
                      label='Species name: ',
                      help='Scientific or Ensembl name, for example Canis lupus familiaris or '
                           'canis_lupus_familiaris.')
        form.addParam('assembly', StringParam, default='', label='Assembly (optional): ',
                      help='For example GRCh37. Leave empty to use the current reference '
                           'assembly (GRCh38 for human, GRCm39 for mouse) or, for other species, '
                           'the only assembly published for the release.')
        form.addParam('release', IntParam, default=VEP_RELEASE, label='Ensembl release: ',
                      help='Cache release. It should match the installed VEP ({}).'.format(VEP_RELEASE))
        form.addParam('cacheType', EnumParam, choices=CACHE_TYPE_CHOICES, default=0,
                      label='Transcript set: ',
                      help='Ensembl transcripts, RefSeq transcripts, or both (merged).')
        form.addSection(label='Destination')
        self._defineDestinationParams(form)
        form.addParam('keepArchive', BooleanParam, default=False, label='Keep downloaded archive: ',
                      help='Keep the .tar.gz next to the cache after unpacking it.')

    # ---------------------------------------------------------------------
    # Selection
    # ---------------------------------------------------------------------

    def _getSpecies(self):
        if self.speciesSelection.get() == self.SPECIES_CUSTOM:
            name = (self.customSpecies.get() or '').strip()
            return getProviderSpeciesName(name, 'ensembl') if name else ''
        return COMMON_SPECIES[self.COMMON_NAMES[self.speciesSelection.get()]]['ensembl']

    def _getDefaultAssembly(self):
        if self.speciesSelection.get() == self.SPECIES_CUSTOM:
            return None
        return COMMON_SPECIES[self.COMMON_NAMES[self.speciesSelection.get()]]['assembly']

    def _getCacheType(self):
        return vepCache.CACHE_TYPES[self.cacheType.get()]

    def _validate(self):
        errors = []
        species = self._getSpecies()
        if not re.fullmatch(vepCache.SPECIES_PATTERN, species or ''):
            errors.append('Enter a valid species name.')
        assembly = (self.assembly.get() or '').strip()
        if assembly and not re.fullmatch(vepCache.ASSEMBLY_PATTERN, assembly):
            errors.append('Invalid assembly name: {}'.format(assembly))
        if (self.release.get() or 0) < 1:
            errors.append('The Ensembl release must be positive.')
        self._validateDestination(errors)
        return errors

    def _warnings(self):
        if self.release.get() != VEP_RELEASE:
            return ['The installed VEP is release {}; a release {} cache may not be compatible.'.format(
                VEP_RELEASE, self.release.get())]
        return []

    # ---------------------------------------------------------------------
    # Steps
    # ---------------------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.resolveStep)
        self._insertFunctionStep(self.downloadStep)
        self._insertFunctionStep(self.extractStep)
        self._insertFunctionStep(self.createOutputStep)

    def resolveStep(self):
        species, cacheType, release = self._getSpecies(), self._getCacheType(), self.release.get()
        baseUrl = vepCache.INDEXED_CACHE_URL.format(release=int(release))
        checksums = vepCache.parseChecksums(self._readText(baseUrl + vepCache.CHECKSUMS_NAME))
        available = self._matchArchives(checksums, species, cacheType, release)
        if not available:
            # Ensembl's CHECKSUMS leaves out a few archives that the folder does hold
            # (release 116: yeast, C. elegans and Drosophila). Those are downloaded unverified.
            listed = vepCache.parseArchiveListing(self._readText(baseUrl))
            available = self._matchArchives(dict.fromkeys(listed, (None, None)), species, cacheType, release)
            if available:
                self.warning('Ensembl publishes no checksum for the {} cache of release {}; '
                             'the download cannot be verified.'.format(species, release))
        assembly = (self.assembly.get() or '').strip()
        if not available:
            raise RuntimeError('Ensembl release {} has no {} VEP cache for {}.'.format(release, cacheType, species))
        if assembly and assembly not in available:
            raise RuntimeError('Assembly {} is not available; Ensembl release {} offers: {}.'.format(
                assembly, release, ', '.join(sorted(available))))
        if not assembly and self._getDefaultAssembly() in available:
            assembly = self._getDefaultAssembly()
        if not assembly:
            if len(available) > 1:
                raise RuntimeError('Several assemblies are available ({}); select one.'.format(
                    ', '.join(sorted(available))))
            assembly = next(iter(available))
        if not re.fullmatch(vepCache.ASSEMBLY_PATTERN, assembly):
            raise RuntimeError('Invalid assembly name from Ensembl: {}'.format(assembly))
        name, (checksum, blocks) = available[assembly]
        self.resolvedAssembly.set(assembly)
        self.archiveUrl.set(baseUrl + ProtDownloadVCF._validateUrlComponent(name, 'archive'))
        self.archiveChecksum.set(checksum)
        self.archiveBlocks.set(blocks)
        self._store(self.resolvedAssembly, self.archiveUrl, self.archiveChecksum, self.archiveBlocks)
        self.info('Selected {}{}.'.format(self.archiveUrl.get(), ' ({} KiB)'.format(blocks) if blocks else ''))

    @staticmethod
    def _matchArchives(archives, species, cacheType, release):
        """Assembly -> (archive name, (checksum, blocks)) for one species, cache type and release."""
        available = {}
        for name, checksum in archives.items():
            parsed = vepCache.parseArchiveName(name)
            if parsed and parsed['species'] == species and parsed['cacheType'] == cacheType \
                    and parsed['release'] == release:
                available[parsed['assembly']] = (name, checksum)
        return available

    def _getAssembly(self):
        assembly = self.resolvedAssembly.get() or ''
        if not re.fullmatch(vepCache.ASSEMBLY_PATTERN, assembly):
            raise RuntimeError('No valid assembly was resolved for this cache: {}'.format(assembly))
        return assembly

    def _getChecksum(self):
        """(checksum, blocks) published by Ensembl, or None when the archive has none."""
        if self.archiveChecksum.get() is None:
            return None
        return self.archiveChecksum.get(), self.archiveBlocks.get()

    def _getVersionDirName(self):
        return '{}_{}'.format(int(self.release.get()), self._getAssembly())

    def _getCacheDirectory(self):
        return self._insideRoot(self._getDestinationRoot(),
                                vepCache.getSpeciesDirName(self._getSpecies(), self._getCacheType()),
                                self._getVersionDirName())

    def _getArchivePath(self):
        name = vepCache.getArchiveName(self._getSpecies(), int(self.release.get()), self._getAssembly(),
                                       self._getCacheType())
        return self._insideRoot(self._getDestinationRoot(), '.vep_downloads', name)

    def _isReusable(self):
        if self.overwrite.get():
            return False
        directory = self._getCacheDirectory()
        return os.path.isdir(directory) and not vepCache.validateCacheDirectory(directory)[1]

    def downloadStep(self):
        if self._isReusable():
            self.info('Reusing existing cache: {}'.format(self._getCacheDirectory()))
            return
        archive = self._getArchivePath()
        os.makedirs(os.path.dirname(archive), exist_ok=True)
        expected = self._getChecksum()
        verified = expected is not None
        if os.path.isfile(archive) and (not verified or vepCache.bsdSum(archive) == expected):
            # An archive only gets its final name once the whole download is in.
            self.info('{} archive already present: {}'.format('Verified' if verified else 'Complete', archive))
            return
        # Archive plus unpacked cache must fit (the unpacked cache is about the archive size).
        # Without a CHECKSUMS entry the size is unknown until the server answers.
        if self.archiveBlocks.get():
            self._checkFreeSpace(self._getDestinationRoot(), 2.1 * self.archiveBlocks.get() * 1024)
        with open(archive + '.lock', 'w') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                raise RuntimeError('Another process is downloading {}.'.format(archive))
            self._downloadResumable(self.archiveUrl.get(), archive + '.part')
            checksum = vepCache.bsdSum(archive + '.part') if verified else None
            if verified and checksum != expected:
                os.remove(archive + '.part')
                raise RuntimeError('Checksum mismatch for {}: got {} {}, expected {} {}.'.format(
                    os.path.basename(archive), checksum[0], checksum[1], expected[0], expected[1]))
            os.replace(archive + '.part', archive)
        os.remove(archive + '.lock')
        self.info('Downloaded {}{}.'.format('and verified ' if verified else '', archive))

    def extractStep(self):
        if self._isReusable():
            return
        archive = self._getArchivePath()
        speciesDir = vepCache.getSpeciesDirName(self._getSpecies(), self._getCacheType())
        self.info('Unpacking {}.'.format(archive))
        vepCache.extractCacheArchive(archive, self._getDestinationRoot(),
                                     expected=(speciesDir, self._getVersionDirName()),
                                     overwrite=self.overwrite.get(), log=self.info)
        if not self.keepArchive.get():
            os.remove(archive)
            downloads = os.path.dirname(archive)
            if not os.listdir(downloads):
                os.rmdir(downloads)

    def createOutputStep(self):
        published = self._getChecksum()
        checksum = '{} {}'.format(*published) if published else None
        self._cacheOutput(self._getCacheDirectory(),
                          source='Downloaded from Ensembl' + ('' if checksum else ' (no published checksum)'),
                          url=self.archiveUrl.get(), checksum=checksum)

    # ---------------------------------------------------------------------
    # HTTP
    # ---------------------------------------------------------------------

    @staticmethod
    def _readText(url):
        try:
            with ProtDownloadVCF._openRemoteRequest(url) as response:
                return response.read().decode('utf-8', errors='replace')
        except (OSError, http.client.HTTPException) as error:
            raise RuntimeError('Could not read {}: {}'.format(url, error)) from error

    def _downloadResumable(self, url, partial):
        """Download url into partial, resuming with HTTP ranges after interruptions."""
        attempts = ProtDownloadVCF.HTTP_ATTEMPTS
        for attempt in range(1, attempts + 1):
            offset = os.path.getsize(partial) if os.path.isfile(partial) else 0
            headers = dict(ProtDownloadVCF.HTTP_HEADERS)
            if offset:
                headers['Range'] = 'bytes={}-'.format(offset)
            try:
                with ProtDownloadVCF._openRemoteRequest(url, headers=headers,
                                                        timeout=ProtDownloadVCF.DOWNLOAD_TIMEOUT) as response:
                    total = self._expectedTotal(response, offset)
                    if offset and response.status != 206:
                        offset = 0
                    if total is not None and offset == total:
                        return
                    self._copyResponse(response, partial, offset, total)
                if total is None or os.path.getsize(partial) == total:
                    return
            except urllib.error.HTTPError as error:
                if error.code == 416 and offset:
                    os.remove(partial)
                elif attempt == attempts:
                    raise RuntimeError('Could not download {}: {}'.format(url, error)) from error
            except (OSError, http.client.HTTPException) as error:
                if attempt == attempts:
                    raise RuntimeError('Could not download {}: {}'.format(url, error)) from error
            self.info('Download interrupted; resuming (attempt {} of {}).'.format(attempt + 1, attempts))
        raise RuntimeError('Incomplete download after {} attempts: {}'.format(attempts, url))

    @staticmethod
    def _expectedTotal(response, offset):
        contentRange = response.headers.get('Content-Range')
        if response.status == 206 and contentRange and '/' in contentRange:
            total = contentRange.rsplit('/', 1)[1]
            return int(total) if total.isdigit() else None
        length = response.headers.get('Content-Length')
        return int(length) if length and length.isdigit() else None

    def _copyResponse(self, response, partial, offset, total):
        nextReport = (offset // self.PROGRESS_BYTES + 1) * self.PROGRESS_BYTES
        written = offset
        with open(partial, 'ab' if offset else 'wb') as output:
            for chunk in iter(lambda: response.read(1 << 20), b''):
                output.write(chunk)
                written += len(chunk)
                if written >= nextReport:
                    self.info('Downloaded {:.1f} GB{}.'.format(
                        written / 1e9, ' of {:.1f} GB'.format(total / 1e9) if total else ''))
                    nextReport += self.PROGRESS_BYTES

    # ---------------------------------------------------------------------
    # Information
    # ---------------------------------------------------------------------

    def _summary(self):
        summary = ['Species: {}; release: {}; assembly: {}; transcript set: {}.'.format(
            self._getSpecies(), self.release.get(), self.assembly.get() or 'release default',
            CACHE_TYPE_CHOICES[self.cacheType.get()])]
        return summary + self._cacheSummary()

    def _methods(self):
        if not hasattr(self, 'outputCache'):
            return []
        cache = self.outputCache
        check = ('verified against its published checksum' if cache.getChecksum()
                 else 'not verified, because Ensembl publishes no checksum for it')
        return ['The Ensembl VEP indexed cache release {} for {} ({}) was downloaded from the Ensembl '
                'FTP site and {}.'.format(cache.getCacheVersion(), cache.getScientificName(),
                                          cache.getAssembly(), check)]
