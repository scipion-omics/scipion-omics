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

import os
import re
import shutil
import tempfile

from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import EnumParam, IntParam, PathParam, StringParam

from pwomics.protocols.transcriptomics.protocol_download_vep_cache import CACHE_TYPE_CHOICES, VEP_RELEASE, VEPCacheDestinationMixin
from pwomics.utils import utilsVEPCache as vepCache


class ProtImportVEPCache(VEPCacheDestinationMixin, OmicsProtocol):
    """Register an Ensembl VEP cache you already have.

    From a folder: give the cache root (the VEP --dir_cache), a species
    folder or a release folder such as /data/vep/mus_musculus/116_GRCm39.
    Species, cache type, release and assembly are read from the folder
    names (species[_refseq|_merged]/release_assembly) and checked against
    info.txt. When several caches are found, fill in the filters to pick
    one. By default the cache is used in place, which avoids copying
    tens of gigabytes; it can also be copied into the project.

    From an archive: give a VEP cache .tar.gz (as published by Ensembl).
    It is unpacked safely into the project or into a shared cache folder;
    only regular files below one species/release_assembly folder are
    accepted.

    outputCache (VEPCache) feeds the VEP annotation protocol.
    """

    _label = 'import vep cache'

    FROM_DIRECTORY = 0
    FROM_ARCHIVE = 1
    MODE_IN_PLACE = 0
    MODE_COPY = 1

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('importFrom', EnumParam, choices=['Cache folder', 'Cache archive (.tar.gz)'],
                      default=self.FROM_DIRECTORY, label='Import from: ')
        form.addParam('cachePath', PathParam, condition='importFrom == %d' % self.FROM_DIRECTORY,
                      label='Cache folder: ',
                      help='VEP cache root (--dir_cache), species folder or release folder.')
        form.addParam('importMode', EnumParam, choices=['Use in place', 'Copy into the project'],
                      default=self.MODE_IN_PLACE, condition='importFrom == %d' % self.FROM_DIRECTORY,
                      label='Files: ',
                      help='In place keeps the cache where it is; the project then depends on that folder.')
        form.addParam('archivePath', PathParam, condition='importFrom == %d' % self.FROM_ARCHIVE,
                      label='Cache archive: ', help='Ensembl VEP cache .tar.gz file.')
        self._defineDestinationParams(form, condition='importFrom == %d' % self.FROM_ARCHIVE)
        form.addSection(label='Selection')
        form.addParam('species', StringParam, default='', label='Ensembl species (optional): ',
                      help='For example homo_sapiens. Needed only when the folder holds several caches.')
        form.addParam('assembly', StringParam, default='', label='Assembly (optional): ')
        form.addParam('cacheVersion', IntParam, default=None, allowsNull=True, label='Release (optional): ')
        form.addParam('cacheType', EnumParam, choices=['Any'] + CACHE_TYPE_CHOICES, default=0,
                      label='Transcript set: ')

    # ---------------------------------------------------------------------

    def _getFilters(self):
        cacheType = self.cacheType.get()
        return {'species': (self.species.get() or '').strip() or None,
                'assembly': (self.assembly.get() or '').strip() or None,
                'release': self.cacheVersion.get() or None,
                'cacheType': vepCache.CACHE_TYPES[cacheType - 1] if cacheType else None}

    def _selectCache(self):
        """Return the single cache matching the folder and the filters."""
        path = self.cachePath.get() or ''
        if not os.path.isdir(path):
            raise ValueError('Cache folder not found: {}'.format(path))
        found = vepCache.locateCaches(path)
        caches = vepCache.filterCaches(found, **self._getFilters())
        if not found:
            raise ValueError('No VEP cache (species/release_assembly/info.txt) found in {}.'.format(path))
        if len(caches) != 1:
            names = ', '.join('{}/{}_{}'.format(vepCache.getSpeciesDirName(c['species'], c['cacheType']),
                                                c['release'], c['assembly']) for c in (caches or found))
            raise ValueError('{} matching VEP caches; use the selection filters. Found: {}.'.format(
                'Several' if caches else 'No', names))
        return caches[0]

    def _validate(self):
        errors = []
        filters = self._getFilters()
        if filters['species'] and not re.fullmatch(vepCache.SPECIES_PATTERN, filters['species']):
            errors.append('Use an Ensembl species name such as homo_sapiens.')
        if filters['assembly'] and not re.fullmatch(vepCache.ASSEMBLY_PATTERN, filters['assembly']):
            errors.append('Invalid assembly name.')
        if self.importFrom.get() == self.FROM_DIRECTORY:
            try:
                cache = self._selectCache()
            except (OSError, ValueError) as error:
                errors.append(str(error))
            else:
                errors.extend(vepCache.validateCacheDirectory(cache['directory'])[1])
        else:
            archive = self.archivePath.get() or ''
            if not os.path.isfile(archive):
                errors.append('Cache archive not found: {}'.format(archive))
            elif not re.search(r'\.(tar\.gz|tgz)$', archive):
                errors.append('The cache archive must be a .tar.gz file.')
            else:
                parsed = vepCache.parseArchiveName(archive)
                if parsed and not vepCache.filterCaches([dict(parsed, directory=archive)], **filters):
                    errors.append('The archive name ({}) does not match the selection filters.'.format(
                        os.path.basename(archive)))
            self._validateDestination(errors)
        return errors

    def _warnings(self):
        release = self.cacheVersion.get()
        if not release and self.importFrom.get() == self.FROM_ARCHIVE:
            release = (vepCache.parseArchiveName(self.archivePath.get() or '') or {}).get('release')
        if release and release != VEP_RELEASE:
            return ['The installed VEP is release {}; a release {} cache may not be compatible.'.format(
                VEP_RELEASE, release)]
        return []

    # ---------------------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.importStep)
        self._insertFunctionStep(self.createOutputStep)

    def _getResultFile(self):
        return self._getExtraPath('cache_directory.txt')

    def importStep(self):
        os.makedirs(self._getExtraPath(), exist_ok=True)
        if self.importFrom.get() == self.FROM_DIRECTORY:
            directory = self._selectCache()['directory']
            if self.importMode.get() == self.MODE_COPY:
                directory = self._copyIntoProject(directory)
        else:
            directory = self._extractArchive()
        with open(self._getResultFile(), 'w') as handle:
            handle.write(directory)

    def _copyIntoProject(self, directory):
        described = vepCache.describeCacheDirectory(directory)
        speciesDir = vepCache.getSpeciesDirName(described['species'], described['cacheType'])
        root = os.path.abspath(self._getExtraPath('vep_cache'))
        target = os.path.join(root, speciesDir, os.path.basename(directory))
        self._checkFreeSpace(root, sum(os.path.getsize(os.path.join(base, name))
                                       for base, _, names in os.walk(directory) for name in names))
        os.makedirs(root, exist_ok=True)
        work = tempfile.mkdtemp(prefix='.vep_copy_', dir=root)
        try:
            copied = os.path.join(work, 'cache')
            shutil.copytree(directory, copied, symlinks=False)
            vepCache.publishDirectory(copied, target, overwrite=True)
        finally:
            shutil.rmtree(work, ignore_errors=True)
        return target

    def _extractArchive(self):
        archive = self.archivePath.get()
        root = self._getDestinationRoot()
        parsed = vepCache.parseArchiveName(archive)
        expected = None
        if parsed:
            expected = (vepCache.getSpeciesDirName(parsed['species'], parsed['cacheType']),
                        '{}_{}'.format(parsed['release'], parsed['assembly']))
            existing = os.path.join(root, *expected)
            if os.path.isdir(existing) and not self.overwrite.get() \
                    and not vepCache.validateCacheDirectory(existing)[1]:
                self.info('Reusing existing cache: {}'.format(existing))
                return existing
        self._checkFreeSpace(root, 1.1 * os.path.getsize(archive))
        directory = vepCache.extractCacheArchive(archive, root, expected=expected,
                                                 overwrite=self.overwrite.get(), log=self.info)
        found = vepCache.filterCaches([vepCache.describeCacheDirectory(directory)], **self._getFilters())
        if not found:
            raise RuntimeError('The archive cache does not match the selection filters: {}'.format(directory))
        return directory

    def createOutputStep(self):
        with open(self._getResultFile()) as handle:
            directory = handle.read().strip()
        if self.importFrom.get() == self.FROM_DIRECTORY:
            source = 'Imported from folder {}'.format(os.path.abspath(self.cachePath.get()))
        else:
            source = 'Imported from archive {}'.format(os.path.abspath(self.archivePath.get()))
        self._cacheOutput(directory, source=source)

    def _summary(self):
        return self._cacheSummary() or ['Cache not imported yet.']

    def _methods(self):
        if not hasattr(self, 'outputCache'):
            return []
        cache = self.outputCache
        return ['An existing Ensembl VEP cache (release {}, {} {}) was imported.'.format(
            cache.getCacheVersion(), cache.getScientificName(), cache.getAssembly())]
