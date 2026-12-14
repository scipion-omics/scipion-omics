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
"""Viewer of the Ensembl VEP caches produced by the download and import
VEP cache protocols."""

import json
import os

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import TableView

from pwomics.constants import VEP_DIC
from pwomics.protocols import ProtDownloadVEPCache, ProtImportVEPCache
from pwomics.utils import utilsVEPCache as vepCache
from .viewer_variants import showSearchableTable

VEP_RELEASE = int(VEP_DIC['version'].split('.')[0])
ANNOTATION_FILES = ('.gz', '.tbi', '.csi')


def cacheRows(cache):
    """(property, value) rows describing a VEPCache and its compatibility with the installed VEP."""
    directory = cache.getCacheDirectory()
    info = cache.getInfoFile()
    release = cache.getCacheVersion()
    try:
        details = json.loads(cache.getCacheInfo() or '{}')
    except ValueError:
        details = {}
    rows = [('Species', '{} ({})'.format(cache.getScientificName() or '?', cache.getSpecies() or '?')),
            ('Assembly', cache.getAssembly()),
            ('Cache release', release),
            ('Installed VEP release', VEP_RELEASE),
            ('Compatibility', 'matches the installed VEP' if release == VEP_RELEASE else
             'different from the installed VEP ({}); annotation may fail or be inconsistent'.format(VEP_RELEASE)),
            ('Transcript set', cache.getCacheType()),
            ('Location', directory),
            ('info.txt', 'present' if info and os.path.isfile(info) else 'MISSING'),
            ('Sequence regions', cache.getRegions()),
            ('Annotation files', cache.getFileCount()),
            ('Source', cache.getSource()),
            ('URL', cache.getUrl()),
            ('Published checksum (BSD sum, KiB)', cache.getChecksum() or 'none published'),
            ('VEP arguments', ' '.join(str(arg) for arg in cache.getVepArguments()))]
    rows.extend(('info.txt: ' + key, value) for key, value in sorted(details.items()))
    return [(label, value) for label, value in rows if value not in (None, '')]


def regionRows(directory):
    """(region, annotation files) for every sequence-region folder of a cache, largest first."""
    rows = []
    with os.scandir(directory) as entries:
        for entry in entries:
            if entry.is_dir():
                with os.scandir(entry.path) as files:
                    count = sum(1 for item in files if item.name.endswith(ANNOTATION_FILES))
                if count:
                    rows.append((entry.name, count))
    return sorted(rows, key=lambda row: (-row[1], row[0]))


class VEPCacheViewer(ProtocolViewer):
    """Ensembl VEP cache: species, assembly, release, transcript set, origin and
    whether it matches the installed VEP, plus the annotated sequence regions
    (their names must match the VCFs that VEP annotates)."""

    _label = 'VEP cache viewer'
    _targets = [ProtDownloadVEPCache, ProtImportVEPCache]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='VEP cache')
        if getattr(self.protocol, 'outputCache', None) is None:
            return
        form.addParam('overview', LabelParam, label='Show cache metadata')
        form.addParam('regions', LabelParam, label='Show sequence regions',
                      help='Folders of the cache, one per chromosome or scaffold, with their '
                           'annotation files. Names must match the VCF sequence names.')

    def _getVisualizeDict(self):
        return {'overview': self._overview, 'regions': self._regions}

    def _cache(self):
        cache = getattr(self.protocol, 'outputCache', None)
        if cache is None:
            raise RuntimeError('This protocol has no VEP cache output yet.')
        return cache

    def _overview(self, paramName=None):
        try:
            rows = cacheRows(self._cache())
        except RuntimeError as error:
            return [self.errorMessage(str(error), 'VEP cache')]
        TableView(headerList=['Property', 'Value'], dataList=rows, title='VEP cache metadata',
                  height=len(rows), width=1000)
        return []

    def _regions(self, paramName=None):
        try:
            directory = self._cache().getCacheDirectory()
            if not directory or not os.path.isdir(directory):
                raise RuntimeError('VEP cache folder not found: {}'.format(directory))
            rows = regionRows(directory)
        except (RuntimeError, OSError) as error:
            return [self.errorMessage(str(error), 'Sequence regions')]
        statistics, errors = vepCache.validateCacheDirectory(directory)
        title = 'Sequence regions of {} {} (release {}): {} regions, {} files{}'.format(
            statistics.get('species', '?'), statistics.get('assembly', '?'), statistics.get('release', '?'),
            len(rows), sum(count for _, count in rows), '; ' + '; '.join(errors) if errors else '')
        showSearchableTable(self.getTkRoot(), title, ['Region', 'Annotation files'], rows)
        return []
