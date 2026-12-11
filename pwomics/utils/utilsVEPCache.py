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
"""Helpers shared by the VEP cache download and import protocols.

An Ensembl VEP cache root (the ``--dir_cache`` directory) contains one
folder per species and cache type (``homo_sapiens``, ``homo_sapiens_refseq``
or ``homo_sapiens_merged``). Each of them holds one folder per release and
assembly (``116_GRCh38``) with an ``info.txt`` metadata file and one folder
per sequence region. These helpers locate, validate and unpack that layout.
"""

import os
import re
import shutil
import subprocess
import tarfile
import tempfile

from pwomics.utils.utilsSpecies import COMMON_SPECIES

CACHE_ENSEMBL = 'ensembl'
CACHE_REFSEQ = 'refseq'
CACHE_MERGED = 'merged'
CACHE_TYPES = (CACHE_ENSEMBL, CACHE_REFSEQ, CACHE_MERGED)

INDEXED_CACHE_URL = 'https://ftp.ensembl.org/pub/release-{release}/variation/indexed_vep_cache/'
CHECKSUMS_NAME = 'CHECKSUMS'
INFO_FILE = 'info.txt'

SPECIES_PATTERN = r'[a-z][a-z0-9_]*[a-z0-9]'
# Lazy form: lets the optional _refseq/_merged suffix win over the species name.
_LAZY_SPECIES = r'[a-z][a-z0-9_]*?[a-z0-9]'
ASSEMBLY_PATTERN = r'[A-Za-z0-9][A-Za-z0-9_.-]*'
ARCHIVE_RE = re.compile(r'^(?P<species>{})(?:_(?P<type>refseq|merged))?_vep_(?P<release>\d+)_'
                        r'(?P<assembly>{})\.(?:tar\.gz|tgz)$'.format(_LAZY_SPECIES, ASSEMBLY_PATTERN))
VERSION_DIR_RE = re.compile(r'^(?P<release>\d+)_(?P<assembly>{})$'.format(ASSEMBLY_PATTERN))
SPECIES_DIR_RE = re.compile(r'^(?P<species>{})(?:_(?P<type>refseq|merged))?$'.format(_LAZY_SPECIES))


def getSpeciesDirName(species, cacheType=CACHE_ENSEMBL):
    """Folder name VEP uses for a species and cache type."""
    if cacheType not in CACHE_TYPES:
        raise ValueError('Unknown VEP cache type: {}'.format(cacheType))
    return species if cacheType == CACHE_ENSEMBL else '{}_{}'.format(species, cacheType)


def parseSpeciesDirName(name):
    """Split a species folder name into (species, cacheType)."""
    match = SPECIES_DIR_RE.fullmatch(name or '')
    if not match:
        return None
    return match.group('species'), match.group('type') or CACHE_ENSEMBL


def getArchiveName(species, release, assembly, cacheType=CACHE_ENSEMBL):
    return '{}_vep_{}_{}.tar.gz'.format(getSpeciesDirName(species, cacheType), release, assembly)


def parseArchiveName(name):
    """Return species, cacheType, release and assembly encoded in an archive name."""
    match = ARCHIVE_RE.fullmatch(os.path.basename(name or ''))
    if not match:
        return None
    return {'species': match.group('species'), 'cacheType': match.group('type') or CACHE_ENSEMBL,
            'release': int(match.group('release')), 'assembly': match.group('assembly')}


def getScientificName(species):
    """Scientific name for an Ensembl species identifier (mus_musculus -> Mus musculus)."""
    for name, info in COMMON_SPECIES.items():
        if info.get('ensembl') == species:
            return name
    words = (species or '').split('_')
    return ' '.join([words[0].capitalize()] + words[1:]) if species else ''


def parseChecksums(text):
    """Parse an Ensembl CHECKSUMS file: ``checksum blocks name`` per line."""
    checksums = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) == 3 and fields[0].isdigit() and fields[1].isdigit():
            checksums[fields[2]] = (int(fields[0]), int(fields[1]))
    return checksums


def parseArchiveListing(html):
    """Cache archive names linked from an Ensembl FTP folder listing (HTML)."""
    names = set()
    for href in re.findall(r'href="([^"?#/]+)"', html or ''):
        if parseArchiveName(href):
            names.add(href)
    return names


def bsdSumPython(path, chunkSize=1 << 20):
    """BSD 16-bit rotating checksum and 1 KiB block count (``sum -r``)."""
    checksum, size = 0, 0
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(chunkSize), b''):
            size += len(chunk)
            for byte in chunk:
                checksum = ((checksum >> 1) | ((checksum & 1) << 15)) + byte
                checksum &= 0xffff
    return checksum, (size + 1023) // 1024


def bsdSum(path):
    """Like bsdSumPython but uses coreutils ``sum -r`` when available (fast for large caches)."""
    program = shutil.which('sum')
    if program:
        try:
            fields = subprocess.run([program, '-r', path], check=True, stdout=subprocess.PIPE,
                                    universal_newlines=True).stdout.split()
            return int(fields[0]), int(fields[1])
        except (OSError, subprocess.CalledProcessError, ValueError, IndexError):
            pass
    return bsdSumPython(path)


def readCacheInfo(path):
    """Read a VEP info.txt the way VEP does: tab-separated key/value, '#' comments."""
    info = {}
    with open(path, errors='replace') as handle:
        for line in handle:
            line = line.rstrip('\r\n')
            if not line or line.startswith('#') or '\t' not in line:
                continue
            key, value = line.split('\t', 1)
            info[key] = value
    return info


def describeCacheDirectory(directory):
    """Return metadata of one species/release_assembly cache folder."""
    speciesDir = os.path.basename(os.path.dirname(os.path.normpath(directory)))
    versionDir = os.path.basename(os.path.normpath(directory))
    speciesInfo = parseSpeciesDirName(speciesDir)
    versionInfo = VERSION_DIR_RE.fullmatch(versionDir)
    if speciesInfo is None or versionInfo is None:
        return None
    return {'root': os.path.dirname(os.path.dirname(os.path.normpath(directory))),
            'directory': os.path.normpath(directory),
            'species': speciesInfo[0], 'cacheType': speciesInfo[1],
            'release': int(versionInfo.group('release')), 'assembly': versionInfo.group('assembly')}


def locateCaches(path):
    """Find caches below a cache root, a species folder or a release folder."""
    path = os.path.abspath(path)
    if os.path.isfile(os.path.join(path, INFO_FILE)):
        candidates = [path]
    else:
        candidates = []
        for depth in (1, 2):
            for current, _, files in _walkDepth(path, depth):
                if INFO_FILE in files:
                    candidates.append(current)
            if candidates:
                break
    caches = [describeCacheDirectory(candidate) for candidate in sorted(candidates)]
    return [cache for cache in caches if cache]


def _walkDepth(path, depth):
    """Yield (dir, subdirs, files) exactly ``depth`` levels below path."""
    level = [path]
    for _ in range(depth):
        level = [os.path.join(parent, name) for parent in level if os.path.isdir(parent)
                 for name in sorted(os.listdir(parent))
                 if not name.startswith('.') and os.path.isdir(os.path.join(parent, name))]
    for current in level:
        names = os.listdir(current)
        yield current, [n for n in names if os.path.isdir(os.path.join(current, n))], \
            [n for n in names if os.path.isfile(os.path.join(current, n))]


def filterCaches(caches, species=None, assembly=None, release=None, cacheType=None):
    return [cache for cache in caches
            if (not species or cache['species'] == species)
            and (not assembly or cache['assembly'] == assembly)
            and (not release or cache['release'] == int(release))
            and (not cacheType or cache['cacheType'] == cacheType)]


def validateCacheDirectory(directory):
    """Check a release folder; return (statistics, errors)."""
    errors = []
    described = describeCacheDirectory(directory)
    infoPath = os.path.join(directory, INFO_FILE)
    if described is None:
        return {}, ['Not a VEP cache folder (expected <species>/<release>_<assembly>): {}'.format(directory)]
    if not os.path.isfile(infoPath):
        return {}, ['VEP cache info.txt not found: {}'.format(infoPath)]
    info = readCacheInfo(infoPath)
    if info.get('assembly') and info['assembly'] != described['assembly']:
        errors.append('info.txt assembly {} does not match folder assembly {}.'.format(
            info['assembly'], described['assembly']))
    if info.get('species') and info['species'] not in (described['species'],
                                                       getSpeciesDirName(described['species'],
                                                                         described['cacheType'])):
        errors.append('info.txt species {} does not match folder species {}.'.format(
            info['species'], described['species']))
    regions, files = 0, 0
    for name in os.listdir(directory):
        sub = os.path.join(directory, name)
        if os.path.isdir(sub):
            count = sum(1 for item in os.listdir(sub) if item.endswith('.gz') or item.endswith('.tbi')
                        or item.endswith('.csi'))
            if count:
                regions += 1
                files += count
    if not regions:
        errors.append('VEP cache contains no annotated sequence regions: {}'.format(directory))
    statistics = dict(described, regions=regions, files=files,
                      info={key: value for key, value in info.items()
                            if key in ('species', 'assembly', 'sift', 'polyphen', 'var_type', 'regulatory')
                            or key.startswith('source_')})
    return statistics, errors


def _safeMemberParts(name):
    parts = [part for part in name.replace('\\', '/').split('/') if part not in ('', '.')]
    if name.startswith('/') or any(part == '..' for part in parts):
        raise RuntimeError('Unsafe path in VEP cache archive: {}'.format(name))
    return parts


def extractCacheArchive(archive, destinationRoot, expected=None, overwrite=False, log=None):
    """Unpack a VEP cache archive into destinationRoot without path traversal.

    Only regular files and folders below one ``species/release_assembly``
    folder are accepted. ``expected`` optionally gives that (speciesDir,
    versionDir) pair. The result is published with a rename only after
    the archive was read completely and contains info.txt. An existing cache
    is replaced only when overwrite is True. Returns the release folder.
    """
    os.makedirs(destinationRoot, exist_ok=True)
    work = tempfile.mkdtemp(prefix='.vep_extract_', dir=destinationRoot)
    top = tuple(expected) if expected else None
    count = 0
    try:
        with tarfile.open(archive, 'r|gz') as tar:
            for member in tar:
                parts = _safeMemberParts(member.name)
                if not parts:
                    continue
                if len(parts) < 2:
                    if member.isdir() and (top is None or parts[0] == top[0]):
                        continue
                    raise RuntimeError('Unexpected entry in VEP cache archive: {}'.format(member.name))
                if top is None:
                    top = tuple(parts[:2])
                if tuple(parts[:2]) != top:
                    raise RuntimeError('Unexpected entry in VEP cache archive: {}'.format(member.name))
                target = os.path.join(work, *parts)
                if member.isdir():
                    os.makedirs(target, exist_ok=True)
                elif member.isfile():
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    source = tar.extractfile(member)
                    with open(target, 'wb') as output:
                        shutil.copyfileobj(source, output, 1 << 20)
                    os.chmod(target, 0o644)
                    count += 1
                    if log and count % 20000 == 0:
                        log('Extracted {} files.'.format(count))
                else:
                    raise RuntimeError('Links and special files are not allowed in VEP caches: {}'.format(
                        member.name))
        if top is None:
            raise RuntimeError('VEP cache archive is empty: {}'.format(archive))
        unpacked = os.path.join(work, *top)
        statistics, errors = validateCacheDirectory(unpacked)
        if errors:
            raise RuntimeError('; '.join(errors))
        target = os.path.join(destinationRoot, *top)
        publishDirectory(unpacked, target, overwrite)
        return target
    finally:
        shutil.rmtree(work, ignore_errors=True)


def publishDirectory(source, target, overwrite=False):
    """Move a finished folder into place, replacing target only if overwrite."""
    os.makedirs(os.path.dirname(target), exist_ok=True)
    backup = None
    if os.path.lexists(target):
        if not overwrite:
            raise RuntimeError('A VEP cache already exists at {}; enable overwrite to replace it.'.format(target))
        backup = tempfile.mkdtemp(prefix='.vep_previous_', dir=os.path.dirname(target))
        os.rmdir(backup)
        os.replace(target, backup)
    try:
        os.replace(source, target)
    except OSError:
        if backup:
            os.replace(backup, target)
            backup = None
        raise
    finally:
        if backup:
            if os.path.islink(backup):
                os.remove(backup)
            else:
                shutil.rmtree(backup, ignore_errors=True)
