# **************************************************************************
# *
# * Scipion-Omics: download the protein sequences of the Database of
# * Essential Genes (DEG).
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * All comments concerning this program package may be sent to
# * scipion@cnb.csic.es.
# *
# **************************************************************************

import os
import re
import shutil
import time
import urllib.request
import zipfile

from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import BooleanParam, StringParam

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.utils.utilsProteome import getRecordId, iterFastaRecords, writeFastaRecords

DEG_URL = 'https://tubic.org/deg_bak/download/deg-p-15.2.zip'
DEG_ARCHIVE = re.compile(r'deg-(?P<domain>[pe])-(?P<version>[\d.]+)\.zip$', re.IGNORECASE)
DEG_DOMAINS = {'p': 'prokaryotic', 'e': 'eukaryotic'}


def parseDegArchiveName(url):
    """Return the ``(domain, version)`` of a DEG archive URL, or ``(None, None)``."""
    match = DEG_ARCHIVE.search(url.split('?')[0].rstrip('/'))
    if not match:
        return None, None
    return DEG_DOMAINS[match.group('domain').lower()], match.group('version')


def findDegMember(names, prefix):
    """Return the archive member named ``<prefix>-<domain>.dat`` (e.g. degaa-p.dat)."""
    for name in names:
        base = os.path.basename(name)
        if base.lower().startswith(prefix + '-') and base.lower().endswith('.dat'):
            return name
    return None


def readDegAnnotation(annotationFile):
    """Map each DEG gene to ``(geneName, function, organism)``.

    Rows are ``DEG_AC, gene id, gene name, gene ref, COG, class, function,
    organism, RefSeq, condition, ...``; the header line has fewer names than
    the rows have fields, so columns are taken by position.
    """
    annotation = {}
    with open(annotationFile, encoding='utf-8', errors='replace') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            fields = [field.strip() for field in line.rstrip('\n').split('\t')]
            if len(fields) >= 8 and fields[1]:
                annotation[fields[1]] = (fields[2], fields[6], fields[7])
    return annotation


def describeDegRecords(records, annotation):
    """Add gene name, function and organism to DEG FASTA headers, keeping their ids."""
    for header, lines in records:
        proteinId = getRecordId(header)
        gene, function, organism = annotation.get(proteinId, ('', '', ''))
        description = ' | '.join(text for text in (gene, function) if text and text != '-')
        if organism:
            description += ' [{}]'.format(organism)
        yield ('{} {}'.format(proteinId, description.strip()) if description.strip()
               else proteinId), lines


class ProtDownloadDEG(OmicsProtocol):
    """Download the essential protein sequences of the Database of Essential Genes (DEG).

    DEG collects the genes found experimentally to be essential for the
    survival of an organism. The antimicrobial target workflow keeps the
    pathogen proteins similar to one of them (see *filter proteins by
    homology*), since blocking them should stop the pathogen from growing.

    The default URL is the DEG 15.2 prokaryotic release used by the original
    workflow, whose ``degaa-p.dat`` holds the amino-acid sequences of the
    essential genes of every bacterium in DEG. An eukaryotic release
    (``deg-e-<version>.zip``) can be given instead.

    Output
    ------
    outputProteomes : SetOfProteomes
        A single ``Proteome`` holding every DEG protein, ready to be the
        reference of the homology filter. Keeping them in one FASTA, rather
        than as one sequence per item, keeps the project database small.
    extra/deg_proteins.faa
        The DEG proteins, with their DEG identifiers and, unless disabled,
        gene name, function and organism in the description.

    To use another list of essential proteins, import it with *import
    sequences* and choose it as the reference of the homology filter.
    """

    _label = 'download essential genes (DEG)'
    _possibleOutputs = {'outputProteomes': SetOfProteomes}

    RETRIES = 3
    TIMEOUT = 60

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('url', StringParam, default=DEG_URL, label='DEG archive URL: ',
                      help='ZIP archive of a DEG release, holding degaa-<p|e>.dat. The default is '
                           'the prokaryotic release 15.2 used by the original workflow.')
        form.addParam('annotateHeaders', BooleanParam, default=True,
                      label='Add gene annotation to headers: ',
                      help='Write the gene name, function and organism of each essential gene '
                           'in its FASTA description, from the annotation file of the release. '
                           'The DEG identifiers are kept either way.')

    def _insertAllSteps(self):
        self._insertFunctionStep('downloadStep')
        self._insertFunctionStep('extractStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def _archivePath(self):
        name = os.path.basename(self.url.get().split('?')[0].rstrip('/')) or 'deg.zip'
        return self._getExtraPath(name)

    def getProteinFile(self):
        return self._getExtraPath('deg_proteins.faa')

    # ---------------------------------------------------------------------
    # Steps
    # ---------------------------------------------------------------------

    def _fetch(self, url, destination):
        with urllib.request.urlopen(url, timeout=self.TIMEOUT) as response, \
                open(destination, 'wb') as handle:
            shutil.copyfileobj(response, handle)

    def downloadStep(self):
        archive = self._archivePath()
        if os.path.isfile(archive) and zipfile.is_zipfile(archive):
            self.info('Using the archive already downloaded: {}'.format(archive))
            return

        temporary, error = archive + '.part', None
        for attempt in range(1, self.RETRIES + 1):
            try:
                self.info('Downloading {} (attempt {}/{})'.format(self.url.get(), attempt, self.RETRIES))
                self._fetch(self.url.get(), temporary)
                if not zipfile.is_zipfile(temporary):
                    raise RuntimeError('the file downloaded is not a ZIP archive')
                os.replace(temporary, archive)
                return
            except Exception as exc:
                error = exc
                self.warning('Download failed: {}'.format(exc))
                if attempt < self.RETRIES:
                    time.sleep(2)
            finally:
                if os.path.exists(temporary):
                    os.remove(temporary)
        raise RuntimeError('Could not download {}: {}'.format(self.url.get(), error))

    def extractStep(self):
        extractDir = self._getExtraPath('archive')
        os.makedirs(extractDir, exist_ok=True)

        with zipfile.ZipFile(self._archivePath()) as archive:
            names = archive.namelist()
            proteinMember = findDegMember(names, 'degaa')
            if proteinMember is None:
                raise RuntimeError('The archive has no degaa-<p|e>.dat protein file; it holds {}'
                                   .format(', '.join(names)))
            members = [proteinMember]
            annotationMember = findDegMember(names, 'degannotation')
            if self.annotateHeaders.get() and annotationMember:
                members.append(annotationMember)
            elif self.annotateHeaders.get():
                self.warning('The archive has no annotation file; headers keep only DEG ids.')

            paths = {}
            for member in members:
                # Members are written by base name only, so none can escape the folder.
                path = os.path.join(extractDir, os.path.basename(member))
                with archive.open(member) as source, open(path, 'wb') as target:
                    shutil.copyfileobj(source, target)
                paths[member] = path

        records = iterFastaRecords(paths[proteinMember])
        if annotationMember in paths:
            records = describeDegRecords(records, readDegAnnotation(paths[annotationMember]))
        writeFastaRecords(records, self.getProteinFile())

        count = sum(1 for header, lines in iterFastaRecords(self.getProteinFile())
                    if getRecordId(header) and ''.join(lines).strip())
        if not count:
            os.remove(self.getProteinFile())
            raise RuntimeError('{} holds no protein sequence.'.format(os.path.basename(proteinMember)))

    def createOutputStep(self):
        domain, version = parseDegArchiveName(self.url.get())
        proteinFile = self.getProteinFile()
        count = sum(1 for _ in iterFastaRecords(proteinFile))

        proteome = Proteome()
        proteome.setScientificName('DEG {}essential genes'.format(domain + ' ' if domain else ''))
        proteome.setAccession('DEG-{}'.format(version) if version else 'DEG')
        proteome.setAssembly(version)
        proteome.setSource('DEG')
        proteome.setProteinFile(proteinFile)
        proteome.setProteinCount(count)

        outputProteomes = SetOfProteomes().create(outputPath=self._getPath())
        outputProteomes.setObjLabel('DEG {}({} proteins)'.format(
            version + ' ' if version else '', count))
        outputProteomes.append(proteome)
        self._defineOutputs(outputProteomes=outputProteomes)

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        url = (self.url.get() or '').strip()
        if not url:
            return ['The DEG archive URL cannot be empty.']
        if not url.lower().split('?')[0].endswith('.zip'):
            return ['The DEG archive URL must point at a ZIP file.']
        return []

    def _summary(self):
        if not hasattr(self, 'outputProteomes'):
            return ['DEG not downloaded yet.']
        proteome = self.outputProteomes.getFirstItem()
        return ['{}: {} essential proteins from {}'.format(
            proteome.getScientificName(), proteome.getProteinCount(), self.url.get())]

    def _methods(self):
        if not hasattr(self, 'outputProteomes'):
            return []
        domain, version = parseDegArchiveName(self.url.get())
        return ['The {}essential gene sequences of the Database of Essential Genes (DEG{}) were '
                'downloaded from {}.'.format(domain + ' ' if domain else '',
                                             ' ' + version if version else '', self.url.get())]
