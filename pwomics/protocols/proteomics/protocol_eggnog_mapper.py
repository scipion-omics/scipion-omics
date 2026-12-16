# **************************************************************************
# *
# * Scipion-Omics: functional annotation of protein sequences with
# * eggNOG-mapper (GO terms, KEGG orthology and pathways, COG categories).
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

import fcntl
import gzip
import os
import shlex
import shutil
import tarfile
import time
import urllib.request
from collections import Counter
from contextlib import contextmanager

from pwem.objects import Sequence, SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.object import Boolean, Float, String
from pyworkflow.protocol.params import (BooleanParam, EnumParam, PathParam, PointerParam,
                                        StringParam)

from pwomics import Plugin
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin
from pwomics.constants import (AMRTARGETS_DIC, EGGNOG_DATA_DIR, EGGNOG_DB_FILES, EGGNOG_DB_URL,
                              EGGNOG_DB_VERSION, EGGNOG_DIC)
from pwomics.utils.utilsProteome import (getRecordId, iterEggnogAnnotations, iterFastaRecords,
                                        joinOrganismId, readStats, splitEggnogTerms,
                                        writeFastaRecords, writeStats)

OUTPUT_PREFIX = 'eggnog_annotation'
ANNOTATIONS_SUFFIX = '.emapper.annotations'
SENSITIVITY_MODES = ['fast', 'mid-sensitive', 'sensitive', 'more-sensitive', 'very-sensitive',
                     'ultra-sensitive']

# eggNOG-mapper column -> attribute of the output sequences.
ANNOTATION_ATTRIBUTES = (
    ('Preferred_name', '_preferredName'),
    ('Description', '_eggnogDescription'),
    ('COG_category', '_COG_category'),
    ('GOs', '_GOs'),
    ('EC', '_EC'),
    ('KEGG_ko', '_KEGG_ko'),
    ('KEGG_Pathway', '_KEGG_Pathway'),
    ('KEGG_Module', '_KEGG_Module'),
    ('PFAMs', '_PFAMs'),
    ('seed_ortholog', '_seedOrtholog'),
    ('max_annot_lvl', '_maxAnnotLevel'),
)
SCORE_ATTRIBUTES = (('evalue', '_eggnogEvalue'), ('score', '_eggnogScore'))


def eggnogDatabaseFiles(dataDir):
    """Every file eggNOG-mapper needs from its data folder, in download order."""
    return [os.path.join(dataDir, name) for names in EGGNOG_DB_FILES.values() for name in names]


def missingEggnogFiles(dataDir):
    return [path for path in eggnogDatabaseFiles(dataDir) if not os.path.isfile(path)]


def summariseAnnotations(annotations, total):
    """Counts of the annotation: proteins annotated and with each kind of term."""
    cogs = Counter(letter for row in annotations for letter in row.get('COG_category', '')
                   if letter.isalpha())
    return dict(
        total=total, annotated=len(annotations),
        percentageAnnotated=round(len(annotations) / total * 100, 2) if total else 0.0,
        withGO=sum(bool(splitEggnogTerms(row.get('GOs'))) for row in annotations),
        withKO=sum(bool(splitEggnogTerms(row.get('KEGG_ko'))) for row in annotations),
        withPathway=sum(bool(splitEggnogTerms(row.get('KEGG_Pathway'))) for row in annotations),
        cogCategories=dict(sorted(cogs.items())))


class ProtEggNOGMapper(ProteomeInputMixin, OmicsProtocol):
    """Annotate protein sequences with eggNOG-mapper: GO terms, KEGG and COG categories.

    Every protein is searched with DIAMOND against the eggNOG database and
    inherits the annotation of its closest orthologues: preferred gene name,
    description, COG functional category, GO terms, EC numbers, KEGG
    orthology (ko), pathways and modules, and PFAM domains. The antimicrobial
    target workflow scores these terms to prioritise the candidates.

    Database
    --------
    eggNOG-mapper 2.1.15 reads the eggNOG 5.0.2 database: three files of about
    50 GB once unpacked (12 GB to download). They are kept in the
    EGGNOG_DATA_DIR folder of the plugin, shared by every project, and are
    downloaded on the first run unless disabled; an interrupted download
    resumes where it stopped. Another folder holding the database can be
    chosen instead.

    Output
    ------
    outputSequences : SetOfSequences
        The input sequences, with their attributes, plus the annotation:
        ``_preferredName``, ``_eggnogDescription``, ``_COG_category``,
        ``_GOs``, ``_EC``, ``_KEGG_ko``, ``_KEGG_Pathway``, ``_KEGG_Module``,
        ``_PFAMs``, ``_seedOrtholog``, ``_maxAnnotLevel``, ``_eggnogEvalue``,
        ``_eggnogScore`` and ``_eggnogAnnotated``. Proteins without an
        orthologue are kept with empty annotation.
    extra/eggnog_annotation.emapper.annotations
        The eggNOG-mapper annotation table, plus its seed orthologue hits.
    extra/eggnog_stats.json
        Proteins annotated, with GO terms, KO and pathways, and per COG category.
    """

    _label = 'functional annotation (eggNOG-mapper)'
    _possibleOutputs = {'outputSequences': SetOfSequences}

    RETRIES = 5
    TIMEOUT = 120
    CHUNK = 8 * 1024 * 1024

    def _defineParams(self, form):
        form.addSection(label='Input')
        self._defineInputProteins(form, label='Input proteins: ', default=self.INPUT_SEQUENCES,
                                  help='Proteins to annotate: the representatives of the '
                                       'conserved clusters, any other set of sequences, or '
                                       'whole proteomes.')
        form.addParam('useDefaultData', BooleanParam, default=True,
                      label='Use the plugin eggNOG database: ',
                      help='Use the database in the {} folder of the plugin, shared by every '
                           'project. Otherwise choose a folder holding it.'.format(EGGNOG_DATA_DIR))
        form.addParam('dataDir', PathParam, condition='not useDefaultData',
                      label='eggNOG data folder: ',
                      help='Folder with eggnog.db, eggnog_proteins.dmnd and eggnog.taxa.db.')
        form.addParam('downloadData', BooleanParam, default=True,
                      label='Download the database if missing: ',
                      help='Download the eggNOG {} database (12 GB, about 50 GB once unpacked) '
                           'into the data folder when any of its files is missing.'
                           .format(EGGNOG_DB_VERSION))

        form.addSection(label='Annotation')
        form.addParam('targetTaxa', StringParam, default='2', label='Target taxa: ',
                      help='NCBI taxonomy ids, comma separated, the orthologues are transferred '
                           'from. 2 (Bacteria) by default, as in the original workflow; empty '
                           'means every taxon.')
        form.addParam('sensitivity', EnumParam, choices=SENSITIVITY_MODES,
                      default=SENSITIVITY_MODES.index('sensitive'), label='DIAMOND sensitivity: ',
                      expertLevel=1,
                      help='Sensitivity of the DIAMOND search; eggNOG-mapper uses "sensitive" '
                           'by default. More sensitive modes find more remote orthologues and '
                           'take longer.')
        form.addParam('dbInMemory', BooleanParam, default=False, label='Load eggnog.db in memory: ',
                      expertLevel=1,
                      help='Much faster annotation of large sets, but needs about 44 GB of RAM.')
        form.addParallelSection(threads=8, mpi=0)

    def _insertAllSteps(self):
        self._insertFunctionStep('prepareDatabaseStep')
        self._insertFunctionStep('annotateStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def getDataDir(self):
        if self.useDefaultData.get():
            return Plugin.getVar(EGGNOG_DATA_DIR)
        return self.dataDir.get()

    def _statsPath(self):
        return self._getExtraPath('eggnog_stats.json')

    def getAnnotationsFile(self):
        return self._getExtraPath(OUTPUT_PREFIX + ANNOTATIONS_SUFFIX)

    def _queryFile(self):
        return self._getExtraPath('queries.faa')

    # ---------------------------------------------------------------------
    # Database
    # ---------------------------------------------------------------------

    @contextmanager
    def _lockDataDir(self, dataDir):
        """Keep two protocols from downloading into the same folder at once."""
        with open(os.path.join(dataDir, '.download.lock'), 'w') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(lock, fcntl.LOCK_UN)

    def _openUrl(self, url, offset):
        request = urllib.request.Request(url)
        if offset:
            request.add_header('Range', 'bytes={}-'.format(offset))
        return urllib.request.urlopen(request, timeout=self.TIMEOUT)

    def _download(self, url, destination):
        """Download ``url``, resuming a partial ``.part`` left by an earlier attempt."""
        partial, error = destination + '.part', None
        for attempt in range(1, self.RETRIES + 1):
            offset = os.path.getsize(partial) if os.path.isfile(partial) else 0
            try:
                with self._openUrl(url, offset) as response:
                    resumed = offset and getattr(response, 'status', 200) == 206
                    self.info('Downloading {} ({}attempt {}/{})'.format(
                        url, 'resuming at {:,} bytes, '.format(offset) if resumed else '',
                        attempt, self.RETRIES))
                    with open(partial, 'ab' if resumed else 'wb') as handle:
                        shutil.copyfileobj(response, handle, self.CHUNK)
                os.replace(partial, destination)
                return
            except Exception as exc:
                error = exc
                self.warning('Download of {} interrupted: {}'.format(url, exc))
                if attempt < self.RETRIES:
                    time.sleep(5)
        raise RuntimeError('Could not download {}: {}'.format(url, error))

    @staticmethod
    def _unpack(archive, dataDir, names):
        """Unpack a downloaded archive into ``names``, each written whole or not at all."""
        if archive.endswith('.tar.gz'):
            with tarfile.open(archive) as tar:
                members = {os.path.basename(m.name): m for m in tar.getmembers() if m.isfile()}
                for name in names:
                    if name not in members:
                        raise RuntimeError('{} has no {}'.format(os.path.basename(archive), name))
                    with tar.extractfile(members[name]) as source, \
                            open(os.path.join(dataDir, name + '.part'), 'wb') as target:
                        shutil.copyfileobj(source, target)
        else:
            with gzip.open(archive) as source, \
                    open(os.path.join(dataDir, names[0] + '.part'), 'wb') as target:
                shutil.copyfileobj(source, target)
        for name in names:
            os.replace(os.path.join(dataDir, name + '.part'), os.path.join(dataDir, name))

    def prepareDatabaseStep(self):
        dataDir = self.getDataDir()
        if not missingEggnogFiles(dataDir):
            self.info('eggNOG database found in {}'.format(dataDir))
            return
        if not self.downloadData.get():
            raise RuntimeError('The eggNOG database is incomplete in {}: missing {}.'.format(
                dataDir, ', '.join(os.path.basename(p) for p in missingEggnogFiles(dataDir))))

        os.makedirs(dataDir, exist_ok=True)
        with self._lockDataDir(dataDir):
            for archiveName, names in EGGNOG_DB_FILES.items():
                if all(os.path.isfile(os.path.join(dataDir, name)) for name in names):
                    continue
                archive = os.path.join(dataDir, archiveName)
                if not os.path.isfile(archive):
                    self._download('{}/{}'.format(EGGNOG_DB_URL, archiveName), archive)
                self.info('Unpacking {}'.format(archiveName))
                self._unpack(archive, dataDir, names)
                os.remove(archive)

    # ---------------------------------------------------------------------
    # Annotation
    # ---------------------------------------------------------------------

    @staticmethod
    def queryName(sequence):
        """Identifier given to eggNOG-mapper for a sequence: its id, without blanks."""
        name = sequence.getId() or sequence.getSeqName() or 'sequence_{}'.format(sequence.getObjId())
        return '_'.join(str(name).split())

    def _inputProteins(self):
        """Yield ``(queryName, Sequence)`` for every protein to annotate.

        Both the query FASTA and the output are built from this, so a set of
        sequences and a set of proteomes follow the same path. Proteins of a
        proteome become sequences named ``<organism>|<protein>`` when there
        is more than one organism, which keeps the names unique.
        """
        if not self.usesProteomes():
            for sequence in self.inputSequences.get().iterItems(iterate=False):
                yield self.queryName(sequence), sequence
            return

        proteomes = self.getInputProteomes()
        for proteome in proteomes:
            name = self.getProteomeName(proteome)
            for header, lines in iterFastaRecords(proteome.getProteinFile()):
                proteinId = getRecordId(header)
                queryName = joinOrganismId(name, proteinId) if len(proteomes) > 1 else proteinId
                sequence = Sequence(id=queryName, name=proteinId,
                                    sequence=''.join(line.strip() for line in lines),
                                    description=header.partition(' ')[2], isAminoacids=True)
                sequence._organism = String(proteome.getScientificName())
                sequence._accession = String(proteome.getAccession())
                yield queryName, sequence

    def _writeQueries(self):
        names = set()

        def records():
            for name, sequence in self._inputProteins():
                if name in names:
                    raise RuntimeError('Two input proteins are named {}.'.format(name))
                names.add(name)
                yield name, [sequence.getSequence().replace('*', '').strip() + '\n']

        writeFastaRecords(records(), self._queryFile())
        return len(names)

    def _emapperArguments(self):
        arguments = ['-i', os.path.abspath(self._queryFile()), '--itype', 'proteins',
                     '-m', 'diamond', '--sensmode', self.getEnumText('sensitivity'),
                     '--data_dir', os.path.abspath(self.getDataDir()),
                     '--output', OUTPUT_PREFIX, '--output_dir', os.path.abspath(self._getExtraPath()),
                     '--temp_dir', os.path.abspath(self._getTmpPath()),
                     '--cpu', str(self.numberOfThreads.get()), '--override']
        taxa = ','.join(taxon.strip() for taxon in (self.targetTaxa.get() or '').split(',')
                        if taxon.strip())
        if taxa:
            arguments += ['--target_taxa', taxa]
        if self.dbInMemory.get():
            arguments.append('--dbmem')
        return ' '.join(shlex.quote(argument) for argument in arguments)

    def annotateStep(self):
        if os.path.isfile(self.getAnnotationsFile()):
            return
        self._writeQueries()
        os.makedirs(self._getTmpPath(), exist_ok=True)
        Plugin.runCondaCommand(self, self._emapperArguments(), AMRTARGETS_DIC, 'emapper.py')
        if not os.path.isfile(self.getAnnotationsFile()):
            raise RuntimeError('eggNOG-mapper produced no annotation table.')

    # ---------------------------------------------------------------------
    # Output
    # ---------------------------------------------------------------------

    def createOutputStep(self):
        annotations = {row['query']: row for row in iterEggnogAnnotations(self.getAnnotationsFile())}

        outputSequences = SetOfSequences().create(outputPath=self._getPath())
        if not self.usesProteomes():
            outputSequences.copyInfo(self.inputSequences.get())

        total = 0
        for queryName, sequence in self._inputProteins():
            total += 1
            row = annotations.get(queryName, {})
            for column, attribute in ANNOTATION_ATTRIBUTES:
                setattr(sequence, attribute, String(row.get(column, '')))
            for column, attribute in SCORE_ATTRIBUTES:
                value = row.get(column)
                setattr(sequence, attribute, Float(float(value) if value else None))
            sequence._eggnogAnnotated = Boolean(bool(row))
            outputSequences.append(sequence)

        writeStats(self._statsPath(), summariseAnnotations(list(annotations.values()), total))
        outputSequences.setObjLabel('eggNOG annotated ({} of {})'.format(len(annotations), total))
        self._defineOutputs(outputSequences=outputSequences)
        self._defineSourceRelation(self.getInputPointer(), outputSequences)

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = self._validateInputProteins()
        dataDir = self.getDataDir()
        if not dataDir:
            errors.append('Choose the folder of the eggNOG database.')
        elif missingEggnogFiles(dataDir) and not self.downloadData.get():
            errors.append('The eggNOG database is incomplete in {} (missing {}). Enable its '
                          'download or choose the folder that holds it.'.format(
                              dataDir, ', '.join(os.path.basename(p) for p in missingEggnogFiles(dataDir))))
        taxa = [taxon.strip() for taxon in (self.targetTaxa.get() or '').split(',') if taxon.strip()]
        if any(not taxon.isdigit() for taxon in taxa):
            errors.append('Target taxa must be NCBI taxonomy ids, such as 2 for Bacteria.')

        inputSequences = self.inputSequences.get() if not self.usesProteomes() else None
        if inputSequences is not None:
            names = [self.queryName(sequence) for sequence in inputSequences]
            repeated = sorted({name for name in names if names.count(name) > 1})
            if repeated:
                errors.append('Several input sequences share the id {}.'.format(', '.join(repeated[:5])))
        return errors

    def _warnings(self):
        dataDir = self.getDataDir()
        if dataDir and missingEggnogFiles(dataDir) and self.downloadData.get():
            return ['The eggNOG database is not in {} yet: the first run downloads 12 GB and '
                    'needs about 60 GB of free disk space.'.format(dataDir)]
        return []

    def _summary(self):
        try:
            stats = readStats(self._statsPath())
        except (OSError, ValueError):
            return ['No sequences annotated yet.']
        return ['{annotated} of {total} proteins annotated ({percentageAnnotated}%): {withGO} with '
                'GO terms, {withKO} with KEGG orthology and {withPathway} with KEGG pathways.'
                .format(**stats)]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        taxa = self.targetTaxa.get() or ''
        return ['Proteins were functionally annotated with eggNOG-mapper {} (DIAMOND, {} mode) '
                'against the eggNOG {} database{}.'.format(
                    EGGNOG_DIC['version'], self.getEnumText('sensitivity'), EGGNOG_DB_VERSION,
                    ', transferring annotation from taxa {}'.format(taxa) if taxa.strip() else '')]
