# **************************************************************************
# *
# * Scipion-Omics: keep or discard the proteins of each proteome that have
# * homologues in a reference set, searched with BLASTP.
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
import shlex

from pwem.objects import SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import EnumParam, FloatParam, PointerParam

from pwomics import Plugin
from pwomics.constants import AMRTARGETS_DIC, BLAST_DIC
from pwomics.objects import SetOfProteomes
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin, proteomeEntry
from pwomics.utils.utilsProteome import (BLAST_OUTFMT, buildFilterStats, filterFastaByIds,
                                        getFastaIds, getHomologousIds, iterFastaRecords,
                                        iterSequenceRecords, readStats, writeFastaRecords,
                                        writeStats)

REFERENCE_FASTA = 'reference.faa'
REFERENCE_DB = 'referenceDB'
HITS_NAME = 'blastp.tsv'


class ProtBlastpFilter(ProteomeInputMixin, OmicsProtocol):
    """Search every proteome against a reference set with BLASTP and filter by homology.

    The antimicrobial target workflow uses it twice:

    Exclude homologues (non-homology to the host)
        Searched against the human proteome, proteins with a human
        homologue are discarded, so that a drug against them is less likely
        to hit the host.
    Keep homologues (essentiality)
        Searched against the Database of Essential Genes (DEG), only the
        proteins similar to a known essential gene are kept, since blocking
        them should stop the pathogen from growing.

    A protein has a homologue when BLASTP finds a hit with an e-value below
    the threshold and at least the minimum identity (35 % by default, as
    in the original workflow). A minimum query coverage can be required
    too; it is off by default, as in the original workflow.

    Reference
    ---------
    A set of proteomes (e.g. the human proteome downloaded with *download
    proteome*, or the DEG database) or any set of sequences. Every protein
    of the reference is put in a single BLAST database.

    Input
    -----
    The proteins to filter, either as a ``SetOfProteomes``, one item per
    organism, or as any ``SetOfSequences``.

    Output
    ------
    outputSequences : SetOfSequences
        Every protein kept, so any sequence protocol can be chained after
        this one.
    outputProteomes : SetOfProteomes
        Only with proteomes as input: one ``Proteome`` per organism,
        pointing at its filtered protein FASTA, with the updated protein
        count and tagged with the ``blastp-exclude`` or ``blastp-include``
        filtering step.
    extra/<organism>/blastp.tsv
        Every BLASTP hit of the organism, in tabular format (the 12 columns
        of ``-outfmt 6`` plus the query coverage, ``qcovs``).
    extra/blastp_stats.json
        Per-organism totals, percentage kept and the number of proteins
        with a homologue in the reference.

    Organisms left with no protein are reported and excluded. A failed
    search stops the protocol; continuing it repeats only the organisms
    whose search did not finish.
    """

    _label = 'filter proteins by homology (BLASTP)'
    _possibleOutputs = {'outputProteomes': SetOfProteomes, 'outputSequences': SetOfSequences}

    MODE_EXCLUDE = 0
    MODE_INCLUDE = 1
    FILTER_STEPS = {MODE_EXCLUDE: 'blastp-exclude', MODE_INCLUDE: 'blastp-include'}

    @property
    def FILTER_STEP(self):
        """Tag written in the outputs: it depends on the filtering mode."""
        return self._filterStep()

    REF_PROTEOMES = 0
    REF_SEQUENCES = 1

    def _defineParams(self, form):
        form.addSection(label='Input')
        self._defineInputProteins(form, label='Input proteins: ',
                                  help='Proteins to search against the reference and filter.')
        form.addParam('referenceType', EnumParam, choices=['Set of proteomes', 'Set of sequences'],
                      default=self.REF_PROTEOMES, label='Reference type: ',
                      help='Proteomes, such as the human proteome or the DEG database, or any '
                           'set of protein sequences.')
        form.addParam('referenceProteomes', PointerParam, pointerClass='SetOfProteomes',
                      condition='referenceType == {}'.format(self.REF_PROTEOMES),
                      label='Reference proteomes: ', allowsNull=True,
                      help='Every protein of these proteomes goes into the BLAST database.')
        form.addParam('referenceSequences', PointerParam, pointerClass='SetOfSequences',
                      condition='referenceType == {}'.format(self.REF_SEQUENCES),
                      label='Reference sequences: ', allowsNull=True,
                      help='Protein sequences that make up the BLAST database.')
        form.addParam('filterMode', EnumParam,
                      choices=['Exclude homologues (non-homology)', 'Keep homologues (essentiality)'],
                      default=self.MODE_EXCLUDE, label='Proteins with a homologue are: ',
                      help='Exclude: keep only the proteins with no homologue in the reference, '
                           'as against the human proteome. Keep: keep only the proteins with a '
                           'homologue, as against the essential genes of DEG.')

        form.addSection(label='Thresholds')
        form.addParam('minIdentity', FloatParam, default=35.0, label='Minimum identity (%): ',
                      help='A hit counts as a homologue from this percentage of identity on.')
        form.addParam('evalue', FloatParam, default=1e-3, label='E-value threshold: ',
                      help='BLASTP reports only hits with an e-value below this.')
        form.addParam('minCoverage', FloatParam, default=0.0, label='Minimum query coverage (%): ',
                      help='A hit counts as a homologue only if it covers at least this '
                           'percentage of the query protein. 0 disables the check, as in the '
                           'original workflow.')
        form.addParallelSection(threads=4, mpi=0)

    def _insertAllSteps(self):
        convert = self._insertFunctionStep('convertInputStep')
        database = self._insertFunctionStep('buildDatabaseStep')
        for proteome in self.getInputProteomes():
            self._insertFunctionStep('searchStep', proteome.getObjId(),
                                     prerequisites=[convert, database])
        self._insertFunctionStep('filterProteomesStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def _statsPath(self):
        return self._getExtraPath('blastp_stats.json')

    def getHitsFile(self, proteome):
        """Every BLASTP hit of one organism, in tabular format."""
        return self._getExtraPath(self.getProteomeName(proteome), HITS_NAME)

    def _databasePath(self):
        return os.path.abspath(self._getExtraPath('database', REFERENCE_DB))

    def _filterStep(self):
        return self.FILTER_STEPS[self.filterMode.get()]

    def keepsHomologues(self):
        return self.filterMode.get() == self.MODE_INCLUDE

    def _getReference(self):
        if self.referenceType.get() == self.REF_PROTEOMES:
            return self.referenceProteomes.get()
        return self.referenceSequences.get()

    # ---------------------------------------------------------------------
    # BLAST
    # ---------------------------------------------------------------------

    def _referenceRecords(self):
        """Yield the ``(header, lines)`` of every reference protein."""
        if self.referenceType.get() == self.REF_PROTEOMES:
            for proteome in self.referenceProteomes.get().iterProteomes():
                yield from iterFastaRecords(proteome.getProteinFile())
        else:
            yield from iterSequenceRecords(self.referenceSequences.get(), prefix='reference')

    def buildDatabaseStep(self):
        """Put every reference protein in one BLAST protein database."""
        reference = self._getExtraPath('database', REFERENCE_FASTA)
        os.makedirs(os.path.dirname(reference), exist_ok=True)
        writeFastaRecords(self._referenceRecords(), reference)
        if not getFastaIds(reference):
            raise RuntimeError('The reference has no protein sequence.')

        # Without -parse_seqids BLAST still reports the first word of each header as the
        # subject, and accepts identifiers repeated across reference proteomes.
        Plugin.runCondaCommand(self, '-in {} -dbtype prot -out {}'.format(
            shlex.quote(os.path.abspath(reference)), shlex.quote(self._databasePath())),
            AMRTARGETS_DIC, 'makeblastdb')

    def searchStep(self, objId):
        proteome = self._getProteome(objId)
        hitsFile = self.getHitsFile(proteome)
        if os.path.isfile(hitsFile):
            return
        os.makedirs(os.path.dirname(hitsFile), exist_ok=True)
        temporary = hitsFile + '.part'

        self.info('{}: BLASTP against the reference'.format(proteome.getObjLabel()))
        Plugin.runCondaCommand(self, '-query {} -db {} -evalue {} -outfmt {} -num_threads {} -out {}'.format(
            shlex.quote(os.path.abspath(proteome.getProteinFile())), shlex.quote(self._databasePath()),
            self.evalue.get(), shlex.quote(BLAST_OUTFMT), self.numberOfThreads.get(),
            shlex.quote(os.path.abspath(temporary))), AMRTARGETS_DIC, 'blastp')

        # The hits are renamed only once BLASTP is done, so a cut search is repeated.
        if not os.path.isfile(temporary):
            raise RuntimeError('BLASTP produced no results for {}'.format(proteome.getObjLabel()))
        os.replace(temporary, hitsFile)

    # ---------------------------------------------------------------------
    # Filtering
    # ---------------------------------------------------------------------

    def filterProteomesStep(self):
        keepSelected = self.keepsHomologues()
        suffix = 'homologues' if keepSelected else 'nonhomologues'
        entries = []

        for proteome in self.getInputProteomes():
            name = self.getProteomeName(proteome)
            entry = proteomeEntry(proteome, hitsFile=self.getHitsFile(proteome))
            try:
                inputFile = proteome.getProteinFile()
                homologues = getHomologousIds(entry['hitsFile'], self.minIdentity.get(),
                                              self.minCoverage.get())
                homologues &= set(getFastaIds(inputFile))
                outputFile = self._getExtraPath('{}_{}.faa'.format(name, suffix))
                total, kept = filterFastaByIds(inputFile, outputFile, homologues,
                                               keepSelected=keepSelected)
                if not kept:
                    os.remove(outputFile)
                    raise RuntimeError('No protein passed the homology filter')
                entry['proteinFile'] = outputFile
                entry.update(buildFilterStats(name, total, kept, homologues=len(homologues)))
            except Exception as exc:
                entry['error'] = str(exc)
                self.warning('Homology filtering failed for {}: {}'.format(name, exc))
            entries.append(entry)

        writeStats(self._statsPath(), entries)

    # ---------------------------------------------------------------------
    # Output
    # ---------------------------------------------------------------------

    def createOutputStep(self):
        entries = readStats(self._statsPath())
        valid = [entry for entry in entries if not entry['error']]
        label = 'Homologous' if self.keepsHomologues() else 'Non-homologous'

        self.createFilterOutputs(
            entries,
            proteomeLabel='{} proteins ({} organisms)'.format(label, len(valid)),
            sequenceLabel='{} proteins ({} proteins)'.format(
                label, sum(entry['kept'] for entry in valid)),
            emptyMessage='No input kept any protein after the homology filter.')

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = self._validateInputProteins()
        if self._getReference() is None:
            errors.append('Select the reference to search against.')
        identity, coverage, evalue = self.minIdentity.get(), self.minCoverage.get(), self.evalue.get()
        if identity is None or not 0 <= identity <= 100:
            errors.append('The minimum identity must be between 0 and 100.')
        if coverage is None or not 0 <= coverage <= 100:
            errors.append('The minimum query coverage must be between 0 and 100.')
        if evalue is None or evalue <= 0:
            errors.append('The e-value threshold must be positive.')

        inputProteomes = self.inputProteomes.get() if self.usesProteomes() else None
        if inputProteomes is not None:
            names = [proteome.getBaseName() for proteome in inputProteomes.iterProteomes()]
            repeated = sorted({name for name in names if name and names.count(name) > 1})
            if repeated:
                errors.append('Several proteomes share the name {}; their searches would '
                              'overwrite each other.'.format(', '.join(repeated)))
        return errors

    def _summary(self):
        try:
            entries = readStats(self._statsPath())
        except (OSError, ValueError):
            return ['No proteomes filtered yet.']

        return ['{}: {}'.format(
            entry['scientificName'] or entry['accession'],
            entry['error'] or '{} of {} proteins kept ({}%), {} with a homologue in the reference'
            .format(entry['kept'], entry['total'], entry['percentageKept'], entry['homologues'])
        ) for entry in entries]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        coverage = (' and a query coverage of at least {}%'.format(self.minCoverage.get())
                    if self.minCoverage.get() else '')
        action = ('only proteins with' if self.keepsHomologues() else 'proteins with')
        result = 'were kept' if self.keepsHomologues() else 'were discarded'
        return ['Proteins were searched with BLASTP {} (e-value < {}) against {}; {} a hit of at '
                'least {}% identity{} {}.'.format(
                    BLAST_DIC['version'], self.evalue.get(), self._getReference().getObjLabel()
                    or 'the reference', action, self.minIdentity.get(), coverage, result)]
