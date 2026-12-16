# **************************************************************************
# *
# * Scipion-Omics: remove plasmid-encoded proteins from annotated proteomes.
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

from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import EnumParam, PointerParam, StringParam

from pwem.objects import SetOfSequences

from pwomics.objects import SetOfProteomes
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin, proteomeEntry
from pwomics.utils.utilsProteome import (buildFilterStats, filterFastaByIds, getFastaIds,
                                        getPlasmidProteinIds, getPlasmidSeqIds, getRecordId,
                                        iterFastaRecords, readStats, writeStats)


class ProtFilterPlasmidProteins(ProteomeInputMixin, OmicsProtocol):
    """Keep only chromosome-encoded proteins of each input proteome.

    Plasmid-borne proteins are poor antimicrobial targets: plasmids are
    mobile and are not required by the organism, so they are removed
    before any essentiality or conservation analysis. Each proteome is
    filtered on its own and keeps its identity in the output set.

    Detection
    ---------
    GFF3 annotation (default)
        Replicons are read from the ``region`` features of the assembly
        GFF3, where NCBI marks each one as ``genome=plasmid`` or
        ``genome=chromosome``. Proteins are then assigned to replicons
        through the ``protein_id`` of their ``CDS`` features. A protein is
        discarded only when every copy of it sits on a plasmid, so a
        protein also encoded on the chromosome is kept. This is the
        authoritative source and needs no text matching.
    FASTA header keyword
        Falls back to matching a keyword in the FASTA description, as
        done when no annotation is available. Less reliable: it depends
        on how the FASTA headers were written.

    Input
    -----
    Either a ``SetOfProteomes``, one item per organism, or any
    ``SetOfSequences``. Detection by GFF3 annotation needs proteomes with
    their annotation; the header keyword works on any input.

    Output
    ------
    outputSequences : SetOfSequences
        Every chromosome-encoded protein kept, tagged with the organism it
        came from, so any sequence protocol can be chained after this one.
    outputProteomes : SetOfProteomes
        Only with proteomes as input: one ``Proteome`` per organism,
        pointing at its filtered protein FASTA and keeping its original
        GFF3, scientific name and accession. The protein count is updated
        to the filtered one and the organism is tagged with the ``plasmid``
        filtering step.
    extra/plasmid_stats.json
        Per-organism totals: proteins read, kept, removed, percentage
        kept, and the number of plasmid replicons detected.

    Organisms left with no protein are reported and excluded, since an
    empty FASTA would break the downstream searches. The protocol fails
    if no organism keeps any protein.
    """

    _label = 'filter plasmid proteins'
    _possibleOutputs = {'outputProteomes': SetOfProteomes, 'outputSequences': SetOfSequences}

    DETECT_GFF = 0
    DETECT_HEADER = 1

    FILTER_STEP = 'plasmid'

    def _defineParams(self, form):
        form.addSection(label='Input')
        self._defineInputProteins(form, label='Input proteins: ',
                                  help='Proteins to filter. With a set of proteomes, plasmids '
                                       'can be read from the assembly annotation.')
        form.addParam('detectionMode', EnumParam,
                      choices=['GFF3 annotation', 'FASTA header keyword'],
                      default=self.DETECT_GFF, label='Detect plasmids by: ',
                      help='GFF3 annotation uses the genome=plasmid attribute of the assembly '
                           'annotation and is the recommended option. The FASTA header keyword '
                           'is only a fallback for proteomes without annotation.')
        form.addParam('headerKeyword', StringParam, default='(plasmid)',
                      condition='detectionMode == {}'.format(self.DETECT_HEADER),
                      label='Header keyword: ',
                      help='Proteins whose FASTA description contains this text, ignoring case, '
                           'are treated as plasmid-encoded.')
        form.addParallelSection(threads=1, mpi=0)

    def _insertAllSteps(self):
        self._insertFunctionStep('convertInputStep')
        self._insertFunctionStep('filterProteomesStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Filtering
    # ---------------------------------------------------------------------

    def _statsPath(self):
        return self._getExtraPath('plasmid_stats.json')

    def _plasmidIdsFromHeaders(self, proteinFile):
        """Return the proteins whose description carries the plasmid keyword."""
        keyword = self.headerKeyword.get().strip().lower()

        return {getRecordId(header) for header, _ in iterFastaRecords(proteinFile)
                if keyword in header.lower()}

    def filterProteomesStep(self):
        useGff = self.detectionMode.get() == self.DETECT_GFF
        entries = []

        for proteome in self.getInputProteomes():
            name = self.getProteomeName(proteome)
            entry = proteomeEntry(proteome)
            try:
                inputFile = proteome.getProteinFile()
                if not (inputFile and os.path.isfile(inputFile)):
                    raise RuntimeError('Protein FASTA not found: {}'.format(inputFile))

                plasmidCount = 0
                if useGff:
                    gffFile = proteome.getGffFile()
                    if not (gffFile and os.path.isfile(gffFile)):
                        raise RuntimeError('GFF3 annotation not found: {}'.format(gffFile))
                    plasmidIds = getPlasmidProteinIds(gffFile)
                    plasmidCount = len(getPlasmidSeqIds(gffFile))
                    # Proteins missing from the annotation keep no plasmid evidence.
                    plasmidIds &= set(getFastaIds(inputFile))
                else:
                    plasmidIds = self._plasmidIdsFromHeaders(inputFile)

                outputFile = self._getExtraPath('{}_chromosome.faa'.format(name))
                total, kept = filterFastaByIds(inputFile, outputFile, plasmidIds,
                                               keepSelected=False)

                if not kept:
                    os.remove(outputFile)
                    raise RuntimeError('Every protein was discarded as plasmid-encoded')

                entry['proteinFile'] = outputFile
                entry.update(buildFilterStats(name, total, kept, plasmidReplicons=plasmidCount))
            except Exception as exc:
                entry['error'] = str(exc)
                self.warning('Plasmid filtering failed for {}: {}'.format(name, exc))

            entries.append(entry)

        writeStats(self._statsPath(), entries)

    # ---------------------------------------------------------------------
    # Output
    # ---------------------------------------------------------------------

    def createOutputStep(self):
        entries = readStats(self._statsPath())
        kept = sum(entry['kept'] for entry in entries if not entry['error'])

        self.createFilterOutputs(
            entries,
            proteomeLabel='Chromosome proteins ({} organisms)'.format(
                len([entry for entry in entries if not entry['error']])),
            sequenceLabel='Chromosome proteins ({} proteins)'.format(kept),
            emptyMessage='No input kept any chromosome-encoded protein.')

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = self._validateInputProteins()

        if self.detectionMode.get() == self.DETECT_HEADER and not self.headerKeyword.get().strip():
            errors.append('The header keyword cannot be empty.')

        if self.detectionMode.get() == self.DETECT_GFF and not self.usesProteomes():
            errors.append('A set of sequences carries no annotation: detect plasmids by FASTA '
                          'header keyword, or use a set of proteomes with their GFF3.')

        inputProteomes = self.inputProteomes.get() if self.usesProteomes() else None
        if self.detectionMode.get() == self.DETECT_GFF and inputProteomes is not None:
            missing = [proteome.getScientificName() or proteome.getAccession()
                       for proteome in inputProteomes.iterProteomes()
                       if not proteome.hasGffFile()]
            if missing:
                errors.append('These organisms have no GFF3 annotation: {}. Download the '
                              'annotations or detect plasmids by FASTA header keyword.'
                              .format(', '.join(str(name) for name in missing)))

        return errors

    def _summary(self):
        try:
            entries = readStats(self._statsPath())
        except (OSError, ValueError):
            return ['No proteomes filtered yet.']

        return ['{}: {}'.format(
            entry['scientificName'] or entry['accession'],
            entry['error'] or '{} of {} proteins kept ({}%), {} plasmid replicons'.format(
                entry['kept'], entry['total'], entry['percentageKept'],
                entry.get('plasmidReplicons', 0))
        ) for entry in entries]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []

        if self.detectionMode.get() == self.DETECT_GFF:
            return ['Plasmid-encoded proteins were removed using the assembly GFF3 annotation: '
                    'replicons annotated as plasmids were identified and every protein encoded '
                    'exclusively on them was discarded.']

        return ['Plasmid-encoded proteins were removed by matching "{}" in the FASTA '
                'descriptions.'.format(self.headerKeyword.get())]
