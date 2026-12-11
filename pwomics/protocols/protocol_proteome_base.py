# **************************************************************************
# *
# * Scipion-Omics: shared input and output handling for protein filtering.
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

"""Input and output plumbing shared by the protein filtering protocols.

Every filter of the antimicrobial target workflow (plasmid removal,
topology, homology, conservation) does the same bookkeeping around its own
filtering criterion:

* it takes proteins either as a ``SetOfProteomes``, one item per organism,
  or as a plain ``SetOfSequences`` coming from any other protocol of the
  plugin;
* it works organism by organism on a protein FASTA;
* it produces both a ``SetOfProteomes``, to chain the next filter of the
  workflow, and a ``SetOfSequences``, to chain anything else in Scipion.

``ProteomeInputMixin`` holds that common part, so each protocol only
implements its own criterion and can be used on its own, in any order, and
with inputs the workflow did not produce.
"""

import os
import re

from pwem.objects import Sequence, SetOfSequences
from pyworkflow.object import String
from pyworkflow.protocol.params import EnumParam, PointerParam

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.utils.utilsProteome import (countFastaRecords, getRecordId, iterFastaRecords,
                                        iterSequenceRecords, writeFastaRecords)

# Name of the FASTA a SetOfSequences input is exported to.
SEQUENCES_FASTA = 'input_sequences.faa'


def safeName(value):
    """Turn a name into one that can be part of a file name."""
    return re.sub('[^A-Za-z0-9_.-]+', '_', str(value))


class ProteomeInputMixin:
    """Take proteins as proteomes or as sequences, and output both.

    A protocol using this mixin calls :meth:`_defineInputProteins` in its
    form, iterates :meth:`getInputProteomes` to do its work, and builds its
    outputs with :meth:`createFilterOutputs`. Whatever the input was, the
    protocol sees a list of :class:`~pwomics.objects.Proteome` items with a
    protein FASTA, so there is a single code path to maintain.

    When the input is a ``SetOfSequences``, the whole set is written to one
    FASTA and wrapped in a single in-memory ``Proteome``, which is never
    stored: the protocol then outputs only ``outputSequences``, since there
    is no organism to report.
    """

    INPUT_PROTEOMES = 0
    INPUT_SEQUENCES = 1

    # Overridden by each protocol: the tag written in the output proteomes.
    FILTER_STEP = 'filter'

    # Set by a protocol that compares organisms, such as the CD-HIT clustering:
    # a set of sequences is then split by the ``_organism`` the filters tag it
    # with, instead of being treated as a single group.
    GROUP_BY_ORGANISM = False

    # ---------------------------------------------------------------------
    # Form
    # ---------------------------------------------------------------------

    def _defineInputProteins(self, form, label='Input proteins: ', help='', default=None):
        """Add the input parameters: a set of proteomes or a set of sequences."""
        form.addParam('inputType', EnumParam, choices=['Set of proteomes', 'Set of sequences'],
                      default=self.INPUT_PROTEOMES if default is None else default,
                      display=EnumParam.DISPLAY_HLIST,
                      label='Input type: ',
                      help='A set of proteomes keeps one item per organism, with its scientific '
                           'name, accession and annotation, so per-organism statistics are '
                           'reported and the next filter of the workflow can be chained. A set '
                           'of sequences is treated as a single group of proteins, which lets '
                           'this filter be used on proteins coming from any other protocol.')
        form.addParam('inputProteomes', PointerParam, pointerClass='SetOfProteomes',
                      condition='inputType == {}'.format(self.INPUT_PROTEOMES), allowsNull=True,
                      label=label, help=help or 'Proteins to filter, one item per organism.')
        form.addParam('inputSequences', PointerParam, pointerClass='SetOfSequences',
                      condition='inputType == {}'.format(self.INPUT_SEQUENCES), allowsNull=True,
                      label=label, help=help or 'Protein sequences to filter.')

    # ---------------------------------------------------------------------
    # Input
    # ---------------------------------------------------------------------

    def usesProteomes(self):
        """Whether the input is a set of proteomes rather than of sequences."""
        return self.inputType.get() == self.INPUT_PROTEOMES

    def getInputPointer(self):
        """Return the pointer the input came through, for the source relation."""
        return self.inputProteomes if self.usesProteomes() else self.inputSequences

    def getInputSet(self):
        return self.getInputPointer().get()

    def getSequencesFile(self, organism=None):
        """FASTA the input sequences, or those of one organism, are exported to."""
        if organism is None:
            return self._getExtraPath(SEQUENCES_FASTA)
        return self._getExtraPath('input_{}.faa'.format(safeName(organism)))

    @staticmethod
    def _sequenceOrganism(sequence):
        """The organism a sequence says it comes from, if any.

        The filters of this workflow tag the sequences they output with
        ``_organism``, so a set of sequences that went through them can be
        split back into organisms.
        """
        for attribute in ('_organism', '_accession'):
            value = getattr(sequence, attribute, None)
            name = str(value) if value is not None else ''
            if name and name != 'None':
                return name
        return None

    def getSequenceOrganisms(self):
        """The organisms the input sequences are grouped into.

        ``[None]``, a single unnamed group, unless the protocol asked to
        group by organism and the sequences actually carry one.
        """
        inputSequences = self.inputSequences.get()
        if not self.GROUP_BY_ORGANISM or inputSequences is None:
            return [None]

        organisms = []
        for sequence in inputSequences:
            organism = self._sequenceOrganism(sequence)
            if organism not in organisms:
                organisms.append(organism)
        return organisms or [None]

    def _sequencesProteome(self, organism=None, objId=1):
        """An unstored Proteome standing for the input sequences of one group."""
        inputSequences = self.inputSequences.get()
        proteome = Proteome()
        proteome.setProteinFile(self.getSequencesFile(organism))
        proteome.setSource('sequences')
        if organism:
            proteome.setScientificName(organism)
        elif inputSequences is not None:
            proteome.setScientificName(inputSequences.getObjLabel() or 'Input sequences')
            proteome.setProteinCount(len(inputSequences))
        proteome.setObjId(objId)
        return proteome

    def getInputProteomes(self):
        """Return the input proteins as a list of Proteome items.

        Safe to call before the protein FASTA of a sequences input exists:
        the item only carries its path, which is what step insertion needs.
        """
        if self.usesProteomes():
            return list(self.inputProteomes.get().iterProteomes())
        return [self._sequencesProteome(organism, objId)
                for objId, organism in enumerate(self.getSequenceOrganisms(), start=1)]

    def _getProteome(self, objId):
        """Return the input proteome of the given id, as a standalone copy."""
        if self.usesProteomes():
            return self.inputProteomes.get()[objId].clone()

        organisms = self.getSequenceOrganisms()
        return self._sequencesProteome(organisms[objId - 1], objId)

    def getProteomeName(self, proteome):
        """A file-system safe name for one input item."""
        return proteome.getBaseName() or 'proteome_{}'.format(proteome.getObjId() or 1)

    def convertInputStep(self):
        """Write the input sequences to a FASTA, when that is the input.

        Protocols insert this step first and then work on protein files
        only, so the rest of the protocol does not care where the input
        came from. With proteomes as input it does nothing.
        """
        if self.usesProteomes():
            return

        os.makedirs(self._getExtraPath(), exist_ok=True)
        organisms = self.getSequenceOrganisms()

        if organisms == [None]:
            groups = {None: self.inputSequences.get()}
        else:
            groups = {organism: [] for organism in organisms}
            for sequence in self.inputSequences.get():
                groups[self._sequenceOrganism(sequence)].append(sequence.clone())

        written = 0
        for organism, sequences in groups.items():
            fastaFile = self.getSequencesFile(organism)
            writeFastaRecords(iterSequenceRecords(sequences), fastaFile)
            count = countFastaRecords(fastaFile)
            written += count
            self.info('{}: {} proteins'.format(organism or 'input sequences', count))

        if not written:
            raise RuntimeError('The input set has no protein sequence.')

    # ---------------------------------------------------------------------
    # Output
    # ---------------------------------------------------------------------

    def _buildOutputProteomes(self, entries, label):
        """One Proteome per organism that kept proteins, from the stats entries."""
        outputProteomes = SetOfProteomes().create(outputPath=self._getPath())
        outputProteomes.setObjLabel(label)

        try:
            for entry in entries:
                proteome = Proteome()
                proteome.setScientificName(entry.get('scientificName'))
                proteome.setAccession(entry.get('accession'))
                proteome.setAssembly(entry.get('assembly'))
                proteome.setSource(entry.get('source'))
                proteome.setGffFile(entry.get('gffFile'))
                proteome.setProteinFile(entry['proteinFile'])
                proteome.setProteinCount(entry['kept'])
                proteome.setFilterStep(self.FILTER_STEP)
                outputProteomes.append(proteome)
        except Exception:
            outputProteomes.close()
            raise

        return outputProteomes

    def _buildOutputSequences(self, entries, label):
        """Every kept protein as a Sequence, tagged with the organism it came from.

        Lets any protocol of the plugin that reads sequences be chained
        after a filter, which is the point of producing this output even
        when the input was a set of proteomes.
        """
        outputSequences = SetOfSequences().create(outputPath=self._getPath())
        outputSequences.setObjLabel(label)

        try:
            for entry in entries:
                for header, lines in iterFastaRecords(entry['proteinFile']):
                    proteinId = getRecordId(header)
                    sequence = Sequence(id=proteinId, name=proteinId,
                                        sequence=''.join(line.strip() for line in lines),
                                        description=header.partition(' ')[2], isAminoacids=True)
                    if entry.get('scientificName'):
                        sequence._organism = String(entry['scientificName'])
                    if entry.get('accession'):
                        sequence._accession = String(entry['accession'])
                    sequence._filterStep = String(self.FILTER_STEP)
                    outputSequences.append(sequence)
        except Exception:
            outputSequences.close()
            raise

        return outputSequences

    def createFilterOutputs(self, entries, proteomeLabel, sequenceLabel, emptyMessage):
        """Define the outputs of a filter from its per-organism stats entries.

        ``outputSequences`` is always defined, so the filtered proteins can
        feed any sequence protocol. ``outputProteomes`` is defined only when
        the input was a set of proteomes, since otherwise there is no
        organism to carry forward.
        """
        valid = [entry for entry in entries if not entry.get('error')]
        if not valid:
            raise RuntimeError(emptyMessage)

        outputs = {'outputSequences': self._buildOutputSequences(valid, sequenceLabel)}
        if self.usesProteomes():
            outputs['outputProteomes'] = self._buildOutputProteomes(valid, proteomeLabel)

        self._defineOutputs(**outputs)
        for output in outputs.values():
            self._defineSourceRelation(self.getInputPointer(), output)

        return outputs

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validateInputProteins(self):
        """Check that the pointer matching the chosen input type is filled."""
        if self.usesProteomes():
            if self.inputProteomes.get() is None:
                return ['Select the input set of proteomes.']
            if not len(self.inputProteomes.get()):
                return ['The input set of proteomes is empty.']
        else:
            if self.inputSequences.get() is None:
                return ['Select the input set of sequences.']
            if not len(self.inputSequences.get()):
                return ['The input set of sequences is empty.']
        return []


def proteomeEntry(proteome, **extra):
    """Start a stats entry carrying the identity of one input item."""
    entry = dict(objId=proteome.getObjId(),
                 scientificName=proteome.getScientificName(),
                 accession=proteome.getAccession(),
                 assembly=proteome.getAssembly(),
                 source=proteome.getSource(),
                 gffFile=proteome.getGffFile(),
                 proteinFile=None, error=None)
    entry.update(extra)
    return entry
