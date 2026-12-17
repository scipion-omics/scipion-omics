# **************************************************************************
# *
# * Scipion-Omics: predict membrane topology and keep the transmembrane
# * proteins of each proteome.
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
import shutil
from collections import Counter

from pwem.objects import SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import BooleanParam, EnumParam, IntParam

from pwomics import Plugin
from pwomics.constants import (DEEPTMHMM_BIOLIB_APP, DEEPTMHMM_DIC, DEEPTMHMM_PREDICTOR,
                              TMBED_DIC)
from pwomics.objects import SetOfProteomes
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin, proteomeEntry
from pwomics.utils.utilsProteome import (TOPOLOGY_CLASSES, buildFilterStats, classifyTmbedLabels,
                                        countTopologySegments, filterFastaByIds, getFastaIds,
                                        iterThreeLine, iterTmbedPredictions, readStats,
                                        splitFastaChunks, writeStats)

THREE_LINE = 'predicted_topologies.3line'
TMBED_PRED = 'tmbed.pred'
TMRS_GFF = 'TMRs.gff3'
HELIX_CLASSES = ('TM', 'SP+TM')


class ProtTopologyFilter(ProteomeInputMixin, OmicsProtocol):
    """Predict the membrane topology of every protein and keep the transmembrane ones.

    Surface-exposed membrane proteins are accessible to drugs, so the
    antimicrobial target workflow keeps them and discards cytoplasmic,
    secreted and other globular proteins. Each proteome is predicted and
    filtered on its own and keeps its identity in the output set.

    Prediction
    ----------
    Proteins are classified as TM (alpha-helical transmembrane), SP+TM
    (transmembrane with a signal peptide), SP (signal peptide only), BETA
    (beta-barrel) or GLOB (globular), and their membrane segments are
    located along the sequence. Proteomes are split in chunks, run one at a
    time; an interrupted run resumes from the first chunk without results.

    TMbed (default)
        Predicts from ProtT5 protein language model embeddings. Apache-2.0,
        needs no licence and runs on this machine, so the workflow can be
        run end to end with no registration. Installed with the plugin,
        encoder model included.
    DeepTMHMM (BioLib)
        Runs DeepTMHMM on the BioLib cloud. Needs no licence either, but
        every protein sequence is sent to an external server.
    DeepTMHMM (local)
        Runs the academic DeepTMHMM package from DTU Health Tech, which must
        be requested by the user and pointed to by DEEPTMHMM_PREDICTOR. This
        is the predictor of the original workflow, kept for comparison.

    Filtering
    ---------
    By default only TM proteins are kept, as in the original workflow.
    SP+TM and BETA proteins can be kept too. For TM and SP+TM proteins a
    minimum number of membrane helices can be required.

    Output
    ------
    outputProteomes : SetOfProteomes
        One ``Proteome`` per input organism, pointing at its filtered
        protein FASTA, with the updated protein count and tagged with the
        ``topology`` filtering step.
    extra/<organism>/topology.*
        Merged predictions for every protein of the organism, in the format
        of the engine used, plus the membrane regions (GFF3) for DeepTMHMM.
    extra/topology_stats.json
        Per-organism totals, percentage kept and number of proteins per
        topology class.

    Organisms left with no protein are reported and excluded. A failed
    prediction stops the protocol; continuing it repeats only the chunks
    that have no results.
    """

    _label = 'filter transmembrane proteins'
    _possibleOutputs = {'outputProteomes': SetOfProteomes, 'outputSequences': SetOfSequences}

    ENGINE_TMBED = 0
    ENGINE_BIOLIB = 1
    ENGINE_DEEPTMHMM = 2

    FILTER_STEP = 'topology'

    def _defineParams(self, form):
        form.addSection(label='Input')
        self._defineInputProteins(form, label='Input proteins: ',
                                  help='Proteins whose topology is predicted and filtered.')
        form.addParam('engine', EnumParam,
                      choices=['TMbed', 'DeepTMHMM (BioLib)', 'DeepTMHMM (local)'],
                      default=self.ENGINE_TMBED, label='Predict topology with: ',
                      help='TMbed runs locally and needs no licence. DeepTMHMM on BioLib needs '
                           'no licence either but sends the sequences to an external server. '
                           'DeepTMHMM (local) needs the academic package set in {}.'
                           .format(DEEPTMHMM_PREDICTOR))
        form.addParam('useGpu', BooleanParam, default=False, label='Use GPU: ',
                      condition='engine == {}'.format(self.ENGINE_TMBED),
                      help='TMbed embeds the sequences much faster on a GPU with at least 12 GB '
                           'of memory, and falls back to the CPU if it does not fit.')
        form.addParam('chunkSize', IntParam, default=150, label='Proteins per chunk: ',
                      expertLevel=1,
                      help='Proteins are predicted in chunks of this size to bound the memory '
                           'use and to resume an interrupted prediction.')

        form.addSection(label='Filtering')
        form.addParam('keepTM', BooleanParam, default=True, label='Keep TM proteins: ',
                      help='Alpha-helical transmembrane proteins without a signal peptide.')
        form.addParam('keepSPTM', BooleanParam, default=False, label='Keep SP+TM proteins: ',
                      help='Alpha-helical transmembrane proteins with a signal peptide.')
        form.addParam('keepBETA', BooleanParam, default=False, label='Keep BETA proteins: ',
                      help='Beta-barrel outer membrane proteins.')
        form.addParam('minHelices', IntParam, default=1, label='Minimum membrane helices: ',
                      help='TM and SP+TM proteins need at least this many membrane helices.')
        form.addParallelSection(threads=4, mpi=0)

    def _insertAllSteps(self):
        convert = self._insertFunctionStep('convertInputStep')
        for proteome in self.getInputProteomes():
            self._insertFunctionStep('predictStep', proteome.getObjId(), prerequisites=[convert])
        self._insertFunctionStep('filterProteomesStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def _statsPath(self):
        return self._getExtraPath('topology_stats.json')

    def _proteomeDir(self, proteome, *paths):
        return self._getExtraPath(self.getProteomeName(proteome), *paths)

    def usesTMbed(self):
        return self.engine.get() == self.ENGINE_TMBED

    def _resultName(self):
        """Name of the prediction file each chunk leaves behind."""
        return TMBED_PRED if self.usesTMbed() else THREE_LINE

    def getTopologyFile(self, proteome):
        """Merged per-residue topology predictions of one organism."""
        return self._proteomeDir(proteome, 'topology.pred' if self.usesTMbed() else 'topology.3line')

    def getTmrsFile(self, proteome):
        """Merged membrane regions (GFF3) of one organism, written by DeepTMHMM only."""
        return self._proteomeDir(proteome, TMRS_GFF)

    def _keptClasses(self):
        flags = (('TM', self.keepTM), ('SP+TM', self.keepSPTM), ('BETA', self.keepBETA))
        return {name for name, param in flags if param.get()}

    # ---------------------------------------------------------------------
    # Prediction
    # ---------------------------------------------------------------------

    @staticmethod
    def getPredictorDir():
        """Folder of the academic DeepTMHMM package, holding predict.py."""
        return Plugin.getVar(DEEPTMHMM_PREDICTOR)

    def _runTMbed(self, chunk, outputDir):
        """Predict one chunk with TMbed, in the 3line format with inside/outside."""
        os.makedirs(outputDir, exist_ok=True)
        arguments = ('predict -f {} -p {} --out-format 4 --model-dir {} --threads {} {}'.format(
            shlex.quote(os.path.abspath(chunk)),
            shlex.quote(os.path.join(os.path.abspath(outputDir), TMBED_PRED)),
            shlex.quote(Plugin.getTMbedModelDir()), self.numberOfThreads.get(),
            '--use-gpu' if self.useGpu.get() else '--no-use-gpu'))
        Plugin.runCondaCommand(self, arguments, TMBED_DIC, 'tmbed')

    def _runBiolib(self, chunk, outputDir):
        """Predict one chunk with DeepTMHMM on BioLib, which writes into a subfolder."""
        os.makedirs(outputDir, exist_ok=True)
        Plugin.runCondaCommand(self, 'run {} --fasta {}'.format(
            DEEPTMHMM_BIOLIB_APP, shlex.quote(os.path.abspath(chunk))),
            TMBED_DIC, 'biolib', cwd=outputDir)
        results = os.path.join(outputDir, 'biolib_results')
        if os.path.isdir(results):
            for name in os.listdir(results):
                os.replace(os.path.join(results, name), os.path.join(outputDir, name))
            os.rmdir(results)

    def _runDeepTMHMM(self, chunk, outputDir):
        """Predict one chunk with the academic DeepTMHMM package."""
        # PyTorch >= 2.6 refuses DeepTMHMM's pickled models unless weights_only is off.
        Plugin.runCondaCommand(self, '--fasta {} --output-dir {}'.format(
            shlex.quote(os.path.abspath(chunk)), shlex.quote(os.path.abspath(outputDir))),
            DEEPTMHMM_DIC, 'TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 python predict.py',
            cwd=self.getPredictorDir())

    def _runPrediction(self, chunk, outputDir):
        runners = {self.ENGINE_TMBED: self._runTMbed, self.ENGINE_BIOLIB: self._runBiolib,
                   self.ENGINE_DEEPTMHMM: self._runDeepTMHMM}
        runners[self.engine.get()](chunk, outputDir)

    @staticmethod
    def _mergeFiles(paths, outputFile):
        temporary = outputFile + '.part'
        try:
            with open(temporary, 'w', encoding='utf-8') as target:
                for path in paths:
                    if os.path.isfile(path):
                        with open(path, encoding='utf-8') as source:
                            content = source.read()
                        target.write(content if content.endswith('\n') or not content else content + '\n')
            os.replace(temporary, outputFile)
        finally:
            if os.path.exists(temporary):
                os.remove(temporary)

    def predictStep(self, objId):
        proteome = self._getProteome(objId)
        chunks = splitFastaChunks(proteome.getProteinFile(), self._proteomeDir(proteome, 'chunks'),
                                  self.chunkSize.get())
        resultName, outputs = self._resultName(), []

        for i, chunk in enumerate(chunks, start=1):
            outputDir = self._proteomeDir(proteome, 'predictions',
                                          os.path.splitext(os.path.basename(chunk))[0])
            result = os.path.join(outputDir, resultName)
            outputs.append(outputDir)
            if os.path.isfile(result):
                continue
            if os.path.isdir(outputDir):
                shutil.rmtree(outputDir)
            self.info('{}: {} chunk {}/{}'.format(proteome.getObjLabel(),
                                                  self.getEnumText('engine'), i, len(chunks)))
            self._runPrediction(chunk, outputDir)
            if not os.path.isfile(result):
                raise RuntimeError('{} produced no {} for {}'.format(
                    self.getEnumText('engine'), resultName, chunk))

        self._mergeFiles([os.path.join(d, resultName) for d in outputs],
                         self.getTopologyFile(proteome))
        if not self.usesTMbed():
            self._mergeFiles([os.path.join(d, TMRS_GFF) for d in outputs],
                             self.getTmrsFile(proteome))

    # ---------------------------------------------------------------------
    # Filtering
    # ---------------------------------------------------------------------

    def _readPredictions(self, topologyFile):
        """Return ``{proteinId: (topologyClass, helixCount)}`` for one organism."""
        predictions = {}

        if self.usesTMbed():
            for proteinId, _, labels in iterTmbedPredictions(topologyFile):
                predictions[proteinId] = classifyTmbedLabels(labels)
        else:
            for proteinId, tag, _, topology in iterThreeLine(topologyFile):
                predictions[proteinId] = (tag, countTopologySegments(topology))

        return predictions

    def _selectIds(self, topologyFile, proteinIds):
        """Return the proteins to keep and the number of proteins per class."""
        keptClasses, minHelices = self._keptClasses(), self.minHelices.get()
        predictions = self._readPredictions(topologyFile)

        missing = [proteinId for proteinId in proteinIds if proteinId not in predictions]
        if missing:
            raise RuntimeError('{} gave no prediction for {} of {} proteins (e.g. {})'.format(
                self.getEnumText('engine'), len(missing), len(proteinIds), missing[0]))

        selected = set()
        for proteinId in proteinIds:
            tag, helices = predictions[proteinId]
            if tag in keptClasses and (tag not in HELIX_CLASSES or helices >= minHelices):
                selected.add(proteinId)

        counts = Counter(predictions[proteinId][0] for proteinId in proteinIds)
        return selected, {name: counts.get(name, 0) for name in sorted(counts, key=self._classOrder)}

    @staticmethod
    def _classOrder(name):
        return (TOPOLOGY_CLASSES.index(name), name) if name in TOPOLOGY_CLASSES else (len(TOPOLOGY_CLASSES), name)

    def filterProteomesStep(self):
        entries = []
        for proteome in self.getInputProteomes():
            name = self.getProteomeName(proteome)
            entry = proteomeEntry(proteome, topologyFile=self.getTopologyFile(proteome))
            try:
                inputFile = proteome.getProteinFile()
                selected, classes = self._selectIds(entry['topologyFile'], getFastaIds(inputFile))
                outputFile = self._getExtraPath('{}_transmembrane.faa'.format(name))
                total, kept = filterFastaByIds(inputFile, outputFile, selected, keepSelected=True)
                if not kept:
                    os.remove(outputFile)
                    raise RuntimeError('No protein passed the topology filter')
                entry['proteinFile'] = outputFile
                entry.update(buildFilterStats(name, total, kept, classCounts=classes))
            except Exception as exc:
                entry['error'] = str(exc)
                self.warning('Topology filtering failed for {}: {}'.format(name, exc))
            entries.append(entry)

        writeStats(self._statsPath(), entries)

    # ---------------------------------------------------------------------
    # Output
    # ---------------------------------------------------------------------

    def createOutputStep(self):
        entries = readStats(self._statsPath())
        valid = [entry for entry in entries if not entry['error']]

        self.createFilterOutputs(
            entries,
            proteomeLabel='Membrane proteins ({} organisms)'.format(len(valid)),
            sequenceLabel='Membrane proteins ({} proteins)'.format(
                sum(entry['kept'] for entry in valid)),
            emptyMessage='No input kept any protein after the topology filter.')

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = self._validateInputProteins()
        if not self._keptClasses():
            errors.append('Select at least one topology class to keep.')
        if self.chunkSize.get() is None or self.chunkSize.get() < 1:
            errors.append('Proteins per chunk must be at least 1.')
        if self.minHelices.get() is None or self.minHelices.get() < 0:
            errors.append('Minimum membrane helices cannot be negative.')

        if self.engine.get() == self.ENGINE_DEEPTMHMM:
            predictor = self.getPredictorDir()
            if not (predictor and os.path.isfile(os.path.join(predictor, 'predict.py'))):
                errors.append('DeepTMHMM was not found. Request the academic package from DTU '
                              'Health Tech and set {} to the folder holding predict.py, or use '
                              'TMbed, which needs no licence.'.format(DEEPTMHMM_PREDICTOR))

        inputProteomes = self.inputProteomes.get() if self.usesProteomes() else None
        if inputProteomes is not None:
            names = [proteome.getBaseName() for proteome in inputProteomes.iterProteomes()]
            repeated = sorted({name for name in names if name and names.count(name) > 1})
            if repeated:
                errors.append('Several proteomes share the name {}; their predictions would '
                              'overwrite each other.'.format(', '.join(repeated)))
        return errors

    def _warnings(self):
        warnings = []
        if self.engine.get() == self.ENGINE_BIOLIB:
            warnings.append('DeepTMHMM on BioLib sends every protein sequence to an external '
                            'server. Use TMbed to keep the sequences on this machine.')
        if self.usesTMbed() and not os.path.isdir(Plugin.getTMbedModelDir()):
            warnings.append('The TMbed encoder model is not installed in {}, so TMbed will '
                            'download it (2.25 GB) on its first run.'.format(Plugin.getTMbedModelDir()))
        return warnings

    def _summary(self):
        try:
            entries = readStats(self._statsPath())
        except (OSError, ValueError):
            return ['No proteomes filtered yet.']

        return ['{}: {}'.format(
            entry['scientificName'] or entry['accession'],
            entry['error'] or '{} of {} proteins kept ({}%); {}'.format(
                entry['kept'], entry['total'], entry['percentageKept'],
                ', '.join('{} {}'.format(n, c) for c, n in entry['classCounts'].items()))
        ) for entry in entries]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        kept = ', '.join(sorted(self._keptClasses(), key=self._classOrder))
        return ['Membrane topology was predicted with {} and proteins classified as {} were '
                'kept{}.'.format(
                    self.getEnumText('engine'), kept,
                    ' (at least {} membrane helices for alpha-helical classes)'.format(
                        self.minHelices.get()) if self.minHelices.get() > 1 else '')]
