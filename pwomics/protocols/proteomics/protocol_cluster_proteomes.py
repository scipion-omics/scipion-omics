# **************************************************************************
# *
# * Scipion-Omics: cluster the proteins of several proteomes with CD-HIT and
# * keep the families conserved across organisms.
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

import csv
import os
import shlex
import shutil

from pwem.objects import Sequence, SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.object import Float, Integer, String
from pyworkflow.protocol.params import FloatParam, IntParam, PointerParam

from pwomics import Plugin
from pwomics.constants import AMRTARGETS_DIC, CDHIT_DIC
from pwomics.objects import SetOfProteomes
from pwomics.protocols.proteomics.protocol_proteome_base import ProteomeInputMixin
from pwomics.utils.utilsProteome import (buildFilterStats, cdhitWordSize, filterFastaByIds,
                                        getRecordId, iterFastaRecords, joinOrganismId,
                                        parseCdHitClusters, readStats, splitOrganismId,
                                        summariseCluster, writeFastaRecords, writeStats)

MERGED_FASTA = 'merged.faa'
CDHIT_OUTPUT = 'cdhit.faa'
CLUSTERS_TSV = 'clusters.tsv'
CLUSTERS_DIR = 'clusters'
CLUSTER_COLUMNS = ('clusterId', 'clusterSize', 'numOrganisms', 'kept', 'memberId', 'organism',
                   'proteinId', 'length', 'identity', 'representative', 'description')


class ProtClusterProteomes(ProteomeInputMixin, OmicsProtocol):
    """Cluster the proteins of several organisms with CD-HIT and keep the conserved families.

    A target present in many pathogens can lead to a broad-spectrum drug.
    The proteins of every input proteome are merged, named
    ``<organism>|<protein>``, and clustered with CD-HIT at the given
    identity (90 % by default, as in the original workflow). A cluster is
    kept when it has at least the minimum number of proteins and of
    distinct organisms (5 and 5 by default).

    CD-HIT measures identity over the full length of the shorter protein and
    leaves out proteins of 10 residues or fewer.

    Input
    -----
    A ``SetOfProteomes``, one item per organism, or any ``SetOfSequences``.
    Sequences are split back into organisms by the ``_organism`` attribute
    the filters of this workflow tag them with; sequences without it are
    treated as one organism, which then only makes sense with a minimum of
    one organism per cluster.

    Output
    ------
    outputSequences : SetOfSequences
        The representative protein of every conserved cluster (the longest,
        as CD-HIT picks it), named ``<organism>|<protein>``, with the
        attributes ``_clusterId``, ``_clusterSize``, ``_numOrganisms``,
        ``_organisms`` (accessions, comma separated), ``_organism`` and
        ``_accession`` of the representative.
    outputProteomes : SetOfProteomes
        One ``Proteome`` per organism with at least one protein in a
        conserved cluster, holding those proteins, tagged with the
        ``conservation`` filtering step.
    extra/clusters.tsv
        Every member of every cluster, conserved or not.
    extra/clusters/cluster_<id>.faa
        The proteins of each conserved cluster.
    extra/clusters_stats.json, extra/clusters_summary.json
        Proteins kept per organism, and the totals of the clustering.
    """

    _label = 'cluster conserved proteins (CD-HIT)'
    _possibleOutputs = {'outputSequences': SetOfSequences, 'outputProteomes': SetOfProteomes}

    FILTER_STEP = 'conservation'
    GROUP_BY_ORGANISM = True

    def _defineParams(self, form):
        form.addSection(label='Input')
        self._defineInputProteins(form, label='Input proteins: ',
                                  help='Proteins of the organisms to compare.')

        form.addSection(label='Clustering')
        form.addParam('identity', FloatParam, default=0.9, label='Sequence identity: ',
                      help='CD-HIT identity threshold, from 0.4 to 1, over the length of the '
                           'shorter protein.')
        form.addParam('wordSize', IntParam, default=0, label='Word size: ', expertLevel=1,
                      help='CD-HIT word length. 0 picks the one CD-HIT recommends for the '
                           'identity: 5 from 0.7, 4 from 0.6, 3 from 0.5 and 2 from 0.4.')
        form.addParam('memory', IntParam, default=0, label='Memory limit (MB): ', expertLevel=1,
                      help='Memory CD-HIT may use; 0 means no limit.')
        form.addParam('minProteins', IntParam, default=5, label='Minimum proteins per cluster: ',
                      help='Clusters with fewer proteins are discarded.')
        form.addParam('minOrganisms', IntParam, default=5, label='Minimum organisms per cluster: ',
                      help='Clusters found in fewer distinct organisms are discarded. It cannot '
                           'exceed the number of input proteomes.')
        form.addParallelSection(threads=4, mpi=0)

    def _insertAllSteps(self):
        self._insertFunctionStep('convertInputStep')
        self._insertFunctionStep('mergeStep')
        self._insertFunctionStep('clusterStep')
        self._insertFunctionStep('filterClustersStep')
        self._insertFunctionStep('createOutputStep')

    # ---------------------------------------------------------------------
    # Paths
    # ---------------------------------------------------------------------

    def _statsPath(self):
        return self._getExtraPath('clusters_stats.json')

    def _summaryPath(self):
        return self._getExtraPath('clusters_summary.json')

    def getClustersFile(self):
        return self._getExtraPath(CLUSTERS_TSV)

    def getClusterFasta(self, clusterId):
        return self._getExtraPath(CLUSTERS_DIR, 'cluster_{}.faa'.format(clusterId))

    def _clstrPath(self):
        return self._getExtraPath(CDHIT_OUTPUT + '.clstr')

    def _proteomesByName(self):
        """The input organisms, by the name their proteins are prefixed with."""
        return {self.getProteomeName(proteome): proteome
                for proteome in self.getInputProteomes()}

    def getWordSize(self):
        return self.wordSize.get() or cdhitWordSize(self.identity.get())

    # ---------------------------------------------------------------------
    # Steps
    # ---------------------------------------------------------------------

    def mergeStep(self):
        """Put every protein in one FASTA, named <organism>|<protein>."""
        def records():
            for name, proteome in self._proteomesByName().items():
                for header, lines in iterFastaRecords(proteome.getProteinFile()):
                    proteinId, _, description = header.partition(' ')
                    yield '{} {}'.format(joinOrganismId(name, proteinId), description).strip(), lines

        writeFastaRecords(records(), self._getExtraPath(MERGED_FASTA))

    def clusterStep(self):
        if os.path.isfile(self._clstrPath()):
            return
        output = os.path.abspath(self._getExtraPath(CDHIT_OUTPUT))
        Plugin.runCondaCommand(self, '-i {} -o {} -c {} -n {} -d 0 -M {} -T {}'.format(
            shlex.quote(os.path.abspath(self._getExtraPath(MERGED_FASTA))), shlex.quote(output),
            self.identity.get(), self.getWordSize(), self.memory.get(), self.numberOfThreads.get()),
            AMRTARGETS_DIC, 'cd-hit')
        if not os.path.isfile(self._clstrPath()):
            raise RuntimeError('CD-HIT produced no cluster file.')

    def _isKept(self, size, organisms):
        return size >= self.minProteins.get() and len(organisms) >= self.minOrganisms.get()

    def filterClustersStep(self):
        clusters = parseCdHitClusters(self._clstrPath())
        merged = {getRecordId(header): (header, lines)
                  for header, lines in iterFastaRecords(self._getExtraPath(MERGED_FASTA))}

        clustersDir = self._getExtraPath(CLUSTERS_DIR)
        if os.path.isdir(clustersDir):
            shutil.rmtree(clustersDir)
        os.makedirs(clustersDir)

        keptIds, sized, kept = set(), 0, []
        temporary = self.getClustersFile() + '.part'
        with open(temporary, 'w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(CLUSTER_COLUMNS)
            for cluster in clusters:
                representative, size, organisms = summariseCluster(cluster)
                isKept = self._isKept(size, organisms)
                sized += size >= self.minProteins.get()
                for member in cluster['members']:
                    organism, proteinId = splitOrganismId(member['id'])
                    description = merged.get(member['id'], ('', []))[0].partition(' ')[2]
                    writer.writerow((cluster['clusterId'], size, len(organisms), int(isKept),
                                     member['id'], organism, proteinId, member['length'],
                                     member['identity'], int(member['representative']), description))
                if isKept:
                    memberIds = [member['id'] for member in cluster['members']]
                    keptIds.update(memberIds)
                    writeFastaRecords((merged[memberId] for memberId in memberIds),
                                      self.getClusterFasta(cluster['clusterId']))
                    kept.append(dict(clusterId=cluster['clusterId'], representative=representative['id'],
                                     size=size, organisms=organisms))
        os.replace(temporary, self.getClustersFile())

        clustered = sum(len(cluster['members']) for cluster in clusters)
        writeStats(self._summaryPath(), dict(
            proteins=len(merged), clusteredProteins=clustered, shortProteins=len(merged) - clustered,
            totalClusters=len(clusters), clustersWithMinProteins=sized, keptClusters=len(kept),
            proteinsKept=len(keptIds),
            percentageKept=round(len(kept) / len(clusters) * 100, 2) if clusters else 0.0,
            avgProteinsPerCluster=round(sum(c['size'] for c in kept) / len(kept), 2) if kept else 0.0,
            avgOrganismsPerCluster=round(sum(len(c['organisms']) for c in kept) / len(kept), 2)
            if kept else 0.0,
            clusters=kept))

        self._filterProteomes(keptIds)

    def _filterProteomes(self, keptIds):
        """Keep, per organism, the proteins of the conserved clusters."""
        selected = {}
        for memberId in keptIds:
            organism, proteinId = splitOrganismId(memberId)
            selected.setdefault(organism, set()).add(proteinId)

        entries = []
        for name, proteome in self._proteomesByName().items():
            entry = dict(objId=proteome.getObjId(), scientificName=proteome.getScientificName(),
                         accession=proteome.getAccession(), proteinFile=None, error=None)
            outputFile = self._getExtraPath('{}_conserved.faa'.format(name))
            total, count = filterFastaByIds(proteome.getProteinFile(), outputFile,
                                            selected.get(name, set()), keepSelected=True)
            entry.update(buildFilterStats(name, total, count))
            if count:
                entry['proteinFile'] = outputFile
            else:
                os.remove(outputFile)
                entry['error'] = 'No protein in a conserved cluster'
            entries.append(entry)
        writeStats(self._statsPath(), entries)

    def createOutputStep(self):
        summary = readStats(self._summaryPath())
        if not summary['clusters']:
            raise RuntimeError('No cluster has at least {} proteins from {} organisms; lower the '
                               'thresholds or add organisms.'.format(self.minProteins.get(),
                                                                     self.minOrganisms.get()))
        proteomes = self._proteomesByName()
        merged = {getRecordId(header): (header, lines)
                  for header, lines in iterFastaRecords(self._getExtraPath(MERGED_FASTA))}

        outputSequences = SetOfSequences().create(outputPath=self._getPath())
        outputSequences.setObjLabel('Conserved cluster representatives ({})'.format(
            len(summary['clusters'])))
        for cluster in summary['clusters']:
            header, lines = merged[cluster['representative']]
            organism, proteinId = splitOrganismId(cluster['representative'])
            proteome = proteomes[organism]
            sequence = Sequence(id=cluster['representative'], name=proteinId,
                                sequence=''.join(line.strip() for line in lines),
                                description=header.partition(' ')[2], isAminoacids=True)
            sequence._clusterId = Integer(cluster['clusterId'])
            sequence._clusterSize = Integer(cluster['size'])
            sequence._numOrganisms = Integer(len(cluster['organisms']))
            sequence._organisms = String(','.join(
                proteomes[name].getAccession() or name for name in cluster['organisms']))
            sequence._organism = String(proteome.getScientificName())
            sequence._accession = String(proteome.getAccession())
            sequence._conservation = Float(round(
                len(cluster['organisms']) / len(proteomes) * 100, 2))
            outputSequences.append(sequence)

        outputProteomes = SetOfProteomes().create(outputPath=self._getPath())
        valid = [entry for entry in readStats(self._statsPath()) if not entry['error']]
        outputProteomes.setObjLabel('Conserved proteins ({} organisms)'.format(len(valid)))
        for entry in valid:
            proteome = self._getProteome(entry['objId'])
            proteome.setProteinFile(entry['proteinFile'])
            proteome.setProteinCount(entry['kept'])
            proteome.setFilterStep(self.FILTER_STEP)
            outputProteomes.append(proteome)

        self._defineOutputs(outputSequences=outputSequences, outputProteomes=outputProteomes)
        self._defineSourceRelation(self.getInputPointer(), outputSequences)
        self._defineSourceRelation(self.getInputPointer(), outputProteomes)

    # ---------------------------------------------------------------------
    # Info
    # ---------------------------------------------------------------------

    def _validate(self):
        errors = self._validateInputProteins()
        identity = self.identity.get()
        if identity is None or not 0.4 <= identity <= 1:
            errors.append('The sequence identity must be between 0.4 and 1.')
        elif self.wordSize.get() and not 2 <= self.wordSize.get() <= 5:
            errors.append('The word size must be between 2 and 5, or 0 to pick it from the identity.')
        elif self.wordSize.get() and self.wordSize.get() > cdhitWordSize(identity):
            errors.append('A word size of {} is too long for {} identity; use at most {}.'.format(
                self.wordSize.get(), identity, cdhitWordSize(identity)))
        if (self.memory.get() or 0) < 0:
            errors.append('The memory limit cannot be negative.')
        if (self.minProteins.get() or 0) < 1 or (self.minOrganisms.get() or 0) < 1:
            errors.append('The minimum proteins and organisms per cluster must be at least 1.')

        if not errors:
            names = [self.getProteomeName(proteome) for proteome in self.getInputProteomes()]
            repeated = sorted({name for name in names if names.count(name) > 1})
            if repeated:
                errors.append('Several proteomes share the name {}; their proteins could not be '
                              'told apart.'.format(', '.join(repeated)))
            if (self.minOrganisms.get() or 0) > len(names):
                errors.append('The minimum organisms per cluster ({}) exceeds the {} input '
                              'organism(s), so no cluster could pass.{}'.format(
                                  self.minOrganisms.get(), len(names),
                                  ' The input sequences carry no organism, so they count as one.'
                                  if not self.usesProteomes() and len(names) == 1 else ''))
        return errors

    def _summary(self):
        try:
            summary = readStats(self._summaryPath())
        except (OSError, ValueError):
            return ['No proteins clustered yet.']
        return ['{proteins} proteins in {totalClusters} clusters; {clustersWithMinProteins} with at '
                'least {minProteins} proteins and {keptClusters} also in at least {minOrganisms} '
                'organisms ({proteinsKept} proteins, {avgOrganismsPerCluster} organisms per '
                'cluster on average).'.format(minProteins=self.minProteins.get(),
                                              minOrganisms=self.minOrganisms.get(), **summary)]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        return ['Proteins were clustered with CD-HIT {} at {}% identity (word size {}), and clusters '
                'with at least {} proteins from at least {} organisms were kept as conserved.'.format(
                    CDHIT_DIC['version'], round(self.identity.get() * 100, 2), self.getWordSize(),
                    self.minProteins.get(), self.minOrganisms.get())]
