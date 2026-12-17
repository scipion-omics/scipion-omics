# **************************************************************************
# *
# * Scipion-Omics: per-organism statistics of the proteome filtering steps
# * of the antimicrobial target workflow.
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

import numpy as np

from pwem.viewers import EmPlotter, TableView
from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer

from pwomics.protocols import (ProtBlastpFilter, ProtClusterProteomes,
                              ProtFilterPlasmidProteins, ProtTopologyFilter)
from pwomics.utils.utilsProteome import getBestHits, isHomologousHit, readStats


def organismLabel(entry):
    """Readable label for one organism of a filtering statistics file."""
    name, accession = entry.get('scientificName'), entry.get('accession')
    if name and accession:
        return '{} ({})'.format(name, accession)
    return name or accession or entry.get('name') or '?'


def filteredEntries(entries):
    """Organisms that were filtered without error."""
    return [entry for entry in entries if not entry.get('error')]


def filterTableRows(entries):
    """One row per organism: label, total, kept, removed, % kept, or the error."""
    rows = []
    for entry in entries:
        if entry.get('error'):
            rows.append((organismLabel(entry), '-', '-', '-', '-', entry['error']))
        else:
            rows.append((organismLabel(entry), entry['total'], entry['kept'], entry['removed'],
                         '{:.2f}'.format(entry['percentageKept']), ''))
    return rows


# What each topology class means, for the column headers of the class table.
# Scipion title-cases a header, so these read well without all-caps acronyms.
TOPOLOGY_CLASS_LABELS = {
    'TM': 'Transmembrane (helix)',
    'SP+TM': 'Transmembrane + signal peptide',
    'SP': 'Signal peptide only',
    'GLOB': 'Globular (soluble)',
    'BETA': 'Beta-barrel',
}


def topologyClassLabel(name):
    """The full name of a topology class, or the class itself if it is unknown."""
    return TOPOLOGY_CLASS_LABELS.get(name, name)


def topologyClassRows(entries):
    """Return the topology classes seen and one row of class counts per organism."""
    classes = []
    for entry in filteredEntries(entries):
        for name in entry.get('classCounts', {}):
            if name not in classes:
                classes.append(name)
    rows = [(organismLabel(entry),) + tuple(entry['classCounts'].get(name, 0) for name in classes)
            for entry in filteredEntries(entries)]
    return classes, rows


def bestHitRows(entries, minIdentity, minCoverage=0):
    """One row per protein with a BLASTP hit: its best hit and whether it is a homologue."""
    rows = []
    for entry in filteredEntries(entries):
        hitsFile = entry.get('hitsFile')
        if not (hitsFile and os.path.isfile(hitsFile)):
            continue
        for proteinId, hit in getBestHits(hitsFile).items():
            rows.append((organismLabel(entry), proteinId, hit['sseqid'],
                         '{:.2f}'.format(hit['pident']), '{:.3g}'.format(hit['evalue']),
                         '{:g}'.format(hit['qcovs']), '{:g}'.format(hit['bitscore']),
                         'yes' if isHomologousHit(hit, minIdentity, minCoverage) else 'no'))
    return rows


def readClusters(clustersFile):
    """One dict per CD-HIT cluster of a clusters.tsv: id, size, organisms, kept, representative."""
    clusters = {}
    with open(clustersFile, encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            cluster = clusters.setdefault(row['clusterId'], dict(
                clusterId=int(row['clusterId']), size=int(row['clusterSize']),
                organisms=int(row['numOrganisms']), kept=row['kept'] == '1',
                representative='', description=''))
            if row['representative'] == '1':
                cluster['representative'], cluster['description'] = row['memberId'], row['description']
    return list(clusters.values())


def conservedClusterRows(clusters):
    """Conserved clusters, most widespread first: id, size, organisms, representative, description."""
    kept = sorted((c for c in clusters if c['kept']),
                  key=lambda c: (-c['organisms'], -c['size'], c['clusterId']))
    return [(c['clusterId'], c['size'], c['organisms'], c['representative'], c['description'])
            for c in kept]


def plotClusterHistograms(sizeAx, organismAx, clusters, minProteins, minOrganisms):
    """Distribution of cluster sizes and of organisms per cluster, with the thresholds."""
    for ax, key, threshold, label in ((sizeAx, 'size', minProteins, 'Proteins per cluster'),
                                      (organismAx, 'organisms', minOrganisms, 'Organisms per cluster')):
        values = [cluster[key] for cluster in clusters]
        top = max(values + [threshold])
        ax.hist(values, bins=np.arange(0.5, top + 1.5, 1), log=True)
        ax.axvline(threshold - 0.5, color='red', linestyle='--',
                   label='Minimum ({})'.format(threshold))
        ax.set_xlabel(label)
        ax.set_ylabel('Clusters')
        ax.legend()


def plotFilterBarplot(ax, entries):
    """Total versus kept proteins per organism, as analysis/plot.py draws them."""
    entries = filteredEntries(entries)
    names = [organismLabel(entry) for entry in entries]
    total = [entry['total'] for entry in entries]
    kept = [entry['kept'] for entry in entries]
    x, width = np.arange(len(names)), 0.35

    totalBars = ax.bar(x - width / 2, total, width, label='Total ({:,})'.format(sum(total)))
    keptBars = ax.bar(x + width / 2, kept, width, label='Kept ({:,})'.format(sum(kept)))
    for bars in (totalBars, keptBars):
        for bar in bars:
            ax.annotate('{:,}'.format(int(bar.get_height())),
                        (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                        ha='center', va='bottom', fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=90, fontsize=8)
    ax.legend()
    return totalBars, keptBars


def plotRetentionHeatmap(ax, entries):
    """Percentage of proteins kept per organism, as a one-column heatmap."""
    entries = filteredEntries(entries)
    percentages = np.array([[entry['percentageKept']] for entry in entries], dtype=float)
    image = ax.imshow(percentages, aspect='auto', vmin=0, vmax=100, cmap='viridis')
    ax.set_yticks(range(len(entries)))
    ax.set_yticklabels([organismLabel(entry) for entry in entries], fontsize=8)
    ax.set_xticks([0])
    ax.set_xticklabels(['Retention %'])
    for row, value in enumerate(percentages[:, 0]):
        ax.text(0, row, '{:.1f}'.format(value), ha='center', va='center',
                color='white' if value < 50 else 'black', fontsize=8)
    return image


class ProteomeFilterViewer(ProtocolViewer):
    """Proteins kept and removed per organism by a proteome filtering step."""

    _label = 'Proteome filtering viewer'
    _targets = [ProtFilterPlasmidProteins, ProtTopologyFilter, ProtBlastpFilter,
                ProtClusterProteomes]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Filtering statistics')
        form.addParam('showTable', LabelParam, label='Table per organism')
        form.addParam('showBarplot', LabelParam, label='Total vs kept proteins (bar plot)')
        form.addParam('showHeatmap', LabelParam, label='Percentage kept (heat map)')
        if isinstance(self.protocol, ProtTopologyFilter):
            form.addParam('showClasses', LabelParam, label='Proteins per topology class')
        if isinstance(self.protocol, ProtBlastpFilter):
            form.addParam('showHits', LabelParam, label='Best BLASTP hit per protein')
        if isinstance(self.protocol, ProtClusterProteomes):
            form.addParam('showClusters', LabelParam, label='Conserved clusters')
            form.addParam('showClusterHistograms', LabelParam,
                          label='Cluster size and organisms (histograms)')

    def _getVisualizeDict(self):
        return {'showTable': self._showTable, 'showBarplot': self._showBarplot,
                'showHeatmap': self._showHeatmap, 'showClasses': self._showClasses,
                'showHits': self._showHits, 'showClusters': self._showClusters,
                'showClusterHistograms': self._showClusterHistograms}

    def _title(self):
        return '{} statistics'.format(self.protocol.getRunName())

    def _readEntries(self, requireFiltered=False):
        try:
            entries = readStats(self.protocol._statsPath())
        except (OSError, ValueError):
            raise RuntimeError('The protocol has not written its filtering statistics yet.')
        if requireFiltered and not filteredEntries(entries):
            raise RuntimeError('No organism was filtered successfully.')
        return entries

    def _showTable(self, paramName=None):
        try:
            entries = self._readEntries()
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        rows = filterTableRows(entries)
        TableView(headerList=['Organism', 'Total', 'Kept', 'Removed', 'Kept (%)', 'Error'],
                  dataList=rows, title=self._title(), mesg='One row per input organism.',
                  height=min(max(len(rows), 3), 25), width=1100)
        return []

    def _showBarplot(self, paramName=None):
        try:
            entries = self._readEntries(requireFiltered=True)
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(), figsize=(12, 6))
        ax = plotter.createSubPlot('{} effect'.format(self.protocol.getRunName()), 'Organism', 'Proteins')
        plotFilterBarplot(ax, entries)
        plotter.tightLayout()
        return [plotter]

    def _showHeatmap(self, paramName=None):
        try:
            entries = self._readEntries(requireFiltered=True)
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(),
                            figsize=(6, max(4, 0.3 * len(filteredEntries(entries)) + 2)))
        ax = plotter.createSubPlot('{} retention'.format(self.protocol.getRunName()), '', '')
        image = plotRetentionHeatmap(ax, entries)
        plotter.getFigure().colorbar(image, ax=ax, label='Percentage kept')
        plotter.tightLayout()
        return [plotter]

    def _keptClasses(self):
        """The classes this run kept, named as the table names them."""
        kept = [name for name, param in (('TM', 'keepTM'), ('SP+TM', 'keepSPTM'),
                                         ('BETA', 'keepBETA'))
                if getattr(self.protocol, param, None) and getattr(self.protocol, param).get()]
        return ', '.join(topologyClassLabel(name) for name in kept) or 'none'

    def _showClasses(self, paramName=None):
        try:
            classes, rows = topologyClassRows(self._readEntries(requireFiltered=True))
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        TableView(headerList=['Organism'] + [topologyClassLabel(name) for name in classes],
                  dataList=rows, title=self._title(),
                  mesg='Proteins per predicted topology class, before filtering. '
                       'Kept: {}.'.format(self._keptClasses()),
                  height=min(max(len(rows), 3), 25), width=1200)
        return []

    def _showHits(self, paramName=None):
        try:
            entries = self._readEntries(requireFiltered=True)
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        rows = bestHitRows(entries, self.protocol.minIdentity.get(), self.protocol.minCoverage.get())
        if not rows:
            return [self.errorMessage('No protein had a BLASTP hit in the reference.', self._title())]
        TableView(headerList=['Organism', 'Protein', 'Best hit', 'Identity (%)', 'E-value',
                              'Query coverage (%)', 'Bit score', 'Homologue'],
                  dataList=rows, title=self._title(),
                  mesg='Proteins without any hit are not listed.',
                  height=min(max(len(rows), 3), 25), width=1200)
        return []

    def _readClusters(self):
        clustersFile = self.protocol.getClustersFile()
        if not os.path.isfile(clustersFile):
            raise RuntimeError('The protocol has not clustered the proteins yet.')
        return readClusters(clustersFile)

    def _showClusters(self, paramName=None):
        try:
            rows = conservedClusterRows(self._readClusters())
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        if not rows:
            return [self.errorMessage('No cluster passed the conservation thresholds.', self._title())]
        TableView(headerList=['Cluster', 'Proteins', 'Organisms', 'Representative', 'Description'],
                  dataList=rows, title=self._title(),
                  mesg='Proteins of each cluster: extra/clusters/cluster_<id>.faa',
                  height=min(max(len(rows), 3), 25), width=1200)
        return []

    def _showClusterHistograms(self, paramName=None):
        try:
            clusters = self._readClusters()
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        plotter = EmPlotter(x=1, y=2, windowTitle=self._title(), figsize=(12, 5))
        sizeAx = plotter.createSubPlot('Cluster size', 'Proteins per cluster', 'Clusters')
        organismAx = plotter.createSubPlot('Conservation', 'Organisms per cluster', 'Clusters')
        plotClusterHistograms(sizeAx, organismAx, clusters, self.protocol.minProteins.get(),
                              self.protocol.minOrganisms.get())
        plotter.tightLayout()
        return [plotter]
