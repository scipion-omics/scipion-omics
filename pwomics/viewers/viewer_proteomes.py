# **************************************************************************
# *
# * Scipion-Omics: inspect a set of proteomes.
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

"""Viewer of a set of proteomes: the organisms, their files and their sizes."""

import os

from pwem.viewers import EmPlotter, TableView
from pyworkflow.gui.text import openTextFileEditor
from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer

from pwomics.objects import Proteome, SetOfProteomes
from pwomics.protocols import ProtDownloadDEG, ProtDownloadProteome

PROTEOME_COLUMNS = ('Organism', 'Accession', 'Assembly', 'Source', 'Proteins', 'Last filter',
                    'Protein FASTA', 'Annotation')


def proteomeRows(proteomes):
    """One row per organism, with its metadata and the state of its files."""
    rows = []
    for proteome in proteomes:
        rows.append((
            proteome.getScientificName() or '',
            proteome.getAccession() or '',
            proteome.getAssembly() or '',
            proteome.getSource() or '',
            proteome.getProteinCount() if proteome.hasProteinCount() else '',
            proteome.getFilterStep() or '-',
            fileLabel(proteome.getProteinFile()),
            fileLabel(proteome.getGffFile()),
        ))
    return rows


def fileLabel(path):
    """The file name, its size, or why it cannot be read."""
    if not path:
        return '-'
    if not os.path.isfile(path):
        return '{} (missing)'.format(os.path.basename(path))
    return '{} ({})'.format(os.path.basename(path), humanSize(os.path.getsize(path)))


def humanSize(size):
    for unit in ('B', 'KB', 'MB', 'GB'):
        if size < 1024 or unit == 'GB':
            return '{:.0f} {}'.format(size, unit) if unit == 'B' else '{:.1f} {}'.format(size, unit)
        size /= 1024.0


def plotProteinCounts(ax, proteomes):
    """Proteins per organism, largest first."""
    counts = [(proteome.getScientificName() or proteome.getAccession() or '?',
               proteome.getProteinCount() or 0) for proteome in proteomes]
    counts.sort(key=lambda item: (-item[1], item[0]))

    labels = [name for name, _ in counts]
    values = [value for _, value in counts]
    positions = range(len(values))

    ax.barh(list(positions), values, color='#4C72B0')
    ax.set_yticks(list(positions))
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel('Proteins')
    for position, value in zip(positions, values):
        ax.text(value, position, ' {}'.format(value), va='center', fontsize=8)
    return ax


class SetOfProteomesViewer(ProtocolViewer):
    """What a set of proteomes holds: organisms, protein counts and files.

    Opens on a ``SetOfProteomes`` or a single ``Proteome``, whichever
    protocol produced it, so the input and the output of every step of the
    antimicrobial target workflow can be checked. It is also the viewer of
    the download protocols: without one of their own, Analyze results would
    open their outputs with the first generic viewer Scipion finds.
    """

    _label = 'Proteomes viewer'
    _targets = [SetOfProteomes, Proteome, ProtDownloadProteome, ProtDownloadDEG]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Proteomes')
        form.addParam('showTable', LabelParam, label='Table of organisms')
        form.addParam('showCounts', LabelParam, label='Proteins per organism (bar plot)')
        form.addParam('openFasta', LabelParam, label='Open the protein FASTA files')
        form.addParam('openAnnotation', LabelParam, label='Open the GFF3 annotations')

    def _getVisualizeDict(self):
        return {'showTable': self._showTable, 'showCounts': self._showCounts,
                'openFasta': self._openFasta, 'openAnnotation': self._openAnnotation}

    def _proteomes(self):
        """The proteomes to show, whether a set or a single item was opened."""
        obj = self.protocol
        if isinstance(obj, Proteome):
            return [obj]
        if not isinstance(obj, SetOfProteomes):
            # A download protocol: show the proteomes it produced.
            obj = getattr(obj, 'outputProteomes', None)
            if obj is None:
                return []
        return list(obj.iterProteomes())

    def _title(self):
        return 'Proteomes'

    def _showTable(self, paramName=None):
        proteomes = self._proteomes()
        if not proteomes:
            return [self.errorMessage('There are no proteomes to show yet.', self._title())]
        rows = proteomeRows(proteomes)
        TableView(headerList=list(PROTEOME_COLUMNS), dataList=rows, title=self._title(),
                  mesg='One row per organism. Sizes are those of the files on disk.',
                  height=min(max(len(rows), 3), 25), width=1200)
        return []

    def _showCounts(self, paramName=None):
        proteomes = [proteome for proteome in self._proteomes() if proteome.getProteinCount()]
        if not proteomes:
            return [self.errorMessage('No proteome knows how many proteins it holds.',
                                      self._title())]

        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(),
                            figsize=(9, max(3, 0.4 * len(proteomes) + 1.5)))
        ax = plotter.createSubPlot('Proteins per organism', '', '')
        plotProteinCounts(ax, proteomes)
        plotter.tightLayout()
        return [plotter]

    def _openFiles(self, paths, what):
        missing = [path for path in paths if not (path and os.path.isfile(path))]
        existing = [path for path in dict.fromkeys(paths) if path and os.path.isfile(path)]

        if not existing:
            return [self.errorMessage('No {} file to open.'.format(what), self._title())]

        for path in existing:
            openTextFileEditor(path)

        if missing:
            return [self.errorMessage('{} of the {} files are missing.'.format(len(missing), what),
                                      self._title())]
        return []

    def _openFasta(self, paramName=None):
        return self._openFiles([proteome.getProteinFile() for proteome in self._proteomes()],
                               'protein FASTA')

    def _openAnnotation(self, paramName=None):
        return self._openFiles([proteome.getGffFile() for proteome in self._proteomes()],
                               'annotation')
