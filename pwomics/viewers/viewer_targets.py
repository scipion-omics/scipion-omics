# **************************************************************************
# *
# * Scipion-Omics: ranking of the antimicrobial target prioritisation.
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
from pyworkflow.protocol.params import IntParam, LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer

from pwomics.protocols import ProtPrioritizeTargets
from pwomics.utils.utilsProteome import PRIORITIES

PRIORITY_COLORS = {'HIGH': '#c0392b', 'MEDIUM': '#e67e22', 'LOW': '#7f8c8d'}


def readCandidates(candidatesFile):
    """Rows of a candidates.tsv, with numeric scores."""
    with open(candidatesFile, encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    for row in rows:
        row['rank'] = int(row['rank'])
        for column in ('go_score', 'ko_score', 'map_score', 'total_score'):
            row[column] = float(row[column])
    return rows


def candidateTableRows(candidates):
    return [(c['rank'], c['protein_id'], c['preferred_name'], c['description'],
             '{:g}'.format(c['go_score']), '{:g}'.format(c['ko_score']), '{:g}'.format(c['map_score']),
             '{:g}'.format(c['total_score']), c['priority'], c['categories']) for c in candidates]


def plotPriorityCounts(ax, candidates):
    counts = [sum(c['priority'] == priority for c in candidates) for priority in PRIORITIES]
    bars = ax.bar(PRIORITIES, counts, color=[PRIORITY_COLORS[p] for p in PRIORITIES])
    for bar, count in zip(bars, counts):
        ax.annotate(str(count), (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                    ha='center', va='bottom')
    return bars


def plotScoreComposition(ax, candidates, top=30):
    """GO, ko and map scores of the best candidates, stacked, best on top."""
    candidates = candidates[:top]
    positions = np.arange(len(candidates))
    left = np.zeros(len(candidates))
    for column, label in (('go_score', 'GO'), ('ko_score', 'KEGG ko'), ('map_score', 'KEGG map')):
        values = np.array([c[column] for c in candidates])
        ax.barh(positions, values, left=left, label=label)
        left += values
    ax.set_yticks(positions)
    ax.set_yticklabels(['{} {}'.format(c['protein_id'], c['preferred_name']).strip()
                        for c in candidates], fontsize=7)
    ax.invert_yaxis()
    ax.legend()
    return left


class TargetPrioritizationViewer(ProtocolViewer):
    """Ranked antimicrobial target candidates."""

    _label = 'Target prioritization viewer'
    _targets = [ProtPrioritizeTargets]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Ranking')
        form.addParam('showTable', LabelParam, label='Ranked candidates')
        form.addParam('showPriorities', LabelParam, label='Candidates per priority')
        form.addParam('topCandidates', IntParam, default=30, label='Candidates to plot: ')
        form.addParam('showComposition', LabelParam, label='Score composition of the best candidates')

    def _getVisualizeDict(self):
        return {'showTable': self._showTable, 'showPriorities': self._showPriorities,
                'showComposition': self._showComposition}

    def _title(self):
        return '{} ranking'.format(self.protocol.getRunName())

    def _candidates(self):
        candidatesFile = self.protocol.getCandidatesFile()
        if not os.path.isfile(candidatesFile):
            raise RuntimeError('The protocol has not ranked the candidates yet.')
        candidates = readCandidates(candidatesFile)
        if not candidates:
            raise RuntimeError('No protein reached the minimum GO score.')
        return candidates

    def _showTable(self, paramName=None):
        try:
            rows = candidateTableRows(self._candidates())
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        TableView(headerList=['Rank', 'Protein', 'Name', 'Description', 'GO', 'ko', 'map', 'Total',
                              'Priority', 'Categories'],
                  dataList=rows, title=self._title(), mesg='Best candidates first.',
                  height=min(max(len(rows), 3), 25), width=1400)
        return []

    def _showPriorities(self, paramName=None):
        try:
            candidates = self._candidates()
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(), figsize=(6, 5))
        ax = plotter.createSubPlot('Candidates per priority', 'Priority', 'Proteins')
        plotPriorityCounts(ax, candidates)
        plotter.tightLayout()
        return [plotter]

    def _showComposition(self, paramName=None):
        try:
            candidates = self._candidates()
        except RuntimeError as error:
            return [self.errorMessage(str(error), self._title())]
        top = max(1, self.topCandidates.get() or 30)
        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(),
                            figsize=(10, max(4, 0.3 * min(top, len(candidates)) + 1.5)))
        ax = plotter.createSubPlot('Score of the best {} candidates'.format(min(top, len(candidates))),
                                   'Score', '')
        plotScoreComposition(ax, candidates, top)
        plotter.tightLayout()
        return [plotter]
