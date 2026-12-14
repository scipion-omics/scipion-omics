# **************************************************************************
# *
# * Scipion-Omics: functional annotation of the eggNOG-mapper protocol.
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

import numpy as np

from pwem.viewers import EmPlotter, TableView
from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer

from pwomics.protocols import ProtEggNOGMapper
from pwomics.utils.utilsProteome import iterEggnogAnnotations, readStats, splitEggnogTerms

COG_CATEGORIES = {
    'A': 'RNA processing and modification', 'B': 'Chromatin structure and dynamics',
    'C': 'Energy production and conversion', 'D': 'Cell cycle control, cell division',
    'E': 'Amino acid transport and metabolism', 'F': 'Nucleotide transport and metabolism',
    'G': 'Carbohydrate transport and metabolism', 'H': 'Coenzyme transport and metabolism',
    'I': 'Lipid transport and metabolism', 'J': 'Translation, ribosomal structure',
    'K': 'Transcription', 'L': 'Replication, recombination and repair',
    'M': 'Cell wall/membrane/envelope biogenesis', 'N': 'Cell motility',
    'O': 'Post-translational modification, chaperones', 'P': 'Inorganic ion transport',
    'Q': 'Secondary metabolites', 'S': 'Function unknown', 'T': 'Signal transduction',
    'U': 'Intracellular trafficking, secretion', 'V': 'Defense mechanisms',
    'W': 'Extracellular structures', 'X': 'Mobilome', 'Y': 'Nuclear structure',
    'Z': 'Cytoskeleton',
}


def annotationRows(annotationsFile):
    """One row per annotated protein: id, name, description, COG, GO count, KO, pathways."""
    rows = []
    for row in iterEggnogAnnotations(annotationsFile):
        pathways = [term for term in splitEggnogTerms(row.get('KEGG_Pathway')) if term.startswith('map')]
        rows.append((row['query'], row.get('Preferred_name', ''), row.get('Description', ''),
                     row.get('COG_category', ''), len(splitEggnogTerms(row.get('GOs'))),
                     ','.join(splitEggnogTerms(row.get('KEGG_ko'))), ','.join(pathways)))
    return rows


def plotCogCategories(ax, cogCounts):
    """Proteins per COG functional category, most frequent first."""
    items = sorted(cogCounts.items(), key=lambda item: (-item[1], item[0]))
    labels = ['{} - {}'.format(letter, COG_CATEGORIES.get(letter, '?')) for letter, _ in items]
    positions = np.arange(len(items))
    bars = ax.barh(positions, [count for _, count in items])
    ax.set_yticks(positions)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    return bars


class EggNOGViewer(ProtocolViewer):
    """Functional annotation found by eggNOG-mapper."""

    _label = 'eggNOG annotation viewer'
    _targets = [ProtEggNOGMapper]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Annotation')
        form.addParam('showTable', LabelParam, label='Annotation per protein')
        form.addParam('showCog', LabelParam, label='Proteins per COG category')

    def _getVisualizeDict(self):
        return {'showTable': self._showTable, 'showCog': self._showCog}

    def _title(self):
        return '{} annotation'.format(self.protocol.getRunName())

    def _showTable(self, paramName=None):
        annotationsFile = self.protocol.getAnnotationsFile()
        if not os.path.isfile(annotationsFile):
            return [self.errorMessage('The protocol has not annotated the proteins yet.', self._title())]
        rows = annotationRows(annotationsFile)
        TableView(headerList=['Protein', 'Name', 'Description', 'COG', 'GO terms', 'KEGG ko',
                              'KEGG pathways'],
                  dataList=rows, title=self._title(),
                  mesg='Proteins without an eggNOG orthologue are not listed.',
                  height=min(max(len(rows), 3), 25), width=1300)
        return []

    def _showCog(self, paramName=None):
        try:
            cogCounts = readStats(self.protocol._statsPath())['cogCategories']
        except (OSError, ValueError, KeyError):
            return [self.errorMessage('The protocol has not annotated the proteins yet.', self._title())]
        if not cogCounts:
            return [self.errorMessage('No protein has a COG category.', self._title())]
        plotter = EmPlotter(x=1, y=1, windowTitle=self._title(),
                            figsize=(10, max(4, 0.35 * len(cogCounts) + 1.5)))
        ax = plotter.createSubPlot('COG functional categories', 'Proteins', '')
        plotCogCategories(ax, cogCounts)
        plotter.tightLayout()
        return [plotter]
