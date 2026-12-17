# **************************************************************************
# *
# * Authors:     Laura Perez Liens
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
"""
Objects for genomics, transcriptomics and NGS data.
"""

import os
import re

import pyworkflow.object as pwobj
import pwem.objects.data as data


class FastqFile(data.EMFile):
  """Object representing a FASTQ dataset."""

  def __init__(self, filename=None, **kwargs):
    kwargs.setdefault('format', 'FASTQ')
    kwargs.setdefault('hasQuality', True)
    kwargs.setdefault('isCompressed', False)

    super().__init__(filename=filename, **kwargs)

    self._format = pwobj.String(kwargs.get('format', 'FASTQ'))
    self._hasQuality = pwobj.Boolean(kwargs.get('hasQuality', True))
    self._isCompressed = pwobj.Boolean(kwargs.get('isCompressed', False))

    self._filename2 = pwobj.String(kwargs.get('filename2', None))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._isPaired = pwobj.Boolean(kwargs.get('isPaired', False))

    self._readLength = pwobj.Integer(kwargs.get('readLength', 0))
    self._numReads = pwobj.Integer(kwargs.get('numReads', 0))

    self._fastqcHtml = pwobj.String(kwargs.get('fastqcHtml', None))
    self._fastqcHtmlR1 = pwobj.String(kwargs.get('fastqcHtmlR1', None))
    self._fastqcHtmlR2 = pwobj.String(kwargs.get('fastqcHtmlR2', None))

    self._fastpHtml = pwobj.String(kwargs.get('fastpHtml', None))
    self._fastpJson = pwobj.String(kwargs.get('fastpJson', None))

  # -------------------------------------------------------
  # Format / quality / compression
  # -------------------------------------------------------

  def getFormat(self):
    return self._format.get()

  def setFormat(self, value):
    self._format.set(value)

  def hasQuality(self):
    return self._hasQuality.get()

  def setHasQuality(self, value):
    self._hasQuality.set(value)

  def isCompressed(self):
    return self._isCompressed.get()

  def setIsCompressed(self, value):
    self._isCompressed.set(value)

  # -------------------------------------------------------
  # Input files
  # -------------------------------------------------------

  def getFileName2(self):
    return self._filename2.get()

  def setFileName2(self, value):
    self._filename2.set(value)

  def hasFileName2(self):
    return bool(self.getFileName2())

  # -------------------------------------------------------
  # Sample information
  # -------------------------------------------------------

  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def isPaired(self):
    return self._isPaired.get()

  def setIsPaired(self, value):
    self._isPaired.set(value)

  # -------------------------------------------------------
  # FASTQ statistics
  # -------------------------------------------------------

  def getReadLength(self):
    return self._readLength.get()

  def setReadLength(self, value):
    self._readLength.set(value)

  def getNumReads(self):
    return self._numReads.get()

  def setNumReads(self, value):
    self._numReads.set(value)

  # -------------------------------------------------------
  # Capabilities
  # -------------------------------------------------------

  def supportsFastQC(self):
    return self.getFormat() == 'FASTQ' and self.hasQuality()

  # -------------------------------------------------------
  # Files
  # -------------------------------------------------------

  def getFiles(self):
    files = [self.getFileName()]

    if self.isPaired() and self.hasFileName2():
      files.append(self.getFileName2())

    files.extend(self.getHtmlFiles())
    files.append(self.getFastpJson())
    return list(dict.fromkeys(fn for fn in files if fn))

  # -------------------------------------------------------
  # FastQC
  # -------------------------------------------------------

  def getFastqcHtml(self):
    return self._fastqcHtml.get()

  def setFastqcHtml(self, value):
    self._fastqcHtml.set(value)

  def getFastqcHtmlR1(self):
    return self._fastqcHtmlR1.get()

  def setFastqcHtmlR1(self, value):
    self._fastqcHtmlR1.set(value)

  def getFastqcHtmlR2(self):
    return self._fastqcHtmlR2.get()

  def setFastqcHtmlR2(self, value):
    self._fastqcHtmlR2.set(value)

  def hasFastqcHtml(self):
    return bool(self.getFastqcHtml())

  def hasFastqcHtmlR1(self):
    return bool(self.getFastqcHtmlR1())

  def hasFastqcHtmlR2(self):
    return bool(self.getFastqcHtmlR2())

  def getFastqcFiles(self):
    return [fn for fn in [
      self.getFastqcHtml(),
      self.getFastqcHtmlR1(),
      self.getFastqcHtmlR2()
    ] if fn]

  # -------------------------------------------------------
  # fastp
  # -------------------------------------------------------

  def getFastpHtml(self):
    return self._fastpHtml.get()

  def setFastpHtml(self, value):
    self._fastpHtml.set(value)

  def hasFastpHtml(self):
    return bool(self.getFastpHtml())

  def getFastpJson(self):
    return self._fastpJson.get()

  def setFastpJson(self, value):
    self._fastpJson.set(value)

  def hasFastpJson(self):
    return bool(self.getFastpJson())

  # -------------------------------------------------------
  # HTML reports
  # -------------------------------------------------------

  def getHtmlFiles(self):
    htmlFiles = []

    if self.hasFastpHtml():
      htmlFiles.append(self.getFastpHtml())

    htmlFiles.extend(self.getFastqcFiles())

    return list(dict.fromkeys(htmlFiles))

  # -------------------------------------------------------
  # Representation
  # -------------------------------------------------------

  def __str__(self):
    sample = self.getSampleName() or 'unnamed'

    return '{} ({}, paired={}, compressed={}, reads={}, readLength={})'.format(
      self.getClassName(),
      sample,
      self.isPaired(),
      self.isCompressed(),
      self.getNumReads(),
      self.getReadLength()
    )

  def getObjLabel(self):
    sample = self.getSampleName()

    if sample:
      return sample

    fn = self.getFileName()
    return os.path.basename(fn) if fn else 'fastq'


class AlignmentFile(data.EMFile):
  """Object representing a SAM/BAM/CRAM alignment file."""

  def __init__(self, filename=None, **kwargs):
    super().__init__(filename=filename, **kwargs)

    self._format = pwobj.String(kwargs.get('format', 'BAM'))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._aligner = pwobj.String(kwargs.get('aligner', None))

    self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
    self._referenceGtf = pwobj.String(kwargs.get('referenceGtf', None))
    self._referenceName = pwobj.String(kwargs.get('referenceName', None))
    self._referenceSource = pwobj.String(kwargs.get('referenceSource', None))
    self._referenceScientificName = pwobj.String(kwargs.get('referenceScientificName', None))
    self._referenceAssembly = pwobj.String(kwargs.get('referenceAssembly', None))

    self._isSorted = pwobj.Boolean(kwargs.get('isSorted', False))
    self._isIndexed = pwobj.Boolean(kwargs.get('isIndexed', False))

    self._totalReads = pwobj.Integer(kwargs.get('totalReads', 0))
    self._mappedReads = pwobj.Integer(kwargs.get('mappedReads', 0))
    self._uniquelyMappedReads = pwobj.Integer(kwargs.get('uniquelyMappedReads', 0))
    self._multiMappedReads = pwobj.Integer(kwargs.get('multiMappedReads', 0))
    self._unmappedReads = pwobj.Integer(kwargs.get('unmappedReads', 0))

    self._mappingRate = pwobj.Float(kwargs.get('mappingRate', 0.0))
    self._uniqueMappingRate = pwobj.Float(kwargs.get('uniqueMappingRate', 0.0))
    self._multiMappingRate = pwobj.Float(kwargs.get('multiMappingRate', 0.0))
    self._unmappedRate = pwobj.Float(kwargs.get('unmappedRate', 0.0))

    self._indexFile = pwobj.String(kwargs.get('indexFile', None))
    self._logFile = pwobj.String(kwargs.get('logFile', None))
    self._command = pwobj.String(kwargs.get('command', None))

  # Format
  def getFormat(self):
    return self._format.get()

  def setFormat(self, value):
    self._format.set(value)

  def hasFormat(self):
    return bool(self.getFormat())

  # Sample
  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def hasSampleName(self):
    return bool(self.getSampleName())

  # Aligner
  def getAligner(self):
    return self._aligner.get()

  def setAligner(self, value):
    self._aligner.set(value)

  def hasAligner(self):
    return bool(self.getAligner())

  # Reference
  def getReferenceFasta(self):
    return self._referenceFasta.get()

  def setReferenceFasta(self, value):
    self._referenceFasta.set(value)

  def hasReferenceFasta(self):
    return bool(self.getReferenceFasta())

  def getReferenceGtf(self):
    return self._referenceGtf.get()

  def setReferenceGtf(self, value):
    self._referenceGtf.set(value)

  def hasReferenceGtf(self):
    return bool(self.getReferenceGtf())

  def getReferenceName(self):
    return self._referenceName.get()

  def setReferenceName(self, value):
    self._referenceName.set(value)

  def hasReferenceName(self):
    return bool(self.getReferenceName())

  def getReferenceSource(self):
    return self._referenceSource.get()

  def setReferenceSource(self, value):
    self._referenceSource.set(value)

  def hasReferenceSource(self):
    return bool(self.getReferenceSource())

  def getReferenceScientificName(self):
    return self._referenceScientificName.get()

  def setReferenceScientificName(self, value):
    self._referenceScientificName.set(value)

  def getReferenceAssembly(self):
    return self._referenceAssembly.get()

  def setReferenceAssembly(self, value):
    self._referenceAssembly.set(value)

  # Status
  def isSorted(self):
    return self._isSorted.get()

  def setIsSorted(self, value):
    self._isSorted.set(value)

  def isIndexed(self):
    return self._isIndexed.get()

  def setIsIndexed(self, value):
    self._isIndexed.set(value)

  # Statistics
  def getTotalReads(self):
    return self._totalReads.get()

  def setTotalReads(self, value):
    self._totalReads.set(value)

  def hasTotalReads(self):
    return (self.getTotalReads() or 0) > 0

  def getMappedReads(self):
    return self._mappedReads.get()

  def setMappedReads(self, value):
    self._mappedReads.set(value)

  def hasMappedReads(self):
    return (self.getMappedReads() or 0) > 0

  def getUniquelyMappedReads(self):
    return self._uniquelyMappedReads.get()

  def setUniquelyMappedReads(self, value):
    self._uniquelyMappedReads.set(value)

  def hasUniquelyMappedReads(self):
    return (self.getUniquelyMappedReads() or 0) > 0

  def getMultiMappedReads(self):
    return self._multiMappedReads.get()

  def setMultiMappedReads(self, value):
    self._multiMappedReads.set(value)

  def hasMultiMappedReads(self):
    return (self.getMultiMappedReads() or 0) > 0

  def getUnmappedReads(self):
    return self._unmappedReads.get()

  def setUnmappedReads(self, value):
    self._unmappedReads.set(value)

  def hasUnmappedReads(self):
    return (self.getUnmappedReads() or 0) > 0

  def getMappingRate(self):
    return self._mappingRate.get()

  def setMappingRate(self, value):
    self._mappingRate.set(value)

  def hasMappingRate(self):
    return (self.getMappingRate() or 0) > 0

  def getUniqueMappingRate(self):
    return self._uniqueMappingRate.get()

  def setUniqueMappingRate(self, value):
    self._uniqueMappingRate.set(value)

  def hasUniqueMappingRate(self):
    return (self.getUniqueMappingRate() or 0) > 0

  def getMultiMappingRate(self):
    return self._multiMappingRate.get()

  def setMultiMappingRate(self, value):
    self._multiMappingRate.set(value)

  def hasMultiMappingRate(self):
    return (self.getMultiMappingRate() or 0) > 0

  def getUnmappedRate(self):
    return self._unmappedRate.get()

  def setUnmappedRate(self, value):
    self._unmappedRate.set(value)

  def hasUnmappedRate(self):
    return (self.getUnmappedRate() or 0) > 0

  # Files
  def getIndexFile(self):
    return self._indexFile.get()

  def setIndexFile(self, value):
    self._indexFile.set(value)

  def hasIndexFile(self):
    return bool(self.getIndexFile())

  def getLogFile(self):
    return self._logFile.get()

  def setLogFile(self, value):
    self._logFile.set(value)

  def hasLogFile(self):
    return bool(self.getLogFile())

  def getIndexName(self):
    return os.path.basename(self.getIndexFile()) if self.hasIndexFile() else None

  def getLogName(self):
    return os.path.basename(self.getLogFile()) if self.hasLogFile() else None

  # Command
  def getCommand(self):
    return self._command.get()

  def setCommand(self, value):
    self._command.set(value)

  def hasCommand(self):
    return bool(self.getCommand())

  def isComplete(self):
    filename = self.getFileName()
    if not filename or not os.path.isfile(filename) or os.path.getsize(filename) == 0:
      return False
    if (self.getFormat() or '').upper() in ('BAM', 'CRAM'):
      index = self.getIndexFile()
      return bool(index and os.path.isfile(index) and os.path.getsize(index) > 0)
    return True

  def getStatistics(self):
    return {
      'totalReads': self.getTotalReads(),
      'mappedReads': self.getMappedReads(),
      'uniquelyMappedReads': self.getUniquelyMappedReads(),
      'multiMappedReads': self.getMultiMappedReads(),
      'unmappedReads': self.getUnmappedReads(),
      'mappingRate': self.getMappingRate(),
      'uniqueMappingRate': self.getUniqueMappingRate(),
      'multiMappingRate': self.getMultiMappingRate(),
      'unmappedRate': self.getUnmappedRate()
    }

  def getFiles(self):
    files = []

    if self.getFileName():
      files.append(self.getFileName())

    if self.hasIndexFile():
      files.append(self.getIndexFile())

    if self.hasLogFile():
      files.append(self.getLogFile())

    files.extend([self.getReferenceFasta(), self.getReferenceGtf()])
    return list(dict.fromkeys(path for path in files if path))

  def getSummary(self):
    return {
      'Total reads': self.getTotalReads(),
      'Mapped reads': self.getMappedReads(),
      'Mapping rate (%)': self.getMappingRate(),
      'Uniquely mapped reads': self.getUniquelyMappedReads(),
      'Unique mapping rate (%)': self.getUniqueMappingRate(),
      'Multi-mapped reads': self.getMultiMappedReads(),
      'Multi-mapping rate (%)': self.getMultiMappingRate(),
      'Unmapped reads': self.getUnmappedReads(),
      'Unmapped rate (%)': self.getUnmappedRate()
    }

  def __str__(self):
    sample = self.getSampleName() or 'unnamed'
    mappingRate = self.getMappingRate()
    details = [sample, self.getFormat()]
    if mappingRate is not None:
      details.append('{:.2f}% mapped'.format(mappingRate))
    return '{} ({})'.format(self.getClassName(), ', '.join(str(d) for d in details if d))

  def getObjLabel(self):
    if self.hasSampleName():
      return self.getSampleName()
    fn = self.getFileName()
    if fn:
      return os.path.basename(fn)
    return '{} alignment'.format(self.getFormat().lower())


class Genome(data.EMObject):
  """Object representing a reference genome."""

  def __init__(self, **kwargs):
    super().__init__(**kwargs)

    self._scientificName = pwobj.String(kwargs.get('scientificName', None))
    self._assembly = pwobj.String(kwargs.get('assembly', None))
    self._source = pwobj.String(kwargs.get('source', None))
    self._release = pwobj.String(kwargs.get('release', None))
    self._ensemblSpecies = pwobj.String(kwargs.get('ensemblSpecies', None))
    self._collection = pwobj.String(kwargs.get('collection', None))
    self._assemblyAccession = pwobj.String(kwargs.get('assemblyAccession', None))
    self._annotationRelease = pwobj.String(kwargs.get('annotationRelease', None))
    self._taxonomyId = pwobj.String(kwargs.get('taxonomyId', None))
    self._fastaUrl = pwobj.String(kwargs.get('fastaUrl', None))
    self._gtfUrl = pwobj.String(kwargs.get('gtfUrl', None))
    self._fastaChecksum = pwobj.String(kwargs.get('fastaChecksum', None))
    self._gtfChecksum = pwobj.String(kwargs.get('gtfChecksum', None))
    self._downloadDate = pwobj.String(kwargs.get('downloadDate', None))
    self._sequenceCount = pwobj.Integer(kwargs.get('sequenceCount', None))
    self._genomeLength = pwobj.Integer(kwargs.get('genomeLength', None))
    self._annotationStatus = pwobj.String(kwargs.get('annotationStatus', None))
    self._validationStatus = pwobj.String(kwargs.get('validationStatus', None))

    self._fastaFile = pwobj.String(kwargs.get('fastaFile', None))
    self._gtfFile = pwobj.String(kwargs.get('gtfFile', None))


  # -------------------------------------------------------
  # Genome information
  # -------------------------------------------------------

  def getScientificName(self):
    return self._scientificName.get()

  def setScientificName(self, value):
    self._scientificName.set(value)

  def hasScientificName(self):
    return bool(self.getScientificName())

  def getAssembly(self):
    return self._assembly.get()

  def setAssembly(self, value):
    self._assembly.set(value)

  def hasAssembly(self):
    return bool(self.getAssembly())

  def getSource(self):
    return self._source.get()

  def setSource(self, value):
    self._source.set(value)

  def hasSource(self):
    return bool(self.getSource())

  def getRelease(self):
    return self._release.get()

  def setRelease(self, value):
    self._release.set(value)

  def hasRelease(self):
    return bool(self.getRelease())

  def getEnsemblSpecies(self):
    return self._ensemblSpecies.get()

  def setEnsemblSpecies(self, value):
    self._ensemblSpecies.set(value)

  def hasEnsemblSpecies(self):
    return bool(self.getEnsemblSpecies())

  def getCollection(self): return self._collection.get()
  def setCollection(self, value): self._collection.set(value)
  def getAssemblyAccession(self): return self._assemblyAccession.get()
  def setAssemblyAccession(self, value): self._assemblyAccession.set(value)
  def getAnnotationRelease(self): return self._annotationRelease.get()
  def setAnnotationRelease(self, value): self._annotationRelease.set(value)
  def getTaxonomyId(self): return self._taxonomyId.get()
  def setTaxonomyId(self, value): self._taxonomyId.set(value)
  def getFastaUrl(self): return self._fastaUrl.get()
  def setFastaUrl(self, value): self._fastaUrl.set(value)
  def getGtfUrl(self): return self._gtfUrl.get()
  def setGtfUrl(self, value): self._gtfUrl.set(value)
  def getFastaChecksum(self): return self._fastaChecksum.get()
  def setFastaChecksum(self, value): self._fastaChecksum.set(value)
  def getGtfChecksum(self): return self._gtfChecksum.get()
  def setGtfChecksum(self, value): self._gtfChecksum.set(value)
  def getDownloadDate(self): return self._downloadDate.get()
  def setDownloadDate(self, value): self._downloadDate.set(value)
  def getSequenceCount(self): return self._sequenceCount.get()
  def setSequenceCount(self, value): self._sequenceCount.set(value)
  def getGenomeLength(self): return self._genomeLength.get()
  def setGenomeLength(self, value): self._genomeLength.set(value)
  def getAnnotationStatus(self): return self._annotationStatus.get()
  def setAnnotationStatus(self, value): self._annotationStatus.set(value)
  def getValidationStatus(self): return self._validationStatus.get()
  def setValidationStatus(self, value): self._validationStatus.set(value)

  # -------------------------------------------------------
  # Reference files
  # -------------------------------------------------------

  def getFastaFile(self):
    return self._fastaFile.get()

  def setFastaFile(self, value):
    self._fastaFile.set(value)

  def hasFastaFile(self):
    return bool(self.getFastaFile())

  def getFastaName(self):
    if self.hasFastaFile():
      return os.path.basename(self.getFastaFile())
    return None

  def getGtfFile(self):
    return self._gtfFile.get()

  def setGtfFile(self, value):
    self._gtfFile.set(value)

  def hasGtfFile(self):
    return bool(self.getGtfFile())

  def getGtfName(self):
    if self.hasGtfFile():
      return os.path.basename(self.getGtfFile())
    return None

  def getFiles(self):
    """Return the reference files associated with this genome."""
    return list(dict.fromkeys(path for path in (self.getFastaFile(), self.getGtfFile()) if path))

  # -------------------------------------------------------
  # Representation
  # -------------------------------------------------------

  def __str__(self):
    species = self.getScientificName() or "Unknown"
    assembly = self.getAssembly() or "Unknown"
    release = self.getRelease() or "Unknown"

    return "{} ({}, Ensembl {})".format(
      species,
      assembly,
      release
    )

  def getObjLabel(self):
    label = self.getScientificName() or "Genome"

    if self.hasAssembly():
      label += " ({})".format(self.getAssembly())

    return label


class SetOfGenomes(data.EMSet):
  """Set of genomes."""

  ITEM_TYPE = Genome
  FILE_TEMPLATE_NAME = "setOfGenomes%s.sqlite"

  def getGenomeById(self, genomeId):
    """Return the genome stored at the given position (1-based)."""
    for i, genome in enumerate(self, start=1):
      if i == genomeId:
        return genome
    return None

  def getGenomeLabels(self):
    """Return one label per genome."""
    labels = []

    for i, genome in enumerate(self, start=1):
      labels.append(
        "{} - {} ({})".format(
          i,
          genome.getScientificName() or "Unknown",
          genome.getAssembly() or "Unknown"
        )
      )

    return labels

class RNASeqExpression(data.EMFile):
  """Native Cufflinks/Cuffdiff expression tables and their analysis metadata.

  The primary file is isoforms.fpkm_tracking. Related paths keep the
  native output schema; condition labels are separate from sample names.
  """

  def __init__(self, filename=None, **kwargs):
    super().__init__(filename=filename, **kwargs)
    self._program = pwobj.String(kwargs.get('program', None))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._comparisonSample = pwobj.String(kwargs.get('comparisonSample', None))
    self._sampleLabel = pwobj.String(kwargs.get('sampleLabel', None))
    self._comparisonLabel = pwobj.String(kwargs.get('comparisonLabel', None))
    self._referenceGtf = pwobj.String(kwargs.get('referenceGtf', None))
    self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
    self._scientificName = pwobj.String(kwargs.get('scientificName', None))
    self._assembly = pwobj.String(kwargs.get('assembly', None))
    self._genesFile = pwobj.String(kwargs.get('genesFile', None))
    self._transcriptsFile = pwobj.String(kwargs.get('transcriptsFile', None))
    self._isoformDiffFile = pwobj.String(kwargs.get('isoformDiffFile', None))
    self._geneDiffFile = pwobj.String(kwargs.get('geneDiffFile', None))
    self._command = pwobj.String(kwargs.get('command', None))

  def getProgram(self):
    return self._program.get()

  def setProgram(self, value):
    self._program.set(value)

  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def getComparisonSample(self):
    return self._comparisonSample.get()

  def setComparisonSample(self, value):
    self._comparisonSample.set(value)

  def getSampleLabel(self):
    return self._sampleLabel.get()

  def setSampleLabel(self, value):
    self._sampleLabel.set(value)

  def getComparisonLabel(self):
    return self._comparisonLabel.get()

  def setComparisonLabel(self, value):
    self._comparisonLabel.set(value)

  def getSampleFpkmColumn(self):
    return '{}_FPKM'.format(self.getSampleLabel()) if self.getProgram() == 'cuffdiff' and self.getSampleLabel() else 'FPKM'

  def getComparisonFpkmColumn(self):
    return '{}_FPKM'.format(self.getComparisonLabel()) if self.getProgram() == 'cuffdiff' and self.getComparisonLabel() else None

  def getReferenceGtf(self):
    return self._referenceGtf.get()

  def setReferenceGtf(self, value):
    self._referenceGtf.set(value)

  def getReferenceFasta(self):
    return self._referenceFasta.get()

  def setReferenceFasta(self, value):
    self._referenceFasta.set(value)

  def getScientificName(self):
    return self._scientificName.get()

  def setScientificName(self, value):
    self._scientificName.set(value)

  def getAssembly(self):
    return self._assembly.get()

  def setAssembly(self, value):
    self._assembly.set(value)

  def getGenesFile(self):
    return self._genesFile.get()

  def setGenesFile(self, value):
    self._genesFile.set(value)

  def getTranscriptsFile(self):
    return self._transcriptsFile.get()

  def setTranscriptsFile(self, value):
    self._transcriptsFile.set(value)

  def getIsoformDiffFile(self):
    return self._isoformDiffFile.get()

  def setIsoformDiffFile(self, value):
    self._isoformDiffFile.set(value)

  def getGeneDiffFile(self):
    return self._geneDiffFile.get()

  def setGeneDiffFile(self, value):
    self._geneDiffFile.set(value)

  def getCommand(self):
    return self._command.get()

  def setCommand(self, value):
    self._command.set(value)

  def getOutputDirectory(self):
    return os.path.dirname(self.getFileName()) if self.getFileName() else None

  def getFiles(self):
    files = [self.getFileName(), self.getGenesFile(), self.getTranscriptsFile(),
             self.getIsoformDiffFile(), self.getGeneDiffFile(),
             self.getReferenceGtf(), self.getReferenceFasta()]
    return list(dict.fromkeys(path for path in files if path))

  def getObjLabel(self):
    label = self.getSampleLabel() or self.getSampleName() or 'Expression'
    if self.getComparisonLabel():
      label += ' vs ' + self.getComparisonLabel()
    return label

class VariantAnnotation(data.EMFile):
    """Native tabular VEP output with reference and command metadata."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._cacheVersion = pwobj.Integer(kwargs.get('cacheVersion'))
        self._command = pwobj.String(kwargs.get('command'))
        self._sourceVcf = pwobj.String(kwargs.get('sourceVcf'))
        self._referenceFasta = pwobj.String(kwargs.get('referenceFasta'))
        self._statistics = pwobj.String(kwargs.get('statistics'))
        self._selection = pwobj.String(kwargs.get('selection'))
        self._referenceValidation = pwobj.String(kwargs.get('referenceValidation'))

    def getScientificName(self):
        return self._scientificName.get()

    def getAssembly(self):
        return self._assembly.get()

    def getCacheVersion(self):
        return self._cacheVersion.get()

    def getCommand(self):
        return self._command.get()

    def getSourceVcf(self): return self._sourceVcf.get()
    def getReferenceFasta(self): return self._referenceFasta.get()
    def getStatistics(self): return self._statistics.get()
    def setStatistics(self, value): self._statistics.set(value)
    def getSelection(self): return self._selection.get()
    def setSelection(self, value): self._selection.set(value)
    def getReferenceValidation(self): return self._referenceValidation.get()


class VEPCache(data.EMObject):
    """Installed Ensembl VEP cache usable offline with ``vep --cache``.

    cacheRoot is the ``--dir_cache`` folder. The annotation data of this
    object live in cacheRoot/<species>[_refseq|_merged]/<release>_<assembly>,
    which must contain VEP's info.txt. cacheType is ensembl, refseq or
    merged; the latter two are passed to VEP as ``--refseq``/``--merged``.
    source records whether it was downloaded or imported, and from where.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._cacheRoot = pwobj.String(kwargs.get('cacheRoot'))
        self._species = pwobj.String(kwargs.get('species'))
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._cacheVersion = pwobj.Integer(kwargs.get('cacheVersion'))
        self._cacheType = pwobj.String(kwargs.get('cacheType', 'ensembl'))
        self._source = pwobj.String(kwargs.get('source'))
        self._url = pwobj.String(kwargs.get('url'))
        self._checksum = pwobj.String(kwargs.get('checksum'))
        self._regions = pwobj.Integer(kwargs.get('regions'))
        self._files = pwobj.Integer(kwargs.get('files'))
        self._cacheInfo = pwobj.String(kwargs.get('cacheInfo'))

    def getCacheRoot(self): return self._cacheRoot.get()
    def setCacheRoot(self, value): self._cacheRoot.set(value)
    def getSpecies(self): return self._species.get()
    def getScientificName(self): return self._scientificName.get()
    def getAssembly(self): return self._assembly.get()
    def getCacheVersion(self): return self._cacheVersion.get()
    def getCacheType(self): return self._cacheType.get() or 'ensembl'
    def getSource(self): return self._source.get()
    def getUrl(self): return self._url.get()
    def getChecksum(self): return self._checksum.get()
    def getRegions(self): return self._regions.get()
    def getFileCount(self): return self._files.get()
    def getCacheInfo(self): return self._cacheInfo.get()

    def getSpeciesDirName(self):
        cacheType = self.getCacheType()
        return self.getSpecies() if cacheType == 'ensembl' else '{}_{}'.format(self.getSpecies(), cacheType)

    def getCacheDirectory(self):
        if not self.getCacheRoot() or not self.getSpecies():
            return None
        return os.path.join(self.getCacheRoot(), self.getSpeciesDirName(),
                            '{}_{}'.format(self.getCacheVersion(), self.getAssembly()))

    def getInfoFile(self):
        directory = self.getCacheDirectory()
        return os.path.join(directory, 'info.txt') if directory else None

    def getVepArguments(self):
        """Arguments selecting this cache in an offline VEP command."""
        arguments = ['--dir_cache', os.path.abspath(self.getCacheRoot()), '--cache_version', self.getCacheVersion(),
                     '--species', self.getSpecies(), '--assembly', self.getAssembly()]
        if self.getCacheType() in ('refseq', 'merged'):
            arguments.append('--' + self.getCacheType())
        return arguments

    def getFiles(self):
        directory = self.getCacheDirectory()
        return [directory] if directory else []

    def __str__(self):
        return 'VEPCache ({}, {}, release {}, {})'.format(self.getSpecies(), self.getAssembly(),
                                                          self.getCacheVersion(), self.getCacheType())


class MutationReport(data.EMFile):
    """Candidate CSV, mutation/transcript TSV and WT/MUT peptide FASTA.

    The primary CSV retains seq,symbol,FPKM and unique mutant sequences,
    while the detailed TSV keeps all accepted transcript effects.

    Each row represents one annotated transcript effect; variants are not
    collapsed across proteins and separate variants are not phased together.
    Rejected effects are recorded separately with the reason.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._peptidesFile = pwobj.String(kwargs.get('peptidesFile'))
        self._mutationsFile = pwobj.String(kwargs.get('mutationsFile'))
        self._peptideLength = pwobj.Integer(kwargs.get('peptideLength', 25))
        self._rejectedFile = pwobj.String(kwargs.get('rejectedFile'))
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._flankSize = pwobj.Integer(kwargs.get('flankSize'))
        self._proteinFasta = pwobj.String(kwargs.get('proteinFasta'))
        self._expressionColumn = pwobj.String(kwargs.get('expressionColumn'))
        self._minimumFPKM = pwobj.Float(kwargs.get('minimumFPKM', 0))
        self._expressionLevel = pwobj.String(kwargs.get('expressionLevel'))

    def getMutationsFile(self):
        return self._mutationsFile.get()

    def getPeptideLength(self):
        return self._peptideLength.get()

    def getPeptidesFile(self):
        return self._peptidesFile.get()

    def getRejectedFile(self):
        return self._rejectedFile.get()

    def getScientificName(self):
        return self._scientificName.get()

    def getAssembly(self):
        return self._assembly.get()

    def getFlankSize(self):
        return self._flankSize.get()

    def getProteinFasta(self):
        return self._proteinFasta.get()

    def getExpressionColumn(self):
        return self._expressionColumn.get()

    def getMinimumFPKM(self):
        return self._minimumFPKM.get()

    def getExpressionLevel(self):
        """Whether FPKM is an isoform value or the sum over a gene's rows."""
        return self._expressionLevel.get()

    def getFiles(self):
        return [path for path in (self.getFileName(), self.getPeptidesFile(),
                                 self.getRejectedFile(), self.getProteinFasta(), self.getMutationsFile()) if path]


class VCFFile(data.EMFile):
    """Object representing a Variant Call Format (VCF) file."""

    def __init__(self, filename=None, **kwargs):
      super().__init__(filename=filename, **kwargs)

      self._scientificName = pwobj.String(
        kwargs.get('scientificName', None)
      )
      self._assembly = pwobj.String(
        kwargs.get('assembly', None)
      )
      self._source = pwobj.String(
        kwargs.get('source', None)
      )
      self._database = pwobj.String(
        kwargs.get('database', None)
      )
      self._release = pwobj.String(
        kwargs.get('release', None)
      )
      self._variantType = pwobj.String(
        kwargs.get('variantType', None)
      )
      self._indexFile = pwobj.String(
        kwargs.get('indexFile', None)
      )
      self._isCompressed = pwobj.Boolean(
        kwargs.get('isCompressed', False)
      )
      self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
      self._tumorSample = pwobj.String(kwargs.get('tumorSample', None))
      self._normalSample = pwobj.String(kwargs.get('normalSample', None))
      self._filteringApplied = pwobj.Boolean(kwargs.get('filteringApplied', False))
      self._resourceType = pwobj.String(kwargs.get('resourceType', None))
      self._indexOrigin = pwobj.String(kwargs.get('indexOrigin', None))
      self._validationStatus = pwobj.String(kwargs.get('validationStatus', None))
      self._vcfVersion = pwobj.String(kwargs.get('vcfVersion', None))
      self._sampleNames = pwobj.String(kwargs.get('sampleNames', None))

    def getResourceType(self): return self._resourceType.get()
    def setResourceType(self, value): self._resourceType.set(value)
    def getIndexOrigin(self): return self._indexOrigin.get()
    def setIndexOrigin(self, value): self._indexOrigin.set(value)
    def getValidationStatus(self): return self._validationStatus.get()
    def setValidationStatus(self, value): self._validationStatus.set(value)
    def getVcfVersion(self): return self._vcfVersion.get()
    def setVcfVersion(self, value): self._vcfVersion.set(value)
    def getSampleNames(self): return self._sampleNames.get()
    def setSampleNames(self, value): self._sampleNames.set(value)

    # -------------------------------------------------------
    # Species
    # -------------------------------------------------------

    def getScientificName(self):
      return self._scientificName.get()

    def setScientificName(self, value):
      self._scientificName.set(value)

    def hasScientificName(self):
      return bool(self.getScientificName())

    # -------------------------------------------------------
    # Assembly
    # -------------------------------------------------------

    def getAssembly(self):
      return self._assembly.get()

    def setAssembly(self, value):
      self._assembly.set(value)

    def hasAssembly(self):
      return bool(self.getAssembly())

    # -------------------------------------------------------
    # Source
    # -------------------------------------------------------

    def getSource(self):
      return self._source.get()

    def setSource(self, value):
      self._source.set(value)

    def hasSource(self):
      return bool(self.getSource())

    # -------------------------------------------------------
    # Database
    # -------------------------------------------------------

    def getDatabase(self):
      return self._database.get()

    def setDatabase(self, value):
      self._database.set(value)

    def hasDatabase(self):
      return bool(self.getDatabase())

    # -------------------------------------------------------
    # Release
    # -------------------------------------------------------

    def getRelease(self):
      return self._release.get()

    def setRelease(self, value):
      self._release.set(value)

    def hasRelease(self):
      return bool(self.getRelease())

    # -------------------------------------------------------
    # Variant type
    # -------------------------------------------------------

    def getVariantType(self):
      return self._variantType.get()

    def setVariantType(self, value):
      self._variantType.set(value)

    def hasVariantType(self):
      return bool(self.getVariantType())

    # -------------------------------------------------------
    # Index
    # -------------------------------------------------------

    def getIndexFile(self):
      return self._indexFile.get()

    def setIndexFile(self, value):
      self._indexFile.set(value)

    def hasIndexFile(self):
      return bool(self.getIndexFile())

    # -------------------------------------------------------
    # Compression
    # -------------------------------------------------------

    def isCompressed(self):
      return self._isCompressed.get()

    def setIsCompressed(self, value):
      self._isCompressed.set(value)

    # -------------------------------------------------------
    # Calling metadata
    # -------------------------------------------------------

    def getReferenceFasta(self):
      return self._referenceFasta.get()

    def setReferenceFasta(self, value):
      self._referenceFasta.set(value)

    def getTumorSample(self):
      return self._tumorSample.get()

    def setTumorSample(self, value):
      self._tumorSample.set(value)

    def getNormalSample(self):
      return self._normalSample.get()

    def setNormalSample(self, value):
      self._normalSample.set(value)

    def getFilteringApplied(self):
      return self._filteringApplied.get()

    def setFilteringApplied(self, value):
      self._filteringApplied.set(value)

    # -------------------------------------------------------
    # Files
    # -------------------------------------------------------

    def getFiles(self):
      files = []

      if self.getFileName():
        files.append(self.getFileName())

      if self.hasIndexFile():
        files.append(self.getIndexFile())

      files.append(self.getReferenceFasta())
      return list(dict.fromkeys(path for path in files if path))

    # -------------------------------------------------------
    # Representation
    # -------------------------------------------------------

    def __str__(self):
      species = self.getScientificName() or 'Unknown'
      assembly = self.getAssembly() or 'Unknown'
      source = self.getSource() or 'Unknown'
      database = self.getDatabase() or 'Unknown'

      return '{} ({}, {}, {}, {})'.format(
        self.getClassName(),
        species,
        assembly,
        source,
        database
      )

    def getObjLabel(self):
      species = self.getScientificName()

      if species:
        if self.hasAssembly():
          return '{} ({})'.format(
            species,
            self.getAssembly()
          )

        return species

      filename = self.getFileName()

      if filename:
        return os.path.basename(filename)

      return 'VCF'

class SetOfVCFFiles(data.EMSet):
    """Set of VCF files."""

    ITEM_TYPE = VCFFile
    FILE_TEMPLATE_NAME = "setOfVCFFiles%s.sqlite"

    def getVCFById(self, vcfId):
      """Return the VCF stored at the given position (1-based)."""
      for i, vcfFile in enumerate(self, start=1):
        if i == vcfId:
          return vcfFile

      return None

    def getVCFLabels(self):
      """Return one label per VCF file."""
      labels = []

      for i, vcfFile in enumerate(self, start=1):
        labels.append(
          '{} - {} ({})'.format(
            i,
            vcfFile.getScientificName() or 'Unknown',
            vcfFile.getAssembly() or 'Unknown'
          )
        )

      return labels


class Proteome(data.EMObject):
  """Object representing the annotated proteome of a single organism.

  A proteome keeps the protein FASTA of one assembly together with its
  taxonomic and assembly metadata, so that per-organism information is
  preserved along a multi-step workflow. Protocols that filter proteins
  (plasmid removal, topology filtering, homology filtering...) create a
  new ``Proteome`` pointing at the filtered FASTA while keeping the
  identity of the organism it came from.
  """

  def __init__(self, **kwargs):
    super().__init__(**kwargs)

    self._scientificName = pwobj.String(kwargs.get('scientificName', None))
    self._accession = pwobj.String(kwargs.get('accession', None))
    self._assembly = pwobj.String(kwargs.get('assembly', None))
    self._source = pwobj.String(kwargs.get('source', None))

    self._proteinFile = pwobj.String(kwargs.get('proteinFile', None))
    self._gffFile = pwobj.String(kwargs.get('gffFile', None))

    self._proteinCount = pwobj.Integer(kwargs.get('proteinCount', None))
    self._filterStep = pwobj.String(kwargs.get('filterStep', None))

  # -------------------------------------------------------
  # Organism and assembly information
  # -------------------------------------------------------

  def getScientificName(self):
    return self._scientificName.get()

  def setScientificName(self, value):
    self._scientificName.set(value)

  def hasScientificName(self):
    return bool(self.getScientificName())

  def getAccession(self):
    return self._accession.get()

  def setAccession(self, value):
    self._accession.set(value)

  def hasAccession(self):
    return bool(self.getAccession())

  def getAssembly(self):
    return self._assembly.get()

  def setAssembly(self, value):
    self._assembly.set(value)

  def hasAssembly(self):
    return bool(self.getAssembly())

  def getSource(self):
    return self._source.get()

  def setSource(self, value):
    self._source.set(value)

  def hasSource(self):
    return bool(self.getSource())

  # -------------------------------------------------------
  # Proteome files
  # -------------------------------------------------------

  def getProteinFile(self):
    return self._proteinFile.get()

  def setProteinFile(self, value):
    self._proteinFile.set(value)

  def hasProteinFile(self):
    return bool(self.getProteinFile())

  def getProteinName(self):
    if self.hasProteinFile():
      return os.path.basename(self.getProteinFile())
    return None

  def getGffFile(self):
    return self._gffFile.get()

  def setGffFile(self, value):
    self._gffFile.set(value)

  def hasGffFile(self):
    return bool(self.getGffFile())

  def getGffName(self):
    if self.hasGffFile():
      return os.path.basename(self.getGffFile())
    return None

  # -------------------------------------------------------
  # Workflow bookkeeping
  # -------------------------------------------------------

  def getProteinCount(self):
    return self._proteinCount.get()

  def setProteinCount(self, value):
    self._proteinCount.set(value)

  def hasProteinCount(self):
    return self.getProteinCount() is not None

  def getFilterStep(self):
    """Return the name of the last filtering step applied, if any."""
    return self._filterStep.get()

  def setFilterStep(self, value):
    self._filterStep.set(value)

  def hasFilterStep(self):
    return bool(self.getFilterStep())

  def getBaseName(self):
    """Return a stable, file-system safe name for this proteome."""
    for value in (self.getAccession(), self.getScientificName()):
      if value:
        return re.sub('[^A-Za-z0-9_.-]+', '_', str(value))
    return None

  def getFiles(self):
    """Return the files associated with this proteome."""
    return list(dict.fromkeys(
      path for path in (self.getProteinFile(), self.getGffFile()) if path
    ))

  # -------------------------------------------------------
  # Representation
  # -------------------------------------------------------

  def __str__(self):
    return "{} ({}, {} proteins)".format(
      self.getScientificName() or "Unknown",
      self.getAccession() or self.getAssembly() or "Unknown",
      self.getProteinCount() if self.hasProteinCount() else "?"
    )

  def getObjLabel(self):
    label = self.getScientificName() or "Proteome"

    if self.hasAccession():
      label += " ({})".format(self.getAccession())

    return label


class SetOfProteomes(data.EMSet):
  """Set of annotated proteomes, one item per organism."""

  ITEM_TYPE = Proteome
  FILE_TEMPLATE_NAME = "setOfProteomes%s.sqlite"

  def iterProteomes(self):
    """Return independent Proteome copies, safe to keep and to nest.

    Plain iteration over a flat set recycles a single item instance, so
    every reference kept from it ends up pointing at the last row read.
    This returns cloned items instead.
    """
    return self.iterItems(iterate=False)

  def getProteomeById(self, proteomeId):
    """Return the proteome stored at the given position (1-based)."""
    for i, proteome in enumerate(self.iterProteomes(), start=1):
      if i == proteomeId:
        return proteome
    return None

  def getProteomeByAccession(self, accession):
    """Return the proteome of the given assembly accession, if present."""
    for proteome in self.iterProteomes():
      if (proteome.getAccession() or '').upper() == str(accession).upper():
        return proteome
    return None

  def getProteomeLabels(self):
    """Return one label per proteome."""
    labels = []

    for i, proteome in enumerate(self.iterProteomes(), start=1):
      labels.append(
        "{} - {} ({})".format(
          i,
          proteome.getScientificName() or "Unknown",
          proteome.getAccession() or "Unknown"
        )
      )

    return labels

  def getTotalProteins(self):
    """Return the number of proteins across every proteome in the set."""
    return sum(proteome.getProteinCount() or 0 for proteome in self.iterProteomes())

  def getFiles(self):
    files = []
    for proteome in self.iterProteomes():
      files.extend(proteome.getFiles())
    return list(dict.fromkeys(files))

############################################################
##############  POSSIBLE OUTPUTS OBJECTS ###################
############################################################
