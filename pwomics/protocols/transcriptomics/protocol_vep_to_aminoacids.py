# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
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
import gzip
import math
import os
import re
import shutil
import tempfile

from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import (BooleanParam, EnumParam, FileParam, FloatParam, IntParam,
                                        PointerParam, StringParam)

from pwomics.objects import MutationReport
from pwomics.utils.utilsRNA import iterVepRows


class ProtVEPToAminoacids(OmicsProtocol):
    """Convert VEP missense effects to mutant peptides and Cufflinks FPKM.

    Reproduces the supplied VEPtoAminoacids.py data flow: retrieve the UniParc
    protein named by VEP Extra/UNIPARC, substitute the reported amino acid,
    match Extra/SYMBOL to Cufflinks gene_short_name, and write a CSV with
    seq,symbol,FPKM. The first Cufflinks row for each exact symbol is retained
    and unmatched symbols receive zero, as in the reference. This is an
    isoform FPKM associated with a symbol, not a sum of gene isoforms. Select
    an explicit condition FPKM column for Cuffdiff; plain FPKM is automatic
    for a single-sample Cufflinks table. No additional quantifier is needed.

    expressionLevel selects what that FPKM measures. Isoform (default) keeps
    the reference behaviour above. Gene reads genes.fpkm_tracking when the
    input provides it, otherwise the isoform table, and adds the FPKM of every
    row sharing a symbol, which is the gene-level FPKM. A guided Cufflinks
    assembly (-g) splits a gene across many assembled isoforms, most of them
    zero, so the first isoform of a symbol is usually zero even when the gene
    is expressed; the isoform level therefore reports almost no expression for
    such a table. Gene level matters when minimumFPKM is above zero, which
    would otherwise discard candidates of expressed genes.

    The requested default is exactly 25 amino acids: 12 reference residues,
    the mutant residue at position 13, and 12 reference residues. peptideLength
    may be changed to another positive odd length. The supplied Python script
    instead hardcodes a 12-residue asymmetric slice and does not define the
    -w or -n arguments used by the earlier shell script. Those incompatible
    slicing and argument conventions are not copied into this protocol.

    Proteins can be read from a local UniParc FASTA for offline execution.
    If proteinFasta is empty, each unique UPI accession is retrieved through
    the UniProt REST search endpoint, with timeout, bounded retries and a
    protocol-local cache. A snapshot of the retrieved proteins is published
    with the outputs so a later run can use it without the network. Inputs
    must use compatible species, assembly and expression annotations.

    The VEP cache lacks the UniParc cross-reference of recently annotated
    Ensembl transcripts, so their rows carry an ENSP but no UPI. With
    ensemblFallback (default on) those proteins are fetched from the Ensembl
    REST API by ENSP, in batches and cached like UniParc proteins; their
    protein_id in mutations.tsv is the ENSP. The reference residue check
    applies to both sources.

    The reference residue must match the protein sequence. Rows without a
    usable protein identifier, absent symbols, multi-residue/uncertain changes,
    unsupported amino acids and mutations too near protein termini for a
    complete window are recorded in rejected.tsv. Windows are neither padded
    nor shortened. Download failures stop execution rather than reuse a
    previous variant's sequence, which could happen in the original script.
    Separate mutations are applied independently; haplotypes, frameshifts and
    indels are not reconstructed. An optional minimumFPKM explicitly filters
    candidates; the default zero retains absent-expression symbols.

    outputMutations is a MutationReport. Its primary candidates.csv contains
    one row per unique mutant peptide, retaining the first effect's symbol
    and FPKM, matching drop_duplicates(subset='seq'). Related mutations.tsv
    keeps every accepted transcript effect, coordinates, UniParc accession,
    expression and WT/MUT windows. peptides.fasta links paired sequences to
    effect identifiers; rejected.tsv preserves exclusion reasons. The protein
    snapshot reference_sequences.fasta and conversion settings are retained.
    Header-only annotations yield valid empty tables and FASTA files. Native
    VEP headers remain unchanged; no sed preprocessing or pandas is required.
    """

    _label = 'VEP mutations / amino-acid windows'

    LEVEL_ISOFORM, LEVEL_GENE = 0, 1
    EXPRESSION_LEVELS = ['Isoform (reference pipeline)', 'Gene']

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputAnnotations', PointerParam, pointerClass='VariantAnnotation', label='VEP annotations:')
        form.addParam('inputExpression', PointerParam, pointerClass='RNASeqExpression', label='Cufflinks/Cuffdiff expression:')
        form.addParam('proteinFasta', FileParam, default='', allowsNull=True, label='UniParc FASTA (optional):',
                      help='Leave empty to download unique UPI proteins; a sequence snapshot is saved.')
        form.addParam('ensemblFallback', BooleanParam, default=True,
                      label='Missing UniParc proteins from Ensembl:',
                      help='The VEP cache has no UniParc accession for recently annotated Ensembl '
                           'transcripts. When enabled, those proteins are downloaded from the Ensembl '
                           'REST API by their ENSP identifier; otherwise those rows are rejected as '
                           'missing_uniparc, as in the reference script.')
        form.addParam('expressionColumn', StringParam, default='', label='FPKM column:',
                      help='Empty selects FPKM for Cufflinks and the first condition column '
                           '(<first label>_FPKM, e.g. tumor_FPKM) for Cuffdiff, as the reference '
                           'pipeline uses the expression of the analysed sample. Type another '
                           'column, e.g. normal_FPKM, to use the second condition.')
        form.addParam('expressionLevel', EnumParam, choices=self.EXPRESSION_LEVELS, default=self.LEVEL_ISOFORM,
                      label='Expression level:',
                      help='Isoform keeps the first isoform FPKM of each symbol, as the reference '
                           'pipeline does. Gene adds every row of a symbol, reading '
                           'genes.fpkm_tracking when available. A guided Cufflinks assembly leaves '
                           'most assembled isoforms at zero, so the isoform level reports almost no '
                           'expression for it; use Gene with a minimum FPKM above zero.')
        form.addSection(label='Peptide selection')
        form.addParam('peptideLength', IntParam, default=25, label='Peptide length (aa):',
                      help='Odd length; 25 gives 12 residues on each side of the mutation.')
        form.addParam('minimumFPKM', FloatParam, default=0, label='Minimum FPKM:')

    def _validate(self):
        errors = []
        obj, expression = self.inputAnnotations.get(), self.inputExpression.get()
        if obj is None or not obj.getFileName() or not os.path.isfile(obj.getFileName()):
            errors.append('An existing VEP table is required.')
        if self.proteinFasta.get() and not os.path.isfile(self.proteinFasta.get()):
            errors.append('UniParc FASTA not found.')
        length = self.peptideLength.get()
        if length is None or length < 1 or length % 2 == 0:
            errors.append('Peptide length must be a positive odd integer.')
        if self.minimumFPKM.get() is None or not math.isfinite(self.minimumFPKM.get()) or self.minimumFPKM.get() < 0:
            errors.append('Minimum FPKM must be finite and nonnegative.')
        if expression is None or not expression.getFileName() or not os.path.isfile(expression.getFileName()):
            errors.append('An existing Cufflinks/Cuffdiff expression table is required.')
        elif obj is not None:
            self._validateExpressionReference(obj, expression, errors)
        return errors

    @staticmethod
    def _validateExpressionReference(obj, expression, errors):
        for getter in ('getScientificName', 'getAssembly'):
            a, b = getattr(obj, getter)(), getattr(expression, getter)()
            if getter == 'getScientificName':
                a, b = [(value or '').strip().lower().replace('_', ' ') for value in (a, b)]
            if a and b and a != b:
                errors.append('Annotation and expression reference metadata differ.')

    def _insertAllSteps(self):
        self._insertFunctionStep(self.convertStep)
        self._insertFunctionStep(self.createOutputStep)

    def convertStep(self):
        os.makedirs(self._getExtraPath(), exist_ok=True)
        errors = self._validate()
        if errors:
            raise RuntimeError('; '.join(errors))
        with tempfile.TemporaryDirectory(prefix='peptides_', dir=self._getExtraPath()) as work:
            self.buildMutationReport(self.inputAnnotations.get().getFileName(), self.proteinFasta.get(), work,
                expression=self._getExpressionFile(), expressionColumn=self._getExpressionColumn(),
                aggregateSymbols=self._isGeneLevel(),
                minimumFPKM=self.minimumFPKM.get(), peptideLength=self.peptideLength.get(),
                cacheDirectory=self._getExtraPath('uniparc_cache'), useEnsembl=self.ensemblFallback.get())
            destination = self._getExtraPath('mutations')
            if os.path.isdir(destination):
                shutil.rmtree(destination)
            shutil.move(work, destination)

    def createOutputStep(self):
        obj, expression = self.inputAnnotations.get(), self.inputExpression.get()
        output = MutationReport(filename=self._getExtraPath('mutations', 'candidates.csv'),
            mutationsFile=self._getExtraPath('mutations', 'mutations.tsv'),
            peptidesFile=self._getExtraPath('mutations', 'peptides.fasta'),
            rejectedFile=self._getExtraPath('mutations', 'rejected.tsv'),
            scientificName=obj.getScientificName(), assembly=obj.getAssembly(),
            peptideLength=self.peptideLength.get(), flankSize=self.peptideLength.get() // 2,
            proteinFasta=self._getExtraPath('mutations', 'reference_sequences.fasta'),
            expressionColumn=self._getExpressionColumn(), minimumFPKM=self.minimumFPKM.get(),
            expressionLevel=self.EXPRESSION_LEVELS[self.expressionLevel.get()])
        self._defineOutputs(outputMutations=output)
        self._defineSourceRelation(obj, output)
        self._defineSourceRelation(expression, output)

    def _getExpressionColumn(self):
        """Explicit column, otherwise FPKM (Cufflinks) or the first Cuffdiff condition."""
        column = (self.expressionColumn.get() or '').strip()
        expression = self.inputExpression.get()
        if column or expression is None:
            return column or 'FPKM'
        return expression.getSampleFpkmColumn()

    def _isGeneLevel(self):
        return self.expressionLevel.get() == self.LEVEL_GENE

    def _getExpressionFile(self):
        """Gene level prefers genes.fpkm_tracking; both levels fall back to isoforms.

        The gene table keeps the symbol of assembled genes whose isoforms carry
        no gene_short_name, so it matches more symbols than the isoform table.
        Its FPKM equals the sum of the isoforms of a symbol, so aggregating the
        isoform table instead gives the same values for the symbols it covers.
        """
        expression = self.inputExpression.get()
        if expression is None:
            return ''
        if self._isGeneLevel():
            genes = expression.getGenesFile()
            if genes and os.path.isfile(genes):
                return genes
        return expression.getFileName()

    @staticmethod
    def _countRows(path, header=True):
        if not path or not os.path.isfile(path):
            return None
        with open(path) as handle:
            return max(0, sum(1 for line in handle if line.strip()) - (1 if header else 0))

    @staticmethod
    def countEnsemblEffects(path):
        import csv
        if not path or not os.path.isfile(path):
            return None
        with open(path, newline='') as handle:
            return sum(1 for row in csv.DictReader(handle, delimiter='\t')
                       if re.fullmatch(ProtVEPToAminoacids.ENSEMBL_PROTEIN, row.get('protein_id') or ''))

    @staticmethod
    def readRejectionReasons(path):
        import csv
        reasons = {}
        if path and os.path.isfile(path):
            with open(path, newline='') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    reasons[row.get('reason') or 'unknown'] = reasons.get(row.get('reason') or 'unknown', 0) + 1
        return reasons

    def _summary(self):
        summary = ['Peptide length: {} aa ({} residues on each side of the mutation).'.format(
                       self.peptideLength.get(), self.peptideLength.get() // 2),
                   'Expression column: {}; minimum FPKM: {}.'.format(
                       self._getExpressionColumn(), self.minimumFPKM.get()),
                   'Expression level: {} ({}).'.format(
                       self.EXPRESSION_LEVELS[self.expressionLevel.get()],
                       os.path.basename(self._getExpressionFile()) or 'no expression table')]
        output = getattr(self, 'outputMutations', None)
        if output is None:
            return summary
        try:
            summary.extend([
                'Accepted missense effects: {}'.format(self._countRows(output.getMutationsFile())),
                'Unique mutant peptides (candidates.csv): {}'.format(self._countRows(output.getFileName())),
                'Accepted effects with an Ensembl protein (no UniParc in VEP): {}'.format(
                    self.countEnsemblEffects(output.getMutationsFile())),
                'Rejected effects: {}'.format(self._countRows(output.getRejectedFile()))])
            for reason, count in sorted(self.readRejectionReasons(output.getRejectedFile()).items(),
                                        key=lambda item: -item[1]):
                summary.append('  - {}: {}'.format(reason, count))
        except (OSError, ValueError) as error:
            summary.append('Result statistics unavailable: {}'.format(error))
        return summary

    @classmethod
    def readSymbolExpression(cls, path, column='', aggregate=False):
        """Read one FPKM per exact gene symbol from a Cufflinks tracking table.

        By default this keeps the FPKM of the first row of each symbol, matching
        the reference script: an isoform FPKM, not a gene-level sum. With
        aggregate, every row of a symbol is added instead, which turns the
        isoform table into gene-level FPKM and keeps a gene table whose symbols
        repeat consistent. Cuffdiff needs an explicit condition FPKM column.
        """
        import csv
        values = {}
        with open(path) as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            column = cls.getExpressionColumn(reader.fieldnames or [], column)
            for row in reader:
                if None in row or any(value is None for value in row.values()):
                    raise RuntimeError('Malformed expression table row.')
                symbol = row['gene_short_name']
                if symbol in ('', '-') or (symbol in values and not aggregate):
                    continue
                value = cls.parseExpressionValue(row[column], symbol)
                values[symbol] = values.get(symbol, 0.0) + value if aggregate else value
        return values


    @staticmethod
    def getExpressionColumn(fields, column):
        column = column or ('FPKM' if 'FPKM' in fields else '')
        if len(fields) != len(set(fields)) or 'gene_short_name' not in fields:
            raise RuntimeError('Expression table needs unique columns and gene_short_name.')
        if not column or column not in fields or not (column == 'FPKM' or column.endswith('_FPKM')):
            raise RuntimeError('Select an existing FPKM column (Cuffdiff requires a condition).')
        return column


    @staticmethod
    def parseExpressionValue(value, symbol):
        import math
        try:
            value = float(value)
            if not math.isfinite(value) or value < 0:
                raise ValueError
        except ValueError as error:
            raise RuntimeError('FPKM must be finite and nonnegative for {}.'.format(symbol)) from error
        return value


    @staticmethod
    def getUniParcId(value):
        """Return one unambiguous UniParc accession, never choose among isoforms."""
        accessions = set((value or '').split(','))
        if len(accessions) == 1:
            accession = next(iter(accessions))
            if re.fullmatch(r'UPI[0-9A-F]{10,}', accession):
                return accession
        return None


    ENSEMBL_PROTEIN = r'ENS[A-Z]*P\d{11}'
    PROTEIN_ID = r'\b(?:UPI[0-9A-F]{10,}|ENS[A-Z]*P\d{11})\b'

    @classmethod
    def getEnsemblProteinId(cls, value):
        """Return the unversioned ENSP of a VEP row value, or None."""
        match = re.fullmatch(r'({})(?:\.\d+)?'.format(cls.ENSEMBL_PROTEIN), (value or '').strip())
        return match.group(1) if match else None

    @classmethod
    def getProteinKey(cls, row, useEnsembl=False):
        """Return (protein identifier, rejection reason) for one VEP row.

        The UniParc accession from VEP is preferred; without a single one, the
        ENSP is used when useEnsembl is set.
        """
        accession = cls.getUniParcId(row.get('UNIPARC'))
        if accession:
            return accession, ''
        if useEnsembl:
            protein = cls.getEnsemblProteinId(row.get('ENSP'))
            if protein:
                return protein, ''
        return None, 'ambiguous_uniparc' if ',' in (row.get('UNIPARC') or '') else 'missing_uniparc'

    @staticmethod
    def readUniParcFasta(path, requested):
        """Read requested UPI or ENSP sequences from plain/gzip FASTA, rejecting duplicates."""
        from Bio import SeqIO
        result = {}
        opener = gzip.open if str(path).endswith('.gz') else open
        with opener(path, 'rt') as handle:
            found = False
            for record in SeqIO.parse(handle, 'fasta'):
                found = True
                matches = set(re.findall(ProtVEPToAminoacids.PROTEIN_ID, record.id))
                if len(matches) != 1:
                    continue
                accession = next(iter(matches))
                if accession in requested:
                    if accession in result:
                        raise RuntimeError('Duplicate UniParc FASTA identifier: {}.'.format(accession))
                    sequence = str(record.seq).upper()
                    if not sequence:
                        raise RuntimeError('Empty UniParc protein: {}.'.format(accession))
                    result[accession] = sequence
            if not found:
                raise RuntimeError('UniParc FASTA has no sequences.')
        return result


    @classmethod
    def fetchUniParcSequence(cls, accession, cacheDirectory, session, attempts=3):
        """Fetch one exact UPI sequence, with timeout, bounded retries and cache.

        Queries the same UniProt search endpoint as the supplied script. Responses
        containing several FASTA entries or another accession are errors. A 404
        returns None; exhausted network/server failures stop the run rather than
        silently dropping mutations. Successfully validated responses are cached.
        """
        if cls.getUniParcId(accession) != accession:
            raise ValueError('Invalid UniParc accession.')
        os.makedirs(cacheDirectory, exist_ok=True)
        path = os.path.join(cacheDirectory, accession + '.fasta')
        if os.path.isfile(path):
            cached = cls.readUniParcFasta(path, {accession})
            if accession not in cached:
                raise RuntimeError('Cached UniParc file does not contain {}.'.format(accession))
            return cached[accession]
        if attempts < 1:
            raise ValueError('At least one download attempt is required.')
        sequence = cls.downloadUniParcSequence(accession, session, attempts)
        if sequence is not None:
            cls.cacheUniParcSequence(path, accession, sequence)
        return sequence


    UNIPARC_BATCH_URL = 'https://rest.uniprot.org/uniparc/stream'
    UNIPARC_BATCH_SIZE = 100
    RATE_LIMIT_ATTEMPTS = 8
    RATE_LIMIT_MAX_WAIT = 120

    @classmethod
    def _rateLimitWait(cls, retryAfter, rateLimited):
        """Seconds to wait after HTTP 429: the server's Retry-After, else exponential."""
        try:
            seconds = float(retryAfter)
        except (TypeError, ValueError):
            seconds = 2 ** rateLimited
        return min(max(seconds, 1), cls.RATE_LIMIT_MAX_WAIT)

    @classmethod
    def downloadUniParcSequence(cls, accession, session, attempts):
        """Download one sequence. HTTP 429 (rate limit) waits as the server asks and is
        retried up to RATE_LIMIT_ATTEMPTS times; other failures get ``attempts`` tries."""
        import requests
        import time
        failures, rateLimited = 0, 0
        while True:
            try:
                status, sequence, retryAfter = cls.getUniParcResponse(accession, session)
            except requests.RequestException as error:
                failures += 1
                if failures >= attempts:
                    raise RuntimeError('UniParc download failed for {}.'.format(accession)) from error
                time.sleep(failures)
                continue
            if status == 429:
                rateLimited += 1
                if rateLimited >= cls.RATE_LIMIT_ATTEMPTS:
                    raise RuntimeError('UniParc returned HTTP 429 for {} (rate limit; try again later).'.format(
                        accession))
                time.sleep(cls._rateLimitWait(retryAfter, rateLimited))
                continue
            if status < 500:
                return sequence
            failures += 1
            if failures >= attempts:
                raise RuntimeError('UniParc returned HTTP {} for {}.'.format(status, accession))
            time.sleep(failures)

    @classmethod
    def prefetchUniParcSequences(cls, accessions, cacheDirectory, session, attempts=3):
        """Cache missing sequences with one UniProt request per UNIPARC_BATCH_SIZE accessions.

        Asking for each protein separately sends hundreds of requests and UniProt
        answers HTTP 429. Accessions a batch does not return are left for the
        one-by-one download, which reports them as missing (404) or failed.
        """
        import io
        import requests
        import time
        from Bio import SeqIO
        os.makedirs(cacheDirectory, exist_ok=True)
        missing = sorted(accession for accession in accessions
                         if not os.path.isfile(os.path.join(cacheDirectory, accession + '.fasta')))
        for start in range(0, len(missing), cls.UNIPARC_BATCH_SIZE):
            batch = set(missing[start:start + cls.UNIPARC_BATCH_SIZE])
            query = '({})'.format(' OR '.join('upi:' + accession for accession in sorted(batch)))
            failures, rateLimited = 0, 0
            while True:
                try:
                    response = session.get(cls.UNIPARC_BATCH_URL, params={'query': query, 'format': 'fasta'},
                                           timeout=(10, 300))
                except requests.RequestException as error:
                    failures += 1
                    if failures >= attempts:
                        raise RuntimeError('UniParc batch download failed.') from error
                    time.sleep(failures)
                    continue
                try:
                    status, text = response.status_code, response.text
                    retryAfter = response.headers.get('Retry-After') if status == 429 else None
                finally:
                    response.close()
                if status == 429:
                    rateLimited += 1
                    if rateLimited >= cls.RATE_LIMIT_ATTEMPTS:
                        raise RuntimeError('UniParc returned HTTP 429 (rate limit; try again later).')
                    time.sleep(cls._rateLimitWait(retryAfter, rateLimited))
                    continue
                if status >= 500:
                    failures += 1
                    if failures >= attempts:
                        raise RuntimeError('UniParc returned HTTP {} for a batch request.'.format(status))
                    time.sleep(failures)
                    continue
                if status != 200:
                    raise RuntimeError('UniParc rejected a batch request (HTTP {}).'.format(status))
                break
            found = {}
            for record in SeqIO.parse(io.StringIO(text), 'fasta'):
                matches = set(re.findall(r'\bUPI[0-9A-F]{10,}\b', record.id)) & batch
                if len(matches) != 1:
                    continue
                accession = matches.pop()
                if accession in found:
                    raise RuntimeError('UniParc batch returned {} twice.'.format(accession))
                sequence = str(record.seq).upper()
                if sequence:
                    found[accession] = sequence
            for accession, sequence in found.items():
                cls.cacheUniParcSequence(os.path.join(cacheDirectory, accession + '.fasta'), accession, sequence)


    ENSEMBL_SEQUENCE_URL = 'https://rest.ensembl.org/sequence/id'
    ENSEMBL_BATCH_SIZE = 50

    @classmethod
    def fetchEnsemblSequences(cls, proteins, cacheDirectory, session, attempts=3):
        """Return {ENSP: sequence}, downloading uncached ENSPs from the Ensembl REST API.

        One POST asks for ENSEMBL_BATCH_SIZE proteins; Ensembl leaves out unknown
        identifiers, which are then missing from the result. HTTP 429 waits as the
        server asks; other failures get ``attempts`` tries and then stop the run.
        """
        import requests
        import time
        os.makedirs(cacheDirectory, exist_ok=True)
        path = lambda protein: os.path.join(cacheDirectory, protein + '.fasta')
        missing = sorted(protein for protein in proteins if not os.path.isfile(path(protein)))
        for start in range(0, len(missing), cls.ENSEMBL_BATCH_SIZE):
            batch = missing[start:start + cls.ENSEMBL_BATCH_SIZE]
            failures, rateLimited = 0, 0
            while True:
                try:
                    response = session.post(cls.ENSEMBL_SEQUENCE_URL, json={'ids': batch, 'type': 'protein'},
                                            headers={'Content-Type': 'application/json',
                                                     'Accept': 'application/json'}, timeout=(10, 300))
                except requests.RequestException as error:
                    failures += 1
                    if failures >= attempts:
                        raise RuntimeError('Ensembl protein download failed.') from error
                    time.sleep(failures)
                    continue
                try:
                    status = response.status_code
                    retryAfter = response.headers.get('Retry-After') if status == 429 else None
                    records = response.json() if status == 200 else None
                finally:
                    response.close()
                if status == 429:
                    rateLimited += 1
                    if rateLimited >= cls.RATE_LIMIT_ATTEMPTS:
                        raise RuntimeError('Ensembl returned HTTP 429 (rate limit; try again later).')
                    time.sleep(cls._rateLimitWait(retryAfter, rateLimited))
                    continue
                if status >= 500:
                    failures += 1
                    if failures >= attempts:
                        raise RuntimeError('Ensembl returned HTTP {} for a protein batch.'.format(status))
                    time.sleep(failures)
                    continue
                if status != 200:
                    raise RuntimeError('Ensembl rejected a protein batch (HTTP {}).'.format(status))
                break
            for record in records:
                protein = cls.getEnsemblProteinId(record.get('query') or record.get('id'))
                sequence = str(record.get('seq') or '').upper().rstrip('*')
                if protein in batch and sequence:
                    cls.cacheUniParcSequence(path(protein), protein, sequence)
        result = {}
        for protein in sorted(proteins):
            if os.path.isfile(path(protein)):
                result.update(cls.readUniParcFasta(path(protein), {protein}))
        return result


    @classmethod
    def getUniParcResponse(cls, accession, session):
        import requests
        response = session.get('https://rest.uniprot.org/uniparc/search',
                               params={'query': accession, 'format': 'fasta'}, timeout=(10, 60))
        try:
            status = response.status_code
            if status == 429:
                return status, None, response.headers.get('Retry-After')
            if status == 404 or status >= 500:
                return status, None, None
            response.raise_for_status()
            return status, cls.parseUniParcResponse(response.text, accession), None
        except requests.HTTPError as error:
            raise RuntimeError('UniParc rejected {} (HTTP {}).'.format(accession, response.status_code)) from error
        finally:
            response.close()


    @staticmethod
    def parseUniParcResponse(text, accession):
        import io
        from Bio import SeqIO
        records = list(SeqIO.parse(io.StringIO(text), 'fasta'))
        if not records and not text.strip():
            return None
        if len(records) != 1 or accession not in re.findall(r'\bUPI[0-9A-F]{10,}\b', records[0].id):
            raise RuntimeError('UniParc response is not a single matching protein for {}.'.format(accession))
        sequence = str(records[0].seq).upper()
        if not sequence:
            raise RuntimeError('Empty UniParc sequence for {}.'.format(accession))
        return sequence


    @staticmethod
    def cacheUniParcSequence(path, accession, sequence):
        with tempfile.NamedTemporaryFile(mode='w', dir=os.path.dirname(path), delete=False) as handle:
            temporary = handle.name
            handle.write('>{}\n{}\n'.format(accession, sequence))
        try:
            os.replace(temporary, path)
        finally:
            if os.path.exists(temporary):
                os.remove(temporary)


    @classmethod
    def buildMutationReport(cls, annotations, proteinFasta, directory, expression,
                            expressionColumn='', minimumFPKM=0, peptideLength=25,
                            cacheDirectory=None, useEnsembl=False, aggregateSymbols=False):
        """Write reference-compatible candidates.csv and detailed mutation records.

        UniParc proteins, exact SYMBOL/gene_short_name matching, first FPKM per
        symbol, zero for absent symbols, and first unique mutant sequence follow
        the supplied script. With aggregateSymbols the FPKM of every row of a
        symbol is added instead of keeping the first, giving gene-level values. Windows now contain exactly peptideLength residues,
        centred on the mutation (25 by default). Terminal, ambiguous and mismatched
        effects are reported instead of sliced incorrectly or fabricated.

        A local UniParc FASTA permits offline reproduction. Otherwise use cached
        UniProt REST responses; all used sequences are saved with the result.
        Unlike the original script, failed requests cannot reuse a prior nseq.
        With useEnsembl, rows without a UniParc accession use their ENSP and the
        protein comes from Ensembl.
        """
        import math
        if not isinstance(peptideLength, int) or isinstance(peptideLength, bool) or peptideLength < 1 or peptideLength % 2 == 0:
            raise ValueError('Peptide length must be a positive odd integer.')
        if not math.isfinite(minimumFPKM) or minimumFPKM < 0:
            raise ValueError('Minimum FPKM must be finite and nonnegative.')
        if not expression:
            raise ValueError('Cufflinks/Cuffdiff expression is required.')
        values = cls.readSymbolExpression(expression, expressionColumn, aggregateSymbols)
        os.makedirs(directory, exist_ok=True)
        requested, ensembl = cls.getRequestedProteinIds(annotations, useEnsembl)
        proteins = cls.getMutationProteins(proteinFasta, requested,
                                           cacheDirectory or os.path.join(directory, 'uniparc_cache'), ensembl)
        with open(os.path.join(directory, 'reference_sequences.fasta'), 'w') as handle:
            for accession, sequence in sorted(proteins.items()):
                handle.write('>{}\n{}\n'.format(accession, sequence))
        return cls.writeMutationReport(annotations, proteins, values, directory, peptideLength, minimumFPKM,
                                       useEnsembl)


    @classmethod
    def getRequestedProteinIds(cls, annotations, useEnsembl=False):
        """Return (UniParc accessions, ENSPs) needed by the missense rows."""
        uniparc, ensembl = set(), set()
        for row in iterVepRows(annotations):
            if row.get('SYMBOL') in (None, '', '-') or \
                    'missense_variant' not in row['Consequence'].replace('&', ',').split(','):
                continue
            protein, _ = cls.getProteinKey(row, useEnsembl)
            if protein:
                (uniparc if protein.startswith('UPI') else ensembl).add(protein)
        return uniparc, ensembl


    @classmethod
    def getMutationProteins(cls, proteinFasta, requested, cacheDirectory, ensembl=()):
        import requests
        if proteinFasta:
            return cls.readUniParcFasta(proteinFasta, set(requested) | set(ensembl))
        with requests.Session() as session:
            cls.prefetchUniParcSequences(requested, cacheDirectory, session)
            proteins = {accession: sequence for accession in sorted(requested)
                        for sequence in [cls.fetchUniParcSequence(accession, cacheDirectory, session)]
                        if sequence is not None}
            if ensembl:
                proteins.update(cls.fetchEnsemblSequences(ensembl, os.path.join(cacheDirectory, 'ensembl'), session))
            return proteins


    @classmethod
    def getMutationChangeError(cls, row, useEnsembl=False):
        aminoAcids = set('ACDEFGHIKLMNPQRSTVWY')
        change = row['Amino_acids'].split('/')
        position = row['Protein_position']
        if 'missense_variant' not in row['Consequence'].replace('&', ',').split(','):
            return 'not_missense'
        if row['Feature_type'] != 'Transcript':
            return 'not_transcript'
        protein, reason = cls.getProteinKey(row, useEnsembl)
        if not protein:
            return reason
        if not row.get('SYMBOL') or row['SYMBOL'] == '-':
            return 'missing_symbol'
        if len(change) != 2 or any(aa not in aminoAcids for aa in change) or change[0] == change[1]:
            return 'unsupported_amino_acid_change'
        if not position.isdigit() or int(position) < 1:
            return 'unsupported_protein_position'
        return ''


    @classmethod
    def getMutationPeptide(cls, row, proteins, values, flank, minimumFPKM, useEnsembl=False):
        reason = cls.getMutationChangeError(row, useEnsembl)
        if reason:
            return None, reason
        protein, _ = cls.getProteinKey(row, useEnsembl)
        sequence = proteins.get(protein, '')
        if not sequence:
            return None, 'missing_uniparc_protein' if protein.startswith('UPI') else 'missing_ensembl_protein'
        position = int(row['Protein_position']) - 1
        change = row['Amino_acids'].split('/')
        if position >= len(sequence) or sequence[position] != change[0]:
            return None, 'reference_residue_mismatch'
        start, end = position - flank, position + flank + 1
        if start < 0 or end > len(sequence):
            return None, 'incomplete_peptide_window'
        reference = sequence[start:end]
        if not set(reference).issubset(set('ACDEFGHIKLMNPQRSTVWY')):
            return None, 'unsupported_residue_in_window'
        fpkm = values.get(row['SYMBOL'], 0.0)
        if fpkm < minimumFPKM:
            return None, 'below_expression_threshold'
        mutant = reference[:flank] + change[1] + reference[flank + 1:]
        return (protein, position, change, fpkm, start, end, reference, mutant), ''


    @classmethod
    def writeMutationReport(cls, annotations, proteins, values, directory, peptideLength, minimumFPKM,
                            useEnsembl=False):
        import csv
        fields = ['effect_id', 'variant', 'location', 'allele', 'gene_id', 'symbol', 'transcript_id',
                  'protein_id', 'consequence', 'protein_position', 'reference_aa', 'mutant_aa',
                  'FPKM', 'window_start', 'window_end', 'mutation_offset', 'reference_peptide', 'mutant_peptide']
        flank = peptideLength // 2
        with open(os.path.join(directory, 'mutations.tsv'), 'w') as table, \
                open(os.path.join(directory, 'peptides.fasta'), 'w') as fasta, \
                open(os.path.join(directory, 'rejected.tsv'), 'w') as rejected, \
                open(os.path.join(directory, 'candidates.csv'), 'w') as candidates:
            writer = csv.writer(table, delimiter='\t', lineterminator='\n')
            rejectWriter = csv.writer(rejected, delimiter='\t', lineterminator='\n')
            candidateWriter = csv.writer(candidates, lineterminator='\n')
            writer.writerow(fields)
            rejectWriter.writerow(['variant', 'transcript_id', 'protein_id', 'reason'])
            candidateWriter.writerow(['seq', 'symbol', 'FPKM'])
            accepted, seen = 0, set()
            for row in iterVepRows(annotations):
                peptide, reason = cls.getMutationPeptide(row, proteins, values, flank, minimumFPKM, useEnsembl)
                if reason:
                    protein = row.get('UNIPARC') if row.get('UNIPARC') not in (None, '', '-') else row.get('ENSP', '')
                    rejectWriter.writerow([row['Uploaded_variation'], row['Feature'], protein, reason])
                    continue
                protein, position, change, fpkm, start, end, reference, mutant = peptide
                accepted += 1
                effect = 'effect_{:06d}'.format(accepted)
                writer.writerow([effect, row['Uploaded_variation'], row['Location'], row['Allele'],
                    row['Gene'], row['SYMBOL'], row['Feature'], protein, row['Consequence'], position + 1,
                    change[0], change[1], fpkm, start + 1, end, flank + 1, reference, mutant])
                fasta.write('>{}_WT\n{}\n>{}_MUT\n{}\n'.format(effect, reference, effect, mutant))
                if mutant not in seen:
                    candidateWriter.writerow([mutant, row['SYMBOL'], fpkm])
                    seen.add(mutant)
        return accepted
