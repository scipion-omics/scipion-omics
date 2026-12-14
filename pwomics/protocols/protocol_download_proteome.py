# **************************************************************************
# *
# * Scipion-Omics: download complete NCBI assembly proteomes and annotations.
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
import json
import os
import re
import shlex
import shutil
import tempfile
import zipfile
from pathlib import PurePosixPath

from pwem.objects import SetOfSequences
from pwomics.protocols.protocol_base import OmicsProtocol
from pyworkflow.protocol.params import BooleanParam, EnumParam, StringParam

from pwomics import Plugin
from pwomics.constants import RNASEQ_DIC
from pwomics.objects import Proteome, SetOfProteomes
from pwomics.utils.utilsSpecies import GenomicResourceMixin, getCommonSpecies, parseCustomSpecies


class ProtDownloadProteome(GenomicResourceMixin, OmicsProtocol):
    """Download complete annotated NCBI assembly proteomes and GFF3 files.

    Select one or more organisms using the common-species wizard or scientific
    names separated by semicolons. With ``ncbiAssemblies=Latest``, each name is
    queried with NCBI Datasets using an exact taxon match. The most recently
    released RefSeq assembly is selected; GenBank is used if no RefSeq assembly
    is available. Submission date breaks missing-release-date cases, and the
    accession breaks date ties. Versioned GCF_/GCA_ accessions can also be
    supplied, one per species or one for all. Explicit accessions are
    authoritative: their versions are never silently replaced, and their
    taxonomy is not checked against the supplied species labels.

    The protocol downloads annotated protein products, including isoforms and
    any plasmid proteins present in the assembly. It does not translate DNA or
    filter proteins. Both a non-empty ``protein.faa`` and ``genomic.gff`` are
    required for each successful assembly. Existing files are validated and
    reused unless overwrite is enabled. The ZIP is retained alongside them.

    Output
    ------
    outputProteomes : SetOfProteomes
        One ``Proteome`` per successfully downloaded organism, keeping its
        scientific name, assembly accession, source, protein count and the
        paths of its own protein FASTA and GFF3. This is the output to feed
        to the antimicrobial target workflow, which filters each organism
        separately.
    outputSequences : SetOfSequences
        A single collection of amino acid sequences from successful downloads,
        for the protocols that consume sequences directly.
        Original NCBI protein identifiers and FASTA descriptions are retained.
        Protein accessions can recur across assemblies; their origin is
        recorded separately in ``extra/protein_provenance.tsv``.
    extra/proteomes.json
        One entry per selected organism, recording the requested and resolved
        assembly, local protein/GFF3 paths, protein count and any failure.

    Failed organisms are reported and skipped. The protocol fails if no
    complete annotated proteome can be published. NCBI Datasets must be
    installed in the plugin's RNA-seq environment, with internet access and
    enough local disk space for archives and extracted files. No email is
    requested. Common species and parameter expansion use utilsSpecies.
    """

    _label = 'download proteomes'
    _possibleOutputs = {'outputProteomes': SetOfProteomes, 'outputSequences': SetOfSequences}
    SPECIES_COMMON = 0
    SPECIES_CUSTOM = 1
    ACCESSION_RE = re.compile(r'^(?:GCF|GCA)_\d+\.\d+$', re.I)

    def _defineParams(self, form):
        form.addSection(label='NCBI proteomes')
        form.addParam('speciesSelection', EnumParam,
                      choices=['Common species', 'Custom species'],
                      default=self.SPECIES_CUSTOM, label='Species selection: ')
        form.addParam('commonSpecies', StringParam, default='',
                      condition='speciesSelection == 0', label='Common species: ',
                      help='Select one or more common species using the wizard.')
        form.addParam('customSpecies', StringParam, default='',
                      condition='speciesSelection == 1', label='Scientific names: ',
                      help='One or more scientific names separated by semicolons or commas.')
        form.addParam('ncbiAssemblies', StringParam, default='Latest', label='NCBI assemblies: ',
                      help='Latest or versioned GCF_/GCA_ accession; one per species or one for all. '
                           'Separate values with semicolons. Explicit accessions take precedence '
                           'over species labels and are not substituted.')
        form.addParam('downloadGff', BooleanParam, default= False, label= 'Download GFF3 annotations',
                      help= 'Download genomic annotations (GFF3) together with the protein FASTA.')
        form.addParam('overwrite', BooleanParam, default=False, label='Overwrite existing files: ')
        form.addParallelSection(threads=1, mpi=0)

    def _insertAllSteps(self):
        self._insertFunctionStep('resolveAssembliesStep')
        self._insertFunctionStep('downloadProteomesStep')
        self._insertFunctionStep('createOutputStep')

    def _species(self):
        value = (self.commonSpecies.get() if self.speciesSelection.get() == self.SPECIES_COMMON
                 else self.customSpecies.get())
        return parseCustomSpecies(value)

    def _manifestPath(self):
        return self._getExtraPath('proteomes.json')

    def _writeManifest(self, entries):
        path = self._manifestPath()
        temporary = path + '.part'
        try:
            with open(temporary, 'w', encoding='utf-8') as handle:
                json.dump(entries, handle, indent=2)
            os.replace(temporary, path)
        finally:
            if os.path.exists(temporary):
                os.remove(temporary)

    def _readManifest(self):
        """Load the manifest, rejecting entries this protocol could not have written.

        Accessions must look like NCBI assembly accessions, because they end up
        in a command line, and files must lie inside this protocol's extra folder.
        Paths are kept as written (relative), so the project can still be moved.
        """
        with open(self._manifestPath(), encoding='utf-8') as handle:
            entries = json.load(handle)
        for entry in entries:
            accession = entry.get('accession')
            if accession is not None and not self.ACCESSION_RE.fullmatch(str(accession)):
                raise RuntimeError('Invalid assembly accession in {}: {!r}'.format(
                    self._manifestPath(), accession))
            for key in ('proteinFile', 'gffFile'):
                if entry.get(key) is not None:
                    self._checkInsideExtra(entry[key])
        return entries

    def _checkInsideExtra(self, path):
        """Raise unless ``path`` points inside this protocol's extra folder."""
        extra = os.path.abspath(self._getExtraPath())
        if os.path.commonpath([extra, os.path.abspath(path)]) != extra:
            raise RuntimeError('File outside the protocol folder in {}: {}'.format(
                self._manifestPath(), path))

    def _datasets(self, arguments):
        Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'datasets')

    def _summaryReports(self, species, source):
        output = self._getTmpPath('ncbi_{}_{}.jsonl'.format(self.safeName(species), source.lower()))
        args = ('summary genome taxon {} --assembly-source {} '
                '--tax-exact-match --as-json-lines > {}').format(
                    shlex.quote(species), source, shlex.quote(output))
        if os.path.isfile(output):
            os.remove(output)
        self._datasets(args)
        return self.readJsonLines(output)

    def _accessionReport(self, accession):
        output = self._getTmpPath('assembly_{}.jsonl'.format(accession))
        args = 'summary genome accession {} --as-json-lines > {}'.format(
            shlex.quote(accession), shlex.quote(output))
        if os.path.isfile(output):
            os.remove(output)
        self._datasets(args)
        reports = self.readJsonLines(output)
        exact = [r for r in reports if str(r.get('accession', '')).upper() == accession.upper()]
        if len(exact) != 1:
            raise RuntimeError('NCBI did not resolve assembly {}'.format(accession))
        return exact[0]

    @staticmethod
    def _assemblyInfo(report):
        return report.get('assemblyInfo') or report.get('assembly_info') or {}

    @classmethod
    def _date(cls, report):
        info = cls._assemblyInfo(report)
        return (info.get('releaseDate') or info.get('release_date')
                or info.get('submissionDate') or info.get('submission_date') or '')

    @classmethod
    def _assemblyName(cls, report):
        info = cls._assemblyInfo(report)
        return info.get('assemblyName') or info.get('assembly_name') or report.get('accession')

    def _resolve(self, species, request):
        if request.lower() != 'latest':
            accession = request.upper()
            if not self.ACCESSION_RE.fullmatch(accession):
                raise ValueError('Invalid NCBI accession: {}'.format(request))
            return accession, self._accessionReport(accession)
        for source in ('RefSeq', 'GenBank'):
            reports = self._summaryReports(species, source)
            candidates = [r for r in reports if self.ACCESSION_RE.fullmatch(str(r.get('accession', '')))]
            if candidates:
                chosen = max(candidates, key=lambda r: (self._date(r), r['accession']))
                return chosen['accession'], chosen
        raise RuntimeError('No RefSeq or GenBank assembly found for {}'.format(species))

    def resolveAssembliesStep(self):
        species = self._species()
        requests = self.expandParameterValues(self.ncbiAssemblies.get(), len(species), 'NCBI assemblies')
        entries = []
        for name, request in zip(species, requests):
            entry = dict(scientificName=name, requestedAssembly=request, accession=None,
                         assembly=None, proteinFile=None, gffFile=None, error=None)
            try:
                accession, report = self._resolve(name, request)
                entry['accession'] = accession
                entry['assembly'] = self._assemblyName(report)
            except Exception as exc:
                entry['error'] = str(exc)
                self.warning('NCBI assembly resolution failed for {}: {}'.format(name, exc))
            entries.append(entry)
        self._writeManifest(entries)

    @staticmethod
    def _extractZip(archive, destination, accession=None):
        """Validate and stage one protein FASTA/GFF3 pair before replacing files."""
        os.makedirs(destination, exist_ok=True)
        with zipfile.ZipFile(archive) as bundle:
            members = {'protein': [], 'gff': []}
            for member in bundle.infolist():
                if member.is_dir() or not member.filename.startswith('ncbi_dataset/data/'):
                    continue
                kind = ('protein' if member.filename.endswith('/protein.faa') else
                        'gff' if member.filename.endswith('/genomic.gff') else None)
                if kind is None:
                    continue
                parts = PurePosixPath(member.filename).parts
                if len(parts) != 4 or '..' in parts or '\\' in member.filename:
                    raise RuntimeError('Unsafe ZIP member: {}'.format(member.filename))
                if accession and parts[2].upper() != accession.upper():
                    raise RuntimeError('Unexpected assembly in ZIP: {}'.format(parts[2]))
                filetype = (member.external_attr >> 16) & 0o170000
                if filetype not in (0, 0o100000):
                    raise RuntimeError('Unsupported ZIP member type: {}'.format(member.filename))
                members[kind].append(member)
            if len(members['protein']) != 1 or len(members['gff']) != 1:
                raise RuntimeError('Expected exactly one protein.faa and one genomic.gff in NCBI archive')
            if PurePosixPath(members['protein'][0].filename).parent != PurePosixPath(members['gff'][0].filename).parent:
                raise RuntimeError('Protein FASTA and GFF3 belong to different assemblies')
            with tempfile.TemporaryDirectory(prefix='.proteome-', dir=destination) as staging:
                staged = {}
                for kind, values in members.items():
                    path = os.path.join(staging, PurePosixPath(values[0].filename).name)
                    with bundle.open(values[0]) as source, open(path, 'wb') as target:
                        shutil.copyfileobj(source, target)
                    staged[kind] = path
                ProtDownloadProteome._countFasta(staged['protein'])
                if not os.path.getsize(staged['gff']):
                    raise RuntimeError('Empty genomic GFF3')
                protein = os.path.join(destination, 'protein.faa')
                gff = os.path.join(destination, 'genomic.gff')
                os.replace(staged['protein'], protein)
                os.replace(staged['gff'], gff)
                return protein, gff

    @staticmethod
    def _countFasta(path):
        """Count non-empty FASTA records, rejecting missing identifiers/sequences."""
        count, hasSequence = 0, False
        with open(path, encoding='utf-8') as handle:
            for line in handle:
                if not line.strip():
                    continue
                if line.startswith('>'):
                    if not line[1:].strip():
                        raise RuntimeError('Empty FASTA identifier')
                    if count and not hasSequence:
                        raise RuntimeError('Empty protein sequence in {}'.format(path))
                    count += 1
                    hasSequence = False
                else:
                    if not count:
                        raise RuntimeError('Expected a FASTA header in {}'.format(path))
                    hasSequence = True
        if not count:
            raise RuntimeError('Protein FASTA has no sequences: {}'.format(path))
        if not hasSequence:
            raise RuntimeError('Empty protein sequence in {}'.format(path))
        return count

    def downloadProteomesStep(self):
        entries = self._readManifest()
        for entry in entries:
            if entry['error']:
                continue
            accession = entry['accession']
            directory = self._getExtraPath('ncbi_{}'.format(accession))
            os.makedirs(directory, exist_ok=True)
            protein = os.path.join(directory, 'protein.faa')
            gff = os.path.join(directory, 'genomic.gff')
            try:
                if self.overwrite.get() or not (self.isNonemptyFile(protein) and self.isNonemptyFile(gff)):
                    archive = os.path.join(directory, 'ncbi_dataset.zip')
                    temporary = archive + '.part'
                    args = ('download genome accession {} --include protein,gff3 '
                            '--filename {} --no-progressbar').format(
                                shlex.quote(accession), shlex.quote(temporary))
                    try:
                        if os.path.exists(temporary):
                            os.remove(temporary)
                        self._datasets(args)
                        if not self.isNonemptyFile(temporary):
                            raise RuntimeError('NCBI Datasets did not produce an archive')
                        protein, gff = self._extractZip(temporary, directory, accession)
                        os.replace(temporary, archive)
                    finally:
                        if os.path.exists(temporary):
                            os.remove(temporary)
                if not self.isNonemptyFile(gff):
                    raise RuntimeError('Empty genomic GFF3')
                entry['proteinCount'] = self._countFasta(protein)
                entry['proteinFile'] = protein
                entry['gffFile'] = gff
                entry['error'] = None
            except Exception as exc:
                entry['proteinFile'] = None
                entry['gffFile'] = None
                entry['error'] = str(exc)
                self.warning('Proteome download failed for {} ({}): {}'.format(
                    entry['scientificName'], accession, exc))
            finally:
                self._writeManifest(entries)

    @staticmethod
    def _source(accession):
        """Report which NCBI database an assembly accession belongs to."""
        return {'GCF': 'RefSeq', 'GCA': 'GenBank'}.get(str(accession)[:3].upper())

    def _buildProteomes(self, entries):
        """Create one Proteome per downloaded organism, keeping its own files."""
        outputProteomes = SetOfProteomes().create(outputPath=self._getPath())
        outputProteomes.setObjLabel('NCBI proteomes ({} assemblies)'.format(len(entries)))
        try:
            for entry in entries:
                proteome = Proteome()
                proteome.setScientificName(entry['scientificName'])
                proteome.setAccession(entry['accession'])
                proteome.setAssembly(entry['assembly'])
                proteome.setSource(self._source(entry['accession']))
                proteome.setProteinFile(entry['proteinFile'])
                proteome.setGffFile(entry['gffFile'])
                proteome.setProteinCount(entry.get('proteinCount'))
                outputProteomes.append(proteome)
        except Exception:
            outputProteomes.close()
            raise
        return outputProteomes

    def createOutputStep(self):
        entries = self._readManifest()
        valid = [e for e in entries if not e['error'] and self.isNonemptyFile(e['proteinFile'])
                 and self.isNonemptyFile(e['gffFile'])]
        if not valid:
            raise RuntimeError('No complete proteomes were downloaded.')
        outputSequences = SetOfSequences().create(outputPath=self._getPath())
        mapping = self._getExtraPath('protein_provenance.tsv')
        temporary = mapping + '.part'
        try:
            with open(temporary, 'w', newline='', encoding='utf-8') as handle:
                writer = csv.writer(handle, delimiter='\t')
                writer.writerow(['assembly_accession', 'scientific_name', 'protein_id', 'fasta_header'])
                for entry in valid:
                    self._countFasta(entry['proteinFile'])
                    with open(entry['proteinFile'], encoding='utf-8') as fasta:
                        for line in fasta:
                            if line.startswith('>'):
                                header = line[1:].strip()
                                writer.writerow([entry['accession'], entry['scientificName'],
                                                 header.split()[0], header])
                    outputSequences.importFromFile(entry['proteinFile'], isAmino=True)
            if outputSequences.getSize() == 0:
                raise RuntimeError('No sequences were imported from NCBI FASTA files.')
            os.replace(temporary, mapping)
            outputSequences.setObjLabel('NCBI proteomes ({} assemblies)'.format(len(valid)))
            outputProteomes = self._buildProteomes(valid)
            self._defineOutputs(outputProteomes=outputProteomes, outputSequences=outputSequences)
        except Exception:
            outputSequences.close()
            raise
        finally:
            if os.path.exists(temporary):
                os.remove(temporary)

    def _validate(self):
        errors = []
        species = self._species()
        if self.speciesSelection.get() not in (self.SPECIES_COMMON, self.SPECIES_CUSTOM):
            errors.append('Select common or custom species.')
        if not species:
            errors.append('At least one species must be selected.')
        if self.speciesSelection.get() == self.SPECIES_COMMON:
            if any(name not in getCommonSpecies() for name in species):
                errors.append('Choose species using the wizard or use Custom species.')
        requests = self.splitParameterValues(self.ncbiAssemblies.get())
        if not requests:
            errors.append('NCBI assemblies cannot be empty.')
        elif species and len(requests) not in (1, len(species)):
            errors.append('Provide one assembly or one assembly per species.')
        for accession in requests:
            if accession.lower() != 'latest' and not self.ACCESSION_RE.fullmatch(accession):
                errors.append('Invalid NCBI accession: {}'.format(accession))
        return errors

    def _summary(self):
        try:
            entries = self._readManifest()
        except (OSError, ValueError):
            return ['No proteomes downloaded yet.']
        return ['{}: {}'.format(entry['scientificName'], entry['error'] or '{} ({} proteins)'.format(
            entry['accession'], entry.get('proteinCount', '?'))) for entry in entries]

    def _methods(self):
        if not hasattr(self, 'outputSequences'):
            return []
        return ['Annotated protein FASTA and GFF3 files were downloaded from versioned NCBI '
                'assemblies with NCBI Datasets. Protein identifiers were retained and their '
                'assembly provenance was recorded in protein_provenance.tsv.']
