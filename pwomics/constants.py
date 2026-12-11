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

RNASEQ_DIC = {'name': 'rnaseq', 'version': '1.0', 'home': 'RNASEQ_HOME'}
FASTQC_DIC = {'name': 'fastqc','version': '0.12.1'}
FASTP_DIC = {'name': 'fastp','version': '0.24.0'}
STAR_DIC = {'name': 'star', 'version': '2.7.11b'}
HISAT2_DIC = {'name': 'hisat2', 'version': '2.2.1'}
SAMTOOLS_DIC = {'name': 'samtools','version': '1.20'}
BCFTOOLS_DIC = {'name': 'bcftools', 'version': '1.20'}
IGV_DIC = {'name': 'igv','version': '2.19.8'}
IGVTOOLS_DIC = {'name': 'igvtools', 'version': '2.17.3'}
NCBI_DATASETS_DIC = {'name': 'ncbi-datasets-cli', 'version': '18.33.1'}
PICARD_DIC = {'name': 'picard', 'version': '3.4.0'}
GATK_DIC = {'name': 'gatk4', 'version': '4.6.2.0'}
CUFFLINKS_DIC = {'name': 'cufflinks','version': '2.2.1','home': 'CUFFLINKS_HOME'}
VEP_DIC = {'name': 'ensembl-vep', 'version': '116.3'}
# Keeps CPython in the RNA-seq environment. Without it, installing ensembl-vep can
# switch Python to GraalPy, whose GraalVM Java has no font library: FastQC then
# fails to draw its plots and waits forever.
CPYTHON_PIN = '"python=3.10.*=*_cpython"'
PVACTOOLS_DIC = {'name': 'pvactools', 'version': '7.1.7', 'home': 'PVACTOOLS_HOME'}
# ---------------- Antimicrobial target workflow ----------------
# Membrane topology prediction. TMbed (Apache-2.0) is the default and needs no licence;
# DeepTMHMM can be run through BioLib, or locally with its academic licence.
TMBED_DIC = {'name': 'tmbed', 'version': '1.0.2', 'home': 'TMBED_HOME'}
TMBED_T5_MODEL = 'Rostlab/prot_t5_xl_half_uniref50-enc'
DEEPTMHMM_DIC = {'name': 'deeptmhmm', 'version': '1.0', 'home': 'DEEPTMHMM_HOME'}
# Folder of the academic DeepTMHMM package (the one holding predict.py), downloaded by the user.
DEEPTMHMM_PREDICTOR = 'DEEPTMHMM_PREDICTOR'
DEEPTMHMM_BIOLIB_APP = 'DTU/DeepTMHMM'

# Homology search, clustering and functional annotation of the candidate proteins.
AMRTARGETS_DIC = {'name': 'amrtargets', 'version': '1.0', 'home': 'AMRTARGETS_HOME'}
# BLAST 2.17 needs libzlib >= 1.3.1, which the diamond that eggNOG-mapper requires
# cannot use, so the newest BLAST that shares libzlib 1.2 with it is pinned.
BLAST_DIC = {'name': 'blast', 'version': '2.16.0'}
CDHIT_DIC = {'name': 'cd-hit', 'version': '4.8.1'}
# eggNOG-mapper pins diamond to >=2.0.11,<2.1, so the newest in that range is used.
DIAMOND_DIC = {'name': 'diamond', 'version': '2.0.15'}
EGGNOG_DIC = {'name': 'eggnog-mapper', 'version': '2.1.15'}
# Folder holding eggnog.db, eggnog_proteins.dmnd and eggnog.taxa.db (~50 GB). By default a
# folder of the Scipion software root, where the annotation protocol downloads it on demand.
EGGNOG_DATA_DIR = 'EGGNOG_DATA_DIR'
# eggNOG-mapper 2.1.15 reads the 5.0.2 database. Its own download_eggnog_data.py points at
# servers that are often down, so the files are fetched from the mirror the original used.
EGGNOG_DB_VERSION = '5.0.2'
EGGNOG_DB_URL = 'https://eggnog6.embl.de/download/emapperdb-{}'.format(EGGNOG_DB_VERSION)
# Downloaded name -> files it unpacks to.
EGGNOG_DB_FILES = {
    'eggnog.db.gz': ('eggnog.db',),
    'eggnog.taxa.tar.gz': ('eggnog.taxa.db', 'eggnog.taxa.db.traverse.pkl'),
    'eggnog_proteins.dmnd.gz': ('eggnog_proteins.dmnd',),
}
