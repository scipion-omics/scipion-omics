=============
scipion-omics
=============

**scipion-omics** (package ``pwomics``) is the base Scipion plugin for genomics,
transcriptomics and proteomics workflows.

Current protocols
=================

The protocol menu is grouped by omics field.

Transcriptomics
---------------

- **Imports**: FASTQ files, reference genomes (local or downloaded), VCF files (local or downloaded),
  Ensembl VEP caches (local folder/archive or downloaded).
- **Quality control**: fastp filtering with FastQC reports.
- **Alignment**: RNA-seq alignment (STAR / HISAT2) and Picard processing.
- **Expression**: Cufflinks transcript assembly and quantification, and Cuffdiff comparison of
  two samples.
- **Variants**: GATK preparation of RNA-seq alignments (SplitNCigarReads and base quality
  recalibration), Mutect2 somatic calling (tumor-only or tumor-normal), bcftools isec,
  Ensembl VEP annotation, translation of variants to amino-acid changes and pVACseq neoantigens.

Proteomics
----------

- **Antimicrobial targets**: download of NCBI proteomes and of the DEG essential gene
  database; plasmid, membrane topology (TMbed or DeepTMHMM), host non-homology and
  essentiality (BLASTP) and conservation (CD-HIT) filters; eggNOG-mapper functional
  annotation and prioritisation of the candidate targets.

Installation
============

Scipion 3 must be installed first. Then:

.. code-block:: bash

    scipion3 installp -p scipion-omics

Developer version:

.. code-block:: bash

    git clone https://github.com/scipion-omics/scipion-omics.git
    scipion3 installp -p /path/to/scipion-omics --devel

The plugin installs these conda environments:

- ``rnaseq-1.0``: FastQC, fastp, STAR, HISAT2, samtools, Picard, GATK4, bcftools,
  Ensembl VEP, IGV and NCBI datasets.
- ``cufflinks-2.2.1``: Cufflinks.
- ``pvactools-7.1.7``: pVACtools (about 9 GB, it brings TensorFlow and MHCflurry).
- ``tmbed-1.0.2``: TMbed and its ProtT5 encoder (2.25 GB), the default membrane topology
  predictor. It needs no licence.
- ``amrtargets-1.0``: BLAST+, CD-HIT, DIAMOND and eggNOG-mapper.
- ``deeptmhmm-1.0`` (optional, not installed by default): environment for the licensed
  DeepTMHMM package.

Configuration variables:

- ``EGGNOG_DATA_DIR``: folder of the eggNOG database (about 50 GB). By default a folder of the
  Scipion software root, where the eggNOG-mapper protocol downloads it on first use.
- ``DEEPTMHMM_PREDICTOR``: folder of the academic DeepTMHMM package (the one holding
  ``predict.py``). Only needed to run DeepTMHMM locally; it must be downloaded from DTU
  Health Tech.

Tests
=====

.. code-block:: bash

    scipion3 tests pwomics.tests
