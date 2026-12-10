=============
scipion-omics
=============

**scipion-omics** (package ``pwomics``) is the base Scipion plugin for genomics,
transcriptomics and proteomics workflows.

Current protocols
=================

- **Imports**: FASTQ files, reference genomes (local or downloaded), VCF files (local or downloaded).
- **Quality control**: fastp filtering with FastQC reports.
- **Alignment**: RNA-seq alignment (STAR / HISAT2) and Picard processing.
- **Expression**: Cufflinks transcript assembly and quantification.
- **Variants**: GATK HaplotypeCaller and Mutect2, bcftools isec, Ensembl VEP annotation and
  translation of variants to amino-acid changes, Arriba gene fusions and pVACseq neoantigens.
- **Antimicrobial targets**: download of NCBI proteomes and of the DEG essential gene
  database; plasmid, membrane topology (TMbed or DeepTMHMM), host non-homology and
  essentiality (BLASTP) and conservation (CD-HIT) filters; eggNOG-mapper functional
  annotation and prioritisation of the candidate targets.

These protocols were originally developed in
`scipion-chem <https://github.com/scipion-chem/scipion-chem>`_ and moved here so that
omics workflows can grow in their own plugin. scipion-omics does not depend on scipion-chem.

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
- ``arriba-2.5.1``: Arriba, kept apart because it cannot be solved with the RNA-seq tools.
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
