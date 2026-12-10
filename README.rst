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
  translation of variants to amino-acid changes.

These protocols were originally developed in
`scipion-chem <https://github.com/scipion-chem/scipion-chem>`_ and moved here
(from branch ``lpl_mutations``, commit ``8835acb``) so that omics workflows can grow in their own plugin.

Installation
============

Scipion 3 must be installed first. Then:

.. code-block:: bash

    scipion3 installp -p scipion-omics

Developer version:

.. code-block:: bash

    git clone https://github.com/scipion-omics/scipion-omics.git
    scipion3 installp -p /path/to/scipion-omics --devel

The plugin installs two conda environments: ``rnaseq-1.0`` (FastQC, fastp, STAR, HISAT2,
samtools, Picard, GATK4, bcftools, Ensembl VEP, IGV, NCBI datasets) and
``cufflinks-2.2.1``.

Tests
=====

.. code-block:: bash

    scipion3 tests pwomics.tests
