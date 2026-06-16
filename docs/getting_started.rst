Getting Started
===============

Installation
------------

First, clone the repository and install VirNest and its dependencies.

.. code-block:: bash

   # Clone the repo
   git git@github.com:gnopuz83/Virnest_package_analysis.git
   cd VirNest

   # (Optional) Create a conda environment
   conda env create -f environment_virnest.yml
   conda activate VirnestEnvironment

   # Or install via pip into your current environment
   pip install -r environment_virnest.yml  # if you convert YAML to requirements.txt
   pip install -e .

Dependencies
------------

VirNest relies on:

- Python >= 3.10  
- graph-tool  
- biopython  
- numpy, pandas, scipy  
- unifrac

External dependencies
MMseqs2
Foldseek
Prodigal

Quickstart Example
------------------

Assuming you have:

data/input/Protein_protein_sequence_similarity_network.m8 
data/input/Presence_absence_proteins_contigs.csv.gz


You can run the full pipeline in one command:

.. code-block:: bash

   python Virnest/VirNest_CL.py run-all \
     data/input/Protein_protein_sequence_similarity_network.m8 \
     data/input/Presence_absence_proteins_contigs.csv.gz \
     0.8 \
     --output-dir data/output_virnest

All intermediate and final results will be stored under `data/output_virnest/`.


