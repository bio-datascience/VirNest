Examples
========

Below are two ways to run VirNest: by importing the Python functions directly, or via the command‐line interface.

Direct Python API
-----------------

.. code-block:: python

   from virnest import (
       compute_ProC,
       compute_presence_absence_matrix,
       compute_distance,
       compute_vOTU,
       run_virnest,
   )

   # 1. Protein clustering (compute_ProC)
   df_PC, tree_PC = compute_ProC(
       protein_protein_net="data/proteins.m8",
       mt=True,
       path_save_tree_p="results/pcs/tree",
       path_save_df_p="results/pcs/df",
       e_value=1e-5,
       bit_score=50,
       treshold_p=2,
       minimum_number_of_component=0,
   )

   # 2. Presence/absence matrix (compute_presence_absence_matrix)
   pa_dir = compute_presence_absence_matrix(
       path_to_df_proteins_vircontigs="data/contigs_proteins.csv.gz",
       mt=True,
       path_PCs=df_PC,
       path_PA="results/PA",
       levPA="lev0",
       levPA_T="lev_final",
       treshold_p=2,
       minimum_prot_inpcs=[2,3,4,5],
   )

   # 3. UniFrac distances (compute_distance)
   unifrac_dir = compute_distance(
       path_to_df_proteins_vircontigs="data/contigs_proteins.csv.gz",
       mt=True,
       path_PA=pa_dir,
       path_unifrac="results/unifrac",
       path_save_tree_p=tree_PC,
       path_biom="results/biom",
       threshold_p=0,
   )

   # 4. vOTU clustering (compute_vOTU)
   compute_vOTU(
       thresholds=[0.01, 0.05, 0.10],
       pathway_df_vir_hierarchy="results/vc/df",
       mt=True,
       pathway_trees_vir="results/vc/tree",
       path_unifrac=unifrac_dir,
       lev_VC="lev0",
       save=True,
       thresholds_values=[0.01,0.05,0.10],
       minimum_number=0,
       unweighted_C_VC=True,
       weighted_tree=True,
       multigraph=True,
   )

   # Or run the entire pipeline in one call:
   run_virnest(
       "data/proteins.m8",
       "data/contigs_proteins.csv.gz",
       thresholds=[0.01,0.05,0.10],
       mt=True,
       output_dir="results"
   )

Command-Line Interface
----------------------  

Assuming you have installed VirNest with its CLI entry point (`virnest`), you can also run:

.. code-block:: bash

   # Protein clustering
   $ virnest compute-pro-c \
       data/proteins.m8 \
       --mt \
       --path-save-tree-p results/pcs/tree \
       --path-save-df-p results/pcs/df \
       --e-value 1e-5 \
       --bit-score 50 \
       --treshold-p 2

   # Presence/absence matrix
   $ virnest compute-presence-absence-matrix \
       data/contigs_proteins.csv.gz \
       --mt \
       --path-pcs results/pcs/df \
       --path-pa results/PA \
       --levPA lev0 \
       --treshold-p 2 \
       --minimum-prot-inpcs 2 3 4 5

   # UniFrac distances
   $ virnest compute-distance \
       data/contigs_proteins.csv.gz \
       --mt \
       --path-pa results/PA \
       --path-unifrac results/unifrac \
       --path-save-tree-p results/pcs/tree \
       --path-biom results/biom \
       --threshold-p 0

   # vOTU clustering
   $ virnest compute-vOTU \
       --thresholds 0.01 0.05 0.10 \
       --pathway-df-vir-hierarchy results/vc/df \
       --mt \
       --pathway-trees-vir results/vc/tree \
       --path-unifrac results/unifrac \
       --lev-VC lev0 \
       --save

   # Full pipeline
   $ virnest run-virnest \
       data/proteins.m8 \
       data/contigs_proteins.csv.gz \
       --thresholds 0.01 0.05 0.10 \
       --mt \
       --output-dir results
