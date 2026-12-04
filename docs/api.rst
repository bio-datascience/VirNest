Python API
==========

The command-line interface calls the functions below; they can also be called
from Python scripts and notebooks. Results are written to files in the output
folder, exactly as with the command line (see :doc:`outputs`).

* ``virnest run-pipeline`` calls :func:`~virnest.run_virnest.run_virnest`.
* ``virnest run-network`` calls :func:`~virnest.utils.config.set_output_dir`
  and then the four step functions
  :func:`~virnest.run_virnest.compute_protein_clusters`,
  :func:`~virnest.run_virnest.compute_presence_absence`,
  :func:`~virnest.run_virnest.compute_distance` and
  :func:`~virnest.run_virnest.compute_votu`; :doc:`tutorial_virnest` shows the
  calls.

Unlike the command line, the Python functions do not check parameter values
before they start, and they do not refuse a non-empty output folder.
:func:`~virnest.run_virnest.run_virnest` re-uses (skips) steps whose results
already exist in the output folder. Use a new output folder for every run.

Arguments named ``protein_threshold``, ``protein_network_threshold`` and
``min_protein_thresholds`` have no effect (see :doc:`parameters`).

Full pipeline
-------------

.. autofunction:: virnest.run_virnest.run_virnest

:func:`~virnest.run_virnest.run_virnest_custom` runs the four clustering steps
on the protein network and mapping that an earlier ``run-pipeline`` run left in
``intermediate/`` of the output folder given as ``output_dir`` (it does not run
Prodigal or MMseqs2).

.. autofunction:: virnest.run_virnest.run_virnest_custom

Pipeline steps
--------------

.. autofunction:: virnest.utils.config.set_output_dir

.. autofunction:: virnest.run_virnest.compute_protein_clusters

.. autofunction:: virnest.run_virnest.compute_presence_absence

.. autofunction:: virnest.run_virnest.compute_distance

.. autofunction:: virnest.run_virnest.compute_votu
