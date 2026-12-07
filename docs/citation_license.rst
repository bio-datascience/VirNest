Citation and license
====================

Citing VirNest
--------------

If you use VirNest, please cite the article and the VirNest version you used
(``virnest version``):

   Pugno D., Ru J., Deng L., Müller C. L. Learning nested protein and virus
   representations from viral metagenomic data with VirNest. Submitted to *BMC
   Bioinformatics*. DOI to be added.

The repository contains a ``CITATION.cff`` file with the same information.
Every VirNest release is archived on Zenodo with its own DOI; all versions:
https://doi.org/10.5281/zenodo.20717678. The manuscript's results were computed
with VirNest 0.1.0 (https://doi.org/10.5281/zenodo.20717679).

Please also cite the tools that VirNest runs:

* Prodigal: Hyatt D. et al. (2010) *BMC Bioinformatics* 11:119.
* MMseqs2: Steinegger M., Söding J. (2017) *Nature Biotechnology* 35:1026-1028.
* graph-tool and the nested stochastic block model: Peixoto T. P. (2014)
  *Physical Review X* 4:011047; graph-tool, https://graph-tool.skewed.de.
* UniFrac: Lozupone C., Knight R. (2005) *Applied and Environmental
  Microbiology* 71:8228-8235.
* vConTACT2, if you use its protein network or the RefSeq reference files:
  Bin Jang H. et al. (2019) *Nature Biotechnology* 37:632-639.

Data used in the examples
-------------------------

Examples 2 and 3 use contigs of the IBD virome of Norman J. M. et al. (2015)
Disease-specific alterations in the enteric virome in inflammatory bowel
disease. *Cell* 160:447-460; public data ENA PRJEB7772. The contigs were
assembled and classified as viral with ViroProfiler.

License
-------

VirNest is free software, distributed under the GNU General Public License,
version 3 (GPL-3.0). See the ``LICENSE`` file of the repository.
