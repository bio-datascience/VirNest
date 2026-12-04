"""Run VirNest's four steps on a given network, as the paper's script does."""
import sys
from virnest.run_virnest import (compute_protein_clusters, compute_presence_absence,
                                 compute_distance, compute_votu)
from virnest.utils.config import set_output_dir
from virnest.utils.virnest_shared_utils import should_use_weighted_unifrac, should_use_count_matrix

network, mapping, out_dir, mode = sys.argv[1:5]
multigraph = mode == "mg"
threshold = [0.1] if multigraph else [0.8]
distance = "unifrac_unweighted"
set_output_dir(out_dir)
pc_df, pc_tree = compute_protein_clusters(network, multigraph, 1e-5, 50, 2, 10, 42, distance)
pa = compute_presence_absence(mapping, multigraph, pc_df, 2, distance, [2])
dist = compute_distance(mapping, multigraph, pa, pc_tree, 2, distance,
                        should_use_weighted_unifrac(distance), should_use_count_matrix(distance))
compute_votu(threshold, multigraph, dist, distance)
