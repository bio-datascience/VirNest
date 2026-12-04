"""
VirNest Core Module
===================

Core implementation of the VirNest viral genome clustering pipeline.

This module contains the main classes and algorithms for:
    - Network construction from protein similarity data
    - Hierarchical clustering using stochastic block models
    - Phylogenetic tree construction and consensus methods
    - Distance calculation (UniFrac, Jaccard, Cosine)
    - Viral operational taxonomic unit (vOTU) clustering
    - Abundance estimation and sensitivity analysis

Main Classes:
    Construct_Network: Build networks from protein or viral similarity data
    Network_clustering: Perform hierarchical clustering using graph-tool
    Contruct_tree: Generate phylogenetic trees from clustering results
    Distance_calculation: Calculate various distance metrics between genomes
    Construct_VC: Create viral clusters (vOTUs) from distance matrices
    Abundance: Estimate viral abundances in metagenomic samples
    Sensitivity: Perform sensitivity analysis on clustering parameters

Dependencies:
    - graph-tool: For network analysis and stochastic block modeling
    - NetworkX: For basic graph operations
    - scikit-bio: For UniFrac distance calculations
    - BioPython: For phylogenetic tree handling
    - pandas/numpy: For data manipulation

References:
    - Peixoto, T. P. (2014). Hierarchical block structures and high-resolution model selection in large networks.
    - Lozupone, C., & Knight, R. (2005). UniFrac: a new phylogenetic method for comparing microbial communities.

"""

import os
from pathlib import Path
import time
import copy
from collections import Counter, defaultdict
from typing import Tuple, List
from virnest.utils.virnest_shared_utils import sorted_listdir
from io import StringIO

# Scientific computing
import numpy as np
import pandas as pd
import scipy
from scipy import stats
from scipy.spatial.distance import pdist, squareform

# Network analysis
import networkx as nx
from graph_tool.all import *
import graph_tool as gt

# Phylogenetics and bioinformatics
import biom
from biom import load_table
from skbio import TreeNode
from skbio.diversity.beta import unweighted_unifrac
import unifrac
from Bio import Phylo
from Bio.Phylo import Consensus

# Visualization
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# +

class Construct_Network:
    """
    Network construction from similarity data.
    
    This class builds NetworkX graph objects from similarity data, either protein-protein
    similarity networks or viral genome distance matrices. The resulting networks are used
    for downstream clustering and analysis.
    
    Parameters:
        dataset (pandas.DataFrame): Similarity data with pairwise relationships
        treshold (int, optional): Minimum threshold for network connections. Default is 0.
        min_prot_per_component (int, optional): Minimum proteins per connected component. Default is 0.
        
    Attributes:
        dataset: Input similarity data
        treshold: Connection threshold
        min_prot_per_component: Minimum component size
        
    Methods:
        create_Protein_network(): Build protein similarity network
        create_Virus_network(): Build viral genome similarity network
        
    Example:
        >>> # Create protein network from similarity data
        >>> constructor = Construct_Network(protein_data, treshold=2)
        >>> constructor.create_Protein_network()
        
    Note:
        Input data should be in standard similarity format (e.g., BLAST m8 format)
        with columns for query, target, and similarity metrics.
    """
    
    def __init__(self, dataset, treshold=0, min_prot_per_component = 0):
        self.dataset = dataset
        self.treshold = treshold
        self.min_prot_per_component = min_prot_per_component
           
    def add_nodes_to_the_net_nx_object(self,dataset):       
        """
        Add nodes to NetworkX graph object from interaction dataset.
        
        Parses interaction names in format 'node1 (interacts with) node2' and creates
        nodes for each unique identifier in the network.
        
        :param dataset: DataFrame containing interaction data with 'name' column
        :type dataset: pandas.DataFrame
        :return: NetworkX graph with nodes added
        :rtype: networkx.Graph
        """
        #add the node in the network
        G_virus_network = nx.Graph()

        virus = []
        for ed in dataset['name']:
            value1 = ed.split(' (interacts with) ')
            v1 = value1[0]
            v2 = value1[1]
            virus.append(v1)
            virus.append(v2)

        # Sorted so the node order (and graph-tool's vertex numbering) does not
        # depend on Python's per-process string hashing.
        for vir in sorted(set(virus)):
            G_virus_network.add_node(vir)

        return(G_virus_network)
    
    def add_edges_to_the_net_nx_object(self, dataset, G_virus_network):
        """
        Add weighted edges to NetworkX graph object.
        
        Creates edges between nodes with weights from similarity scores. Higher weight
        values indicate closer relationships between viral genomes or proteins.
        
        :param dataset: DataFrame containing interaction data and weights
        :type dataset: pandas.DataFrame
        :param G_virus_network: NetworkX graph to add edges to
        :type G_virus_network: networkx.Graph
        :return: NetworkX graph with edges and weights added
        :rtype: networkx.Graph
        """       
        # Check if dataset is empty
        if dataset.empty or len(dataset[dataset.columns[0]]) == 0:
            return G_virus_network

        for ed,we in zip(dataset['name'], dataset[dataset.columns[0]]):
            value1 = ed.split(' (interacts with) ')
            v1 = value1[0]
            v2 = value1[1]
            G_virus_network.add_edge(v1, v2)
            G_virus_network[v1][v2]['weight'] = we

        return(G_virus_network)
    
    def Network_MG_MG(self,dataset):
        """
        Create MultiGraph network for handling multiple edges between nodes.
        
        Constructs a NetworkX MultiGraph to handle cases where multiple similarity
        relationships exist between the same pair of nodes, common in metagenomic
        protein similarity networks.
        
        :param dataset: DataFrame containing interaction data and weights
        :type dataset: pandas.DataFrame
        :return: NetworkX MultiGraph with multiple edges supported
        :rtype: networkx.MultiGraph
        """
        # Add the node in the network
        G_virus_network_values = []
        G_virus_network = nx.MultiGraph()

        tot_edge = 1
        for ed,we in zip(dataset['name'], dataset[dataset.columns[0]]):
            value1 = ed.split(' (interacts with) ')
            v1 = value1[0]
            v2 = value1[1]
            G_virus_network_values.append((v1, v2, {"weight":we, "key":tot_edge}))
            tot_edge+=1

        G_virus_network.add_edges_from(G_virus_network_values)
        return(G_virus_network)
    
    def create_df_net(self, DF):
        """
        Create network dataframe from BLAST-like similarity results.
        
        Processes BLAST m8 format similarity data to create network edge list
        suitable for network construction. Uses bit scores as similarity weights.
        
        :param DF: BLAST similarity results with query, target, and bit score columns
        :type DF: pandas.DataFrame
        :return: Processed dataframe with interaction names and similarity values
        :rtype: pandas.DataFrame
        """
        start = time.time()

        # Sort the hits so the network does not depend on MMseqs2's output order,
        # which varies between multithreaded runs.
        DF = DF.sort_values(["Query accession", "Target accession", "Bit score"],
                            kind="mergesort").reset_index(drop=True)

        name = []
        value = []
        eval1 = DF["Bit score"].tolist()
        protein_name1 = DF["Query accession"].tolist()
        protein_name2 = DF["Target accession"].tolist()

        C = 0
        for i in range(len(DF)):
            P1 = protein_name1[i]
            P2 = protein_name2[i]
            if P1==P2:
                pass # Skip self-hits
            else:
                T1 = P1 + " (interacts with) "+P2
                name.append(T1)
                value.append(eval1[i])

            if C % 10000==0:
                pass # Progress tracking placeholder
            C+=1
            
        DF_fin = pd.DataFrame(value, columns = ["Column 3"])
        DF_fin["name1"] = name
        DF_fin["name"] = name
        
        return(DF_fin)   
    
    def get_all_the_component(self, network, treshold = 100):
        """
        Analyze connected components in the network by size distribution.
        
        Identifies and categorizes connected components based on size thresholds,
        providing statistics on component distribution and identifying the largest
        connected component for downstream analysis.
        
        :param network: NetworkX graph to analyze
        :type network: networkx.Graph
        :param treshold: Minimum size threshold for component classification
        :type treshold: int
        :return: Dictionary containing component analysis results
        :rtype: dict
        """
        greater_1000 = []
        lower_1000 = []
        tot = []

        for sub in nx.connected_components(network):
            if len(sub)>=treshold:
                greater_1000.append(sub)
                tot.append(len(sub))
            else:
                lower_1000.append((sub))
                tot.append(len(sub))

        M = 0
        ind = 0
        summs = 0
        index = 0
        
        for j in greater_1000:
            summs+=len(j)
            if len(j)>M:
                M=len(j)
                index = ind
            else:
                pass
            ind+=1

        if greater_1000:
            print('Largest connected component nodes: ', len(greater_1000[index]))
        else:
            print('Largest connected component nodes: 0 (no components found)')
        print('Average nodes of the components: ', np.round(np.mean(tot), 3))
        print('Number of components: ', len(tot))
        print(f"Number of components with greater than {treshold} nodes: ", len(greater_1000), f" with a total of {summs} nodes")
        print("")

        res = {"greater_1000":greater_1000, "lower_1000":lower_1000, "index_LCC":index}
        return(res)
    
    
    def construct_the_proteins_in_viral_contigs(self, merged_DF):
        """
        Map proteins to viral contigs and clustering results.
        
        Creates mapping between individual proteins, their parent viral contigs,
        and their assigned protein clusters from hierarchical clustering results.
        
        :param merged_DF: DataFrame with protein-contig mapping and cluster assignments
        :type merged_DF: pandas.DataFrame
        :return: Dictionary containing protein and cluster mappings
        :rtype: dict
        """
        res_contigs = {}
        res_nSBM = {}

        for i in merged_DF["contig_id"].unique():
            sub = merged_DF[merged_DF["contig_id"]==i]
            res_contigs[i] = sub.index.tolist()
            res_nSBM[i] = sub["lev0"].unique().tolist()
        
        res = {"res_proteins":res_contigs, 
               "res_nSBM": res_nSBM, 
               "number_of_clusters":len(merged_DF["lev0"].unique()), 
               "clusters":list(merged_DF["lev0"].unique())}
        
        return(res)

    
    def create_Protein_network(self):
        """
        Create protein similarity network from BLAST results.
        
        Main method to construct protein similarity networks from BLAST-like similarity
        data. Processes raw similarity data, builds NetworkX graph, and analyzes
        connected components for downstream clustering analysis.
        """
        self.DF_for_network = self.create_df_net(self.dataset)
        network_netorkx = self.add_nodes_to_the_net_nx_object(self.DF_for_network)
        self.Network_networkx = self.add_edges_to_the_net_nx_object(self.DF_for_network, network_netorkx)
        self.ALL_networks = self.get_all_the_component(self.Network_networkx, self.treshold)
        
    
    def create_network_from_Vcontactv2(self, DF, min_prot_per_component = 0):
        """
        Create network from vContact2 clustering results.
        
        Constructs networks from pre-computed viral clustering results, typically
        from vContact2 or similar viral classification tools.
        
        :param DF: DataFrame containing vContact2 clustering results
        :type DF: pandas.DataFrame
        :param min_prot_per_component: Minimum proteins per component threshold
        :type min_prot_per_component: int
        :return: Tuple of network analysis results and NetworkX graph
        :rtype: tuple
        """
        G_network_IBD_VC1 = self.add_nodes_to_the_net_nx_object(DF)
        G_network_IBD_VC1 = self.add_edges_to_the_net_nx_object(DF, G_network_IBD_VC1)
        res_net_IBD_VC1 = self.get_all_the_component(G_network_IBD_VC1, min_prot_per_component)
        
        return(res_net_IBD_VC1, G_network_IBD_VC1)
    
    
    def create_network_from_unifrac_distance(self, UNI_dist, threshold = 0.65, min_prot_per_component = 0):
        """
        Create network from UniFrac distance matrix.
        
        Constructs similarity networks from UniFrac phylogenetic distance matrices
        by applying distance thresholds to create edges between similar viral genomes.
        
        :param UNI_dist: UniFrac distance matrix between viral genomes
        :type UNI_dist: pandas.DataFrame
        :param threshold: Distance threshold for edge creation, default 0.65
        :type threshold: float
        :param min_prot_per_component: Minimum proteins per component threshold
        :type min_prot_per_component: int
        :return: Tuple of network analysis results and NetworkX graph
        :rtype: tuple
        """
        threshold1 = threshold
        
        Res_th_IBD = np.where(np.array(UNI_dist)<threshold1)
        
        if len(Res_th_IBD[0]) == 0:
            pass  # No edges found
        
        cols = UNI_dist.columns
        interactions_c_c = []
        strength = []
        start = time.time()

        for i in range(len(Res_th_IBD[0])):
            if i % 10000 == 0:
                pass # Progress tracking placeholder

            name2 = cols[Res_th_IBD[0][i]]+" (interacts with) "+cols[Res_th_IBD[1][i]]
            interactions_c_c.append(name2)
            strength.append(1-UNI_dist.loc[cols[Res_th_IBD[0][i]],cols[Res_th_IBD[1][i]]])

        Df_VC2 = pd.DataFrame(strength, columns=["Column 3"])
        Df_VC2["name1"] = interactions_c_c
        Df_VC2["name"] = interactions_c_c

        if not Df_VC2.empty:
            G_network_IBD_VC1 = self.add_nodes_to_the_net_nx_object(Df_VC2)
            G_network_IBD_VC1 = self.add_edges_to_the_net_nx_object(Df_VC2, G_network_IBD_VC1)
            res_net_IBD_VC1 = self.get_all_the_component(G_network_IBD_VC1, min_prot_per_component)
        else:
            res_net_IBD_VC1 = []
            G_network_IBD_VC1 = nx.Graph()

        return(res_net_IBD_VC1, G_network_IBD_VC1)
    
    
    def create_network_from_unifrac_distance_MG(self, UNI_dist_s, threshold = 0.65, min_prot_per_component = 0, multigraph = True):
        """
        Create network from multiple UniFrac distance matrices for metagenomic analysis.
        
        Handles multiple distance matrices simultaneously, typically from different
        samples or conditions in metagenomic studies. Supports both regular graphs
        and multigraphs for complex similarity relationships.
        
        :param UNI_dist_s: List of UniFrac distance matrices
        :type UNI_dist_s: list
        :param threshold: Distance threshold for edge creation, default 0.65
        :type threshold: float
        :param min_prot_per_component: Minimum proteins per component threshold
        :type min_prot_per_component: int
        :param multigraph: Whether to create MultiGraph for multiple edges
        :type multigraph: bool
        :return: Tuple of network analysis results and NetworkX graph
        :rtype: tuple
        """
        interactions_c_c = []
        strength = []
        
        for UNI_dist in UNI_dist_s:
            # if (UNI_dist.shape[0]<1000) & (threshold>0.2):
            #     threshold1 = 0.2
            # else:
            threshold1 = threshold
            
            Res_th_IBD = np.where(np.array(UNI_dist)<threshold1)
            cols = UNI_dist.columns
            start = time.time()
            for i in range(len(Res_th_IBD[0])):
                if i % 10000 == 0:
                    pass # Progress tracking placeholder

                name2 = cols[Res_th_IBD[0][i]]+" (interacts with) "+cols[Res_th_IBD[1][i]]
                interactions_c_c.append(name2)
                strength.append(1-UNI_dist.loc[cols[Res_th_IBD[0][i]],cols[Res_th_IBD[1][i]]])


        Df_VC2 = pd.DataFrame(strength, columns=["Column 3"])
        Df_VC2["name1"] = interactions_c_c
        Df_VC2["name"] = interactions_c_c
        
        print("Total edges: ", len(interactions_c_c))

        if multigraph:
            G_network_IBD_VC1 = self.Network_MG_MG(Df_VC2)
            res_net_IBD_VC1 = self.get_all_the_component(G_network_IBD_VC1, min_prot_per_component)
            return(res_net_IBD_VC1, G_network_IBD_VC1)
        else:
            G_network_IBD_VC1 = self.add_nodes_to_the_net_nx_object(Df_VC2)
            G_network_IBD_VC1 = self.add_edges_to_the_net_nx_object(Df_VC2, G_network_IBD_VC1)
            res_net_IBD_VC1 = self.get_all_the_component(G_network_IBD_VC1, min_prot_per_component)
            return(res_net_IBD_VC1, G_network_IBD_VC1)
    
    
    def Unifrac_network(self):
        """
        Create network specifically from UniFrac distance data.
        
        Wrapper method for creating networks from UniFrac phylogenetic distances,
        commonly used in microbial community analysis and viral metagenomics.
        """
        self.ALL_networks, self.Network_networkx = self.create_network_from_unifrac_distance(
            self.dataset, self.threshold, self.min_prot_per_component)


# -

class Network_clustering:
    """
    Hierarchical clustering of networks using stochastic block models.
    
    Performs advanced network clustering using graph-tool's stochastic block model
    algorithms to identify hierarchical community structure in protein or viral networks.
    
    Args:
        result_of_Construct_Network: Network object from Construct_Network class
        align_same_level (bool): Whether to align nodes at same hierarchy level
        unweighted (bool): Whether to treat network as unweighted
        seed_ (int): Random seed for reproducible clustering
        distribution_type (str): Type of degree distribution model
    """
    
    def __init__(self, result_of_Construct_Network, align_same_level = True, unweighted = False, seed_ = 42, distribution_type = "real-exponential"):
        
        self.result_of_Construct_Network = result_of_Construct_Network
        self.seed_ = seed_
        self.distribution_type = distribution_type
        self.align_same_level = align_same_level
        self.unweighted = unweighted
        
    def get_networks(self, out_res_net_protein, Net_nx, align_same_level = True, unweighted = True):

        out = out_res_net_protein["greater_1000"]

        trees = []
        res_mock_proteins = None  # Initialize to handle empty case

        for i in out:

            G_network = self.ordered_subgraph(Net_nx, i)
            #store all the nodes in the network:
            Net_nx_node = G_network.nodes()

            nets_mock_protein = self.create_GT(G_network)
            res_mock_proteins = self.nSBM_GT_res_hierarchy(nets_mock_protein, unweighted=unweighted, seed_=self.seed_)
            if unweighted:
                HIER = "hierarchy_unweighted"
            else:
                HIER = "hierarchy_weighted"
            trees.append(res_mock_proteins[HIER])


        res = {"Res_nSBM":res_mock_proteins, "trees":trees}
        return(res)
    
    def get_networks_MG(self, out_res_net_protein, Net_nx, align_same_level = True, unweighted = True):

        out = out_res_net_protein["greater_1000"]

        trees = []
        res_mock_proteins = None  # Initialize to handle empty case

        for i in out:

            G_network = self.ordered_subgraph(Net_nx, i)
            #store all the nodes in the network:
            Net_nx_node = G_network.nodes()

            nets_mock_protein = self.create_GT_MG(G_network)
            res_mock_proteins = self.nSBM_GT_res_hierarchy(nets_mock_protein, unweighted=unweighted, seed_=self.seed_)
            if unweighted:
                HIER = "hierarchy_unweighted"
            else:
                HIER = "hierarchy_weighted"
            trees.append(res_mock_proteins[HIER])


        res = {"Res_nSBM":res_mock_proteins, "trees":trees}
        return(res)
    
    
    @staticmethod
    def ordered_subgraph(network, nodes):
        """
        Induced subgraph with its nodes and edges in sorted order.

        networkx subgraph views iterate a small node set in hash order, which
        changes between Python processes; graph-tool's vertex numbering and edge
        order, and so the nSBM fit, would follow it.
        """
        view = network.subgraph(nodes)
        ordered = network.__class__()
        ordered.add_nodes_from(sorted(view.nodes(data=True), key=lambda n: n[0]))
        ordered.add_edges_from(sorted(
            ((min(u, v), max(u, v), d) for u, v, d in view.edges(data=True)),
            key=lambda e: (e[0], e[1]),
        ))
        return ordered

    def create_GT(self, net_nx):
        
        encode_nodes = self.encode(net_nx)
        decode_nodes = self.decode(encode_nodes)
        
        
        GT_unweighted = gt.Graph(directed = False)

        #print("... construct the gt unweighted network")
        #unweighted graph
        for node1, node2 in net_nx.edges():
            GT_unweighted.add_edge(encode_nodes[node1], encode_nodes[node2])

        #print("... construct the gt weighted network")
        #weighted graph
        GT_weighted = gt.Graph(directed = False)
        weights5 = GT_weighted.new_edge_property("double")
        for node1, node2 in net_nx.edges():
            edge = GT_weighted.add_edge(encode_nodes[node1], encode_nodes[node2])
            weights5[edge] = net_nx.get_edge_data(node1,node2)['weight']

        GT_weighted.edge_properties["weight"] = weights5
        weights = [i for i in weights5]
        #print("number_of edges C GT: ",len(weights))
        res = {"unweighted_net":GT_unweighted, "weighted_net":GT_weighted, "weights":weights, 
        "encode":encode_nodes, "decode":decode_nodes}
        return(res)
    
    
    
    def create_GT_MG(self, net_nx):
        
        encode_nodes = self.encode(net_nx)
        decode_nodes = self.decode(encode_nodes)
        
        
        GT_unweighted = gt.Graph(directed = False)

        #print("... construct the gt unweighted network")
        #unweighted graph
        
        tot_edges = 0
        for node1, node2 in net_nx.edges():
            GT_unweighted.add_edge(encode_nodes[node1], encode_nodes[node2])
            tot_edges+=1

        #print("... construct the gt weighted network")
        
        #weighted graph
        GT_weighted = gt.Graph(directed = False)
        weights5 = GT_weighted.new_edge_property("double")
        
        #used = []
        
        #for node1, node2 in net_nx.edges():
            
        #    for edges in net_nx.get_edge_data(node1, node2):
        #        if net_nx.get_edge_data(node1, node2)[edges]["key"] in used:
        #            pass
        #        else:
        #            we = net_nx.get_edge_data(node1, node2)[edges]["weight"]
        #            used.append(net_nx.get_edge_data(node1, node2)[edges]["key"])
        #            edge = GT_weighted.add_edge(encode_nodes[node1], encode_nodes[node2])
        #            weights5[edge] = we
        #    print("len used: ", len(used))
            

        #print("edges: ", tot_edges)
        #GT_weighted.edge_properties["weight"] = weights5
        #weights = [i for i in weights5]
        #print("number_of edges C GT: ",len(weights))
        #res = {"unweighted_net":GT_unweighted, "weighted_net":GT_weighted, "weights":weights, 
        #"encode":encode_nodes, "decode":decode_nodes}
        
        res = {"unweighted_net":GT_unweighted,"encode":encode_nodes, "decode":decode_nodes}
        return(res)
    
    

    def nSBM_GT_res_hierarchy(self, nets_obj, seed_ = 42, distribution_type = "real-exponential", unweighted = False):
        
        
        
        # Unweighted nSBM
        if unweighted:
            #print("... unweighted gt nSBM")
            gt.seed_rng(seed_)
            state_dc_unweighted = minimize_nested_blockmodel_dl(nets_obj["unweighted_net"], state_args=dict(deg_corr=True))
            #df_comparison_unweighted = net_an.get_lev_for_net(state_dc_unweighted, nets_obj["decode"],data_lineage_comp, virus_used = virus_used)
            df_comparison_unweighted = self.state_to_df(state_dc_unweighted, nets_obj["unweighted_net"], nets_obj["decode"])
            res = {"state_unweighted":state_dc_unweighted, "hierarchy_unweighted":df_comparison_unweighted}
        else:
            #print("... weighted gt nSBM")
            gt.seed_rng(seed_)
            state_weighted = minimize_nested_blockmodel_dl(nets_obj["weighted_net"], state_args=dict(recs=[nets_obj["weighted_net"].ep.weight],
                                                                rec_types=[distribution_type],deg_corr=True))
            #df_comparison_Weighted = net_an.get_lev_for_net(state_weighted, nets_obj["decode"],data_lineage_comp, virus_used = virus_used)
            df_comparison_Weighted = self.state_to_df(state_weighted, nets_obj["weighted_net"], nets_obj["decode"])
            res = {"state_weighted":state_weighted, "hierarchy_weighted":df_comparison_Weighted}
            #res = {"state_unweighted":state_dc_unweighted, "state_weighted":state_weighted, "hierarchy_unweighted":df_comparison_unweighted,
        #"hierarchy_weighted":df_comparison_Weighted}


        return(res)
    
    def encode(self, network_X):
        
        encode = {}
        count = 0
        for i in network_X.nodes():
            encode[i] = count
            count+=1
        return(encode)

    
    def decode(self, dict_encode):
        
        decode = {}
        for i,j in dict_encode.items():
            decode[j] = i
        return(decode)
    
    
    def state_to_df(self, nested_state, graph, decode_):
        levels = nested_state.get_levels()

        nodes = []
        for i in graph.vertices():
            nodes.append(decode_[i])

        empty = 0
        for lev in levels:
            membership = []
            for i in lev.get_blocks():
                membership.append(i)
            if len(set(membership))==1:
                break
            else:
                empty+=1

        df = pd.DataFrame(nodes, columns=["index"])

        dict_lev = defaultdict(list)

        if empty==0:
            empty=1

        for i in range(len(nodes)):
            val = "noval"
            for j in range(empty):
                if val == "noval" and j ==0:
                    val = levels[j].get_blocks()[i]
                else:
                    val = levels[j].get_blocks()[val]
                dict_lev["lev"+str(j)].append(val)

        df = pd.DataFrame(dict_lev)
        df.index = nodes

        return(df)
    
    def get_hierarchy(self):
        
        res_net = self.result_of_Construct_Network.ALL_networks
        G_network = self.result_of_Construct_Network.Network_networkx
        self.Consensus_t_df = self.get_networks(res_net, G_network, 
                                                unweighted = self.unweighted, align_same_level = self.align_same_level)






class Contruct_tree():
    """
    Build phylogenetic trees from clustering results.
    
    Constructs phylogenetic trees and consensus trees from hierarchical clustering
    results. Handles both protein clustering trees and viral clustering trees.
    """
    
    def __init__(self, output_nSBM_GT_res_hierarchy, model_choice = "hierarchy_unweighted", dir_t = "temporary_store/",
                tax_levels=["lev10","lev9", "lev8", "lev7", "lev6", "lev5", "lev4", "lev3", "lev2", "lev1", "lev0"],
                leaf_level="lev0", weighted_tree = True, name = "test_trees__weights.newick", seed_ = 42, lev_conTree = "lev0"):
        
        self.output_nSBM_GT_res_hierarchy = output_nSBM_GT_res_hierarchy
        self.model_choice = model_choice
        self.dir_t = dir_t
        self.tax_levels = tax_levels
        self.leaf_level = leaf_level
        self.weighted_tree = weighted_tree
        self.name = name
        self.seed_ = seed_
        self.lev_conTree = lev_conTree
        
    @staticmethod
    def apply_naming_scheme(final_df, is_protein_clustering=False):
        """
        Centralized naming scheme function to ensure consistent naming across the pipeline.
        
        Args:
            final_df: DataFrame to apply naming scheme to
            is_protein_clustering: Boolean, True for protein clustering (ProC_), False for viral clustering (vOTU_)
        
        Returns:
            DataFrame with consistent naming scheme applied
        """
        final_df_renamed = final_df.copy()
        
        if is_protein_clustering:
            # For protein clustering: use ProC_ prefix (Protein Clusters)
            prefix = "ProC_"
        else:
            # For viral clustering: use vOTU_ prefix (viral Operational Taxonomic Units)
            prefix = "vOTU_"
        
        for col in final_df_renamed.columns:
            new_name = {}
            for idx, unique_val in enumerate(final_df_renamed[col].unique()):
                new_name[unique_val] = f"{prefix}{col}_{idx}"
            
            # Apply the mapping
            final_df_renamed[col] = final_df_renamed[col].map(new_name)
        
        return final_df_renamed
        
    def construct_tree_df(self, output_get_networks1, is_protein_clustering=False):
    
        indexes = []

        Max = 0
        try:
            output_get_networks = copy.copy(output_get_networks1["trees"])
        except:
            output_get_networks = copy.copy(output_get_networks1)


        for df in output_get_networks:
            #df = df1.copy()
            #print(df.columns, len(df[df.columns[0]].unique()))
            if len(df[df.columns[-1]].unique())!=1:
                lev = "lev"+str(len(df.columns))
                add_col = []
                for i in range(df.shape[0]):
                    add_col.append(0)
                df[lev] = add_col
                if Max < len(df.columns):
                    Max = len(df.columns)
                    max_col_name = df.columns[-1]
                    tot_col = df.columns
                
                else:
                    pass
                #print("second",df.columns, len(df[df.columns[0]].unique()))

            else:
                if Max < len(df.columns):
                    Max = len(df.columns)
                    max_col_name = df.columns[-1]
                    #print("MAX: ", Max)
        
        
        #################
        for df in output_get_networks:
            #df = df1.copy()
            #print(df.columns, len(df[df.columns[0]].unique()))
            lev = "lev"+str(len(df.columns))
            add_col = []
            for i in range(df.shape[0]):
                add_col.append(0)
            df[lev] = add_col
            if Max < len(df.columns):
                Max = len(df.columns)
                max_col_name = df.columns[-1]
                tot_col = df.columns
        #################
        
        tree = 0
        
        levels = []
        for h in range(Max):
            lev = "lev"+str(h)
            levels.append(lev)
        levels.append("lev_root")
        
        for df1 in output_get_networks:
            df = df1.copy()
            
            E = False
            for j in range(Max-1, -1, -1):
                lev = "lev"+str(j)
                
                if lev in df.columns:
                    E = True
                    #print("colonne ", df.columns)
                    #unique_ = str(len(df[lev].unique()))
                    unique_ = "totlen"+str(len(df[lev].unique()))+"D"
                    new_names = []
                    for i in df[lev]:
                        #i1 = lev+"_"+str(i)+str(unique_)+"_"+str(tree)
                        i1 = lev+str(i)+str(unique_)+str(tree)
                        new_names.append(i1)
                        #print(i1, lev, "first", df.shape)
                    df[lev]=new_names

                else:
                    unique_=str(0)
                    max_in_df = len(df.columns)
                    if E:
                        pass
                        #print("Enter", lev, Max, j , max_in_df, "columns: ",df.columns)
                    if (Max-j)<max_in_df:
                        
                        Change_col = []
                        for b in range(Max-max_in_df, Max):
                            Change_col.append("lev"+str(b))
                        
                        df.columns = Change_col
                        #print("#########", lev, j, max_in_df, Max, df.columns)
                        unique_ = "totlen"+str(len(df[lev].unique()))+"D"
                        new_names = []
                        
                        for m in df[lev]:
                            #i1 = lev+"_"+str(i)+str(unique_)+"_"+str(tree)
                            i1 = lev+str(m)+str(unique_)+str(tree)
                            #print(i1, lev, "second", df.shape)
                            new_names.append(i1)
                        df[lev]=new_names
                    else:
                        new_names=[]
                        
                        ADD_low = 0
                        lev_2 = "lev"+str(j+1)
                        Mapp = {}
                        for u in df[lev_2].unique():
                            Mapp[u] = ADD_low
                            ADD_low+=1
                            
                        for v in df[lev_2]:
                            #i1 = lev+"_"+"0"+str(unique_)+"_"+str(tree)
                            #i1 = lev+"0"+str(unique_)+str(tree)
                            #A1 = i.split("lev")[1]
                            #A1 = A1.split("totlen")[0]
                            i1 = "forDF"+lev+"D"+str(tree)+"L"+str(Mapp[v])
                            new_names.append(i1)
                            #print(i1, lev, "third", df.shape)
                            #i1 = "forDF"+lev+str(i)+str(tree)
                        df[lev]=new_names
            #############
            lev = "lev_root"
            new_names=[]
            for l in df.iloc[:,0]:
                i1 = "root"
                new_names.append(i1)
            df[lev] = new_names
            tree+=1
            df3 = df[levels]
            try:
                
                df2 = np.array(df3)
                final_df = np.concatenate([final_df, df2])
                indexes.extend(df.index.tolist())
            except:
                
                final_df = np.array(df3)
                indexes.extend(df3.index.tolist())
                
        
        # Handle empty dataset case
        if not indexes:
            # Create empty DataFrame with basic structure
            final_df1 = pd.DataFrame()
            return final_df1
        
        tot_col = df3.columns.tolist()       
        final_df1 = pd.DataFrame(final_df, columns = tot_col, index = indexes)
        final_df1 = final_df1[levels]


        # Apply centralized naming scheme
        final_df1 = Contruct_tree.apply_naming_scheme(final_df1, is_protein_clustering)

        return(final_df1)



    def construct_tree_df_single(self, output_get_networks1):

        Max = 0
        try:
            output_get_networks = copy.copy(output_get_networks1["trees"])
        except:
            output_get_networks = copy.copy(output_get_networks1)

        df = output_get_networks.copy()
        lev = "lev_root"
        new_names=[]
        for i in df.index:
            i1 = "root"
            new_names.append(i1)
        df[lev] = new_names


        return(df)
    
    def construct_tree_df_single_MG(self, output_get_networks1):

        New_DFs = []
        try:
            output_get_networks = copy.copy(output_get_networks1["trees"])
        except:
            output_get_networks = copy.copy(output_get_networks1)
        
        for df in output_get_networks:
            df = output_get_networks.copy()
            lev = "lev_root"
            new_names=[]
            for i in df.index:
                i1 = "root"
                new_names.append(i1)
            df[lev] = new_names
            New_DFs.append(df)


        return(New_DFs)
    
    
    
    
    
    def add_the_root(self, model_choice = "hierarchy_unweighted"):

        out = self.output_nSBM_GT_res_hierarchy[model_choice].copy()
        model_choice = self.model_choice
        root_test = []
        for i in out.index:
            root_test.append("root")

        root_level = "lev"+str(out.shape[1])
        out[root_level] = root_test
        return(out)
    
    
    def Construct_tree_consensus(self, hierarchy1, lev_conTree = "lev0", dir_t = "temporary_store/", name = "test_trees__weights.newick", weighted_tree = True):
    
    
        # dir_t / name are kept for backward compatibility; the tree round trip now stays in memory.
        
        dict1 = {}
        hierarchy = hierarchy1.copy()
        try:
            hierarchy = hierarchy.drop("levroot")
        except:
            pass
        for i in hierarchy[lev_conTree].unique():
            S1=hierarchy[hierarchy[lev_conTree]==i]

            for j in S1.columns:
                if j =="levroot":
                    dict1[S1[j].iloc[0]]=0
                else:
                    if "forDF" in S1[j].iloc[0]:
                        dict1[S1[j].iloc[0]]=0
                    else:
                        dict1[S1[j].iloc[0]]=1
                        

        tree1 = self.df2newick(hierarchy.reset_index(drop=True), levels=hierarchy.columns[::-1][1:])
        tree1 = Phylo.read(StringIO(tree1), "newick")
        _newick = StringIO()
        Phylo.write(tree1, _newick, "newick")
        _newick.seek(0)
        combined_tree = TreeNode.read(_newick, "newick")

        if weighted_tree:
            # Convert weights dictionary keys to match tree node names (spaces to underscores)
            dict1_fixed = {}
            for key, value in dict1.items():
                fixed_key = str(key).replace(" ", "_")
                dict1_fixed[fixed_key] = value
            tree2 = self.set_equal_length_one(combined_tree, dict1_fixed)
            
        else:
            tree2 = self.set_ALL_equal_length_one(combined_tree)

        return(tree2, dict1, combined_tree)
    
    
    
    def Construct_tree_consensus_MG(self, store_path_trees, lev_conTree = "lev0", dir_t = "temporary_store/", name = "test_trees__weights.newick", store_path_dfs = "", weighted_tree = True):
        
        
        def to_str(x):
            return(str(x))
    
        # dir_t / name are kept for backward compatibility; the tree round trip now stays in memory.
        


        for df_n in sorted_listdir(store_path_dfs):
            Store_df = store_path_dfs / df_n
            df1 = pd.read_csv(Store_df, index_col = 0, compression = "gzip")
            
            df = df1.copy()
            
            for col in df.columns:
                df[col] = df1[col].map(to_str)
            
            tree1 = self.df2newick(df.reset_index(drop=True), levels=df.columns[::-1])
            tree1 = Phylo.read(StringIO(tree1), "newick")
            _newick = StringIO()
            Phylo.write(tree1, _newick, "newick")
            _newick.seek(0)
            combined_tree = TreeNode.read(_newick, "newick")
            tree2 = self.set_ALL_equal_length_one(combined_tree)
            
            df_n1 = df_n.split(".")[0]
            save_Tree = store_path_trees / f"TreeOF_{df_n1}.nwk"
            
            tree2.write(save_Tree, "newick")
    
    
    
    def store_DFs_hierarchy(self, output_get_networks1, store_path_dfs):
        
        try:
            output_get_networks = copy.copy(output_get_networks1.Consensus_t_df["trees"])
        except:
            output_get_networks = copy.copy(output_get_networks1)
        
        count = 0
        for df in output_get_networks:
            
            
            save_DF = store_path_dfs / f"DF_{count}.csv.gz"
            df.to_csv(save_DF, compression = "gzip")
            count += 1
    
    def create_minimal_cluster_assignments(self, output_get_networks1, store_path_dfs):
        """
        Create the same DF files as UniFrac methods but without trees for Jaccard/Cosine
        """
        try:
            output_get_networks = copy.copy(output_get_networks1.Consensus_t_df["trees"])
        except:
            output_get_networks = copy.copy(output_get_networks1)
        
        count = 0
        for df in output_get_networks:
            save_DF = store_path_dfs / f"DF_{count}.csv.gz"
            df.to_csv(save_DF, compression="gzip")
            count += 1
    
    
    
    
    def build_tree_from_df(self, data, edge_color_dict=None, 
                     tax_levels=["lev10","lev9", "lev8", "lev7", "lev6", "lev5", "lev4", "lev3", "lev2", "lev1", "lev0"], 
                     leaf_level="lev0", make_leaf_dict=False, lev_col = ''):
        
    
        import toytree as tt  # optional dependency: pip install "virnest[viz]"
        data_gen = data.copy()
        newick = self.df2newick(data_gen.reset_index(drop=True), levels=tax_levels)
        tree = tt.tree(newick, tree_format=8)
        return(tree)


    def df2newick(self,
            df: pd.DataFrame,
            levels: List[str],
            inner_label: bool = True
    ) -> str:
        """
        Converts a pandas DataFrame with hierarchical information into a newick string.
        Adapted from https://stackoverflow.com/questions/15343338/how-to-convert-a-data-frame-to-tree-structure-object-such-as-dendrogram
        Parameters
        ----------
        df
            Pandas DataFrame that has one row for each leaf of the tree and columns that indicate a hierarchical ordering. See the tascCODA tutorial for an example.
        levels
            list that indicates how the columns in df are ordered as tree levels. Begins with the root level, ends with the leaf level
        inner_label
            Indicator whether labels for inner nodes should be included in the newick string
        Returns
        -------
        Newick string describing the tree structure from df
        newick
            A newick string
        """
        df_tax = df.loc[:, [x for x in levels if x in df.columns]]

        alevel = pd.unique(df_tax.iloc[:, 0])
        strs = []
        for a in alevel:
            strs.append(self.traverse(df_tax, a, 0, inner_label))

        newick = f"({','.join(strs)});"
        return newick


    def traverse(self, df_, a, i, innerl):

        """
        Helper function for df2newick
        Adapted from https://stackoverflow.com/questions/15343338/how-to-convert-a-data-frame-to-tree-structure-object-such-as-dendrogram
        """

        if i+1 < df_.shape[1]:
            a_inner = pd.unique(df_.loc[np.where(df_.iloc[:, i] == a)].iloc[:, i+1])

            desc = []
            for b in a_inner:
                desc.append(self.traverse(df_, b, i+1, innerl))
            if innerl:
                il = str(a).replace(" ", "_")  # Replace spaces with underscores
            else:
                il = ""
            out = f"({','.join(desc)}){il}"
        else:
            out = str(a).replace(" ", "_")  # Replace spaces with underscores

        return out
    
    
    
    def state_to_df(self, nested_state, graph, decode_):
        levels = nested_state.get_levels()

        nodes = []
        for i in graph.vertices():
            nodes.append(decode_[i])

        empty = 0
        for lev in levels:
            membership = []
            for i in lev.get_blocks():
                membership.append(i)
            if len(set(membership))==1:
                break
            else:
                empty+=1

        df = pd.DataFrame(nodes, columns=["index"])

        dict_lev = defaultdict(list)

        if empty==0:
            empty=1

        for i in range(len(nodes)):
            val = "noval"
            for j in range(empty):
                if val == "noval" and j ==0:
                    val = levels[j].get_blocks()[i]
                else:
                    val = levels[j].get_blocks()[val]
                dict_lev["lev"+str(j)].append(val)

        df = pd.DataFrame(dict_lev)
        df.index = nodes

        return(df)


    def set_equal_length_one(self, tree_, weights = None):
        tree = tree_.copy()
        if weights is None:
            for e in tree.traverse():
                e.length = 1
        else:
            success_count = 0
            total_nodes = 0
            for e in tree.traverse():
                total_nodes += 1
                try:
                    e.length = weights[e.name]
                    success_count += 1
                except:
                    e.length = 1  # Use 1 instead of 0 to avoid UniFrac issues
            
            # Weights system - using uniform branch lengths (length=1) works fine for UniFrac

        return(tree)
    
    
    def set_ALL_equal_length_one(self, tree_):
        tree = tree_.copy()

        for e in tree.traverse():
            e.length = 1
        return(tree)
    
    
    def get_Tree(self):
        
        self.tree_df = self.construct_tree_df(self.output_nSBM_GT_res_hierarchy.Consensus_t_df, is_protein_clustering=True)
        self.tree_nwk = self.Construct_tree_consensus(self.tree_df, lev_conTree = self.lev_conTree, dir_t = self.dir_t, name = self.name, weighted_tree = self.weighted_tree)


class Distance_calculation():
    """
    Calculate various distance metrics between viral genomes.
    
    Computes phylogeny-aware distances (UniFrac) and other similarity metrics
    (Jaccard, Cosine) between viral genomes based on their protein content.
    """
    
    def __init__(self, DF_proteins, Protein_hierarchy,          
                 df_biom_save="data/Protein_results/biom_directory/table_IBD_biom_weights_D_3.biom", 
                 tree_biom_save="data/Protein_results/biom_directory/tree_IBD_protein_weights_D_3.nwk",
                 treshold = 1,
                 levPA = "lev0",
                 levPA_T = "lev10",
                 tree_nwk_estimated = "data/IBD_data/Protein_results/tree_IBD_protein_weights_D_3.nwk",
                dir_t = "temporary_store/",
                distance_type = "unifrac_unweighted"):
        
        
        self.DF_proteins = DF_proteins
        self.DF_proteins2 = DF_proteins.set_index("protein_id")
        self.tree_biom_save = tree_biom_save
        self.df_biom_save = df_biom_save
        self.dir_t = dir_t
        self.distance_type = distance_type

        # Automatically determine matrix type and UniFrac weighting based on distance_type
        self._configure_distance_settings()
        
        try:
            self.tree_nwk_estimated = TreeNode.read(tree_nwk_estimated)
        except:
            self.tree_nwk_estimated = tree_nwk_estimated

        self.Protein_hierarchy = Protein_hierarchy
        self.levPA = levPA
        self.treshold = treshold
        self.levPA_T = levPA_T

    def _configure_distance_settings(self):
        """Automatically configure matrix type and UniFrac settings based on distance_type."""
        
        # Validate distance_type
        valid_types = ["unifrac_weighted", "unifrac_unweighted", "jaccard", "cosine"]
        if self.distance_type not in valid_types:
            raise ValueError(f"distance_type must be one of {valid_types}, got {self.distance_type}")
        
        # Configure settings based on distance type
        if self.distance_type == "unifrac_weighted":
            self.use_count = True  # Weighted UniFrac uses abundance data
            self.weighted_unifrac = True
            
        elif self.distance_type == "unifrac_unweighted":
            self.use_count = False  # Unweighted UniFrac typically uses presence/absence
            self.weighted_unifrac = False
            
        elif self.distance_type == "jaccard":
            self.use_count = False  # Jaccard uses binary presence/absence
            self.weighted_unifrac = False  # Not applicable
            
        elif self.distance_type == "cosine":
            self.use_count = True  # Cosine similarity uses count/abundance data
            self.weighted_unifrac = False  # Not applicable

    def get_matrix_type_description(self):
        """Get human-readable description of the matrix type being used."""
        return "Count Matrix" if self.use_count else "Binary Presence/Absence Matrix"
  
    def calculate_PA(self, df_tree, DF_proteins, DF_proteins2, levPA_T, levPA, treshold, use_count=False):
        '''Function for calculating the ProCs Presence/Absence or Abundance matrix for each Virus contig.'''

        #print("---Calculating Presence/Absence---")

        Count = Counter(df_tree[levPA_T])
        Filter = []
        for i,j in Count.items():

            if j>=treshold:
                pass
            else:

                S1 = df_tree[df_tree[levPA_T]==i]
                Filter.extend(S1.index.tolist())

        Sub_DF = df_tree.drop(Filter)

        Count_PCs = Counter(Sub_DF[levPA]) 
        PCs_map = {}

        for i,j in Count_PCs.items():

            S2 = Sub_DF[Sub_DF[levPA]==i]
            PCs_map[i] = S2.index.tolist()


        keys_IBD = PCs_map.keys() 
        Df_PA = pd.DataFrame(np.zeros([len(DF_proteins["contig_id"].unique()), keys_IBD.__len__()]), columns=keys_IBD)
        Df_PA.index = DF_proteins["contig_id"].unique().tolist()

        for k in PCs_map.keys():
            contigs = DF_proteins2.loc[PCs_map[k], "contig_id"].tolist()
            if use_count:
                for contig in contigs:
                    Df_PA.loc[contig, k] += 1
            else:
                Df_PA.loc[contigs, k] = 1

        Df_PA2 = Df_PA.copy()

        Df_PA2_t = Df_PA2.transpose()

        zeros_contigs = []
        for i in Df_PA2_t.columns:
            if np.sum(Df_PA2_t.loc[:,i])==0:
                zeros_contigs.append(i)

        Df_PA2_t2 = Df_PA2_t.drop(zeros_contigs, axis=1)


        return(Df_PA2_t2)
    
    
    def calculate_PA_MG(self, df_tree, DF_proteins, DF_proteins2, levPA, use_count=False):

        '''Function for calculating the PCs Presence absence for each Virus contigs, 
        the input are the protein hierarchy data frame, the Contigs, protein matching
        the output is the Contig PCs Presence absence dataframe'''


        #print("---Calculating Presence/Absence---")


        Sub_DF = df_tree.copy()

        Count_PCs = Counter(Sub_DF[levPA]) # Change here
        PCs_map = {}

        for i,j in Count_PCs.items():

            S2 = Sub_DF[Sub_DF[levPA]==i]
            PCs_map[i] = S2.index.tolist()



        keys_IBD = PCs_map.keys() # Change here
        Df_PA = pd.DataFrame(np.zeros([len(DF_proteins["contig_id"].unique()), keys_IBD.__len__()]), columns=keys_IBD)
        Df_PA.index = DF_proteins["contig_id"].unique().tolist()

        for k in PCs_map.keys():
            #contigs = DF_proteins2.loc[PCs_map[k],"contig_id"].tolist()
            contigs = DF_proteins2.loc[list(set(DF_proteins2.index).intersection(PCs_map[k])),"contig_id"].tolist() ####
            if use_count:
                for contig in contigs:
                    Df_PA.loc[contig, k] += 1
            else:
                # PERFORMANCE FIX: Use individual assignments instead of vectorized assignment
                # The vectorized assignment Df_PA.loc[contigs, k] = 1 is unexpectedly slow in pandas
                for contig in contigs:
                    Df_PA.loc[contig, k] = 1

        Df_PA2 = Df_PA.copy()

        Df_PA2_t = Df_PA2.transpose()

        zeros_contigs = []
        for i in Df_PA2_t.columns:
            if np.sum(Df_PA2_t.loc[:,i])==0:
                zeros_contigs.append(i)

        Df_PA2_t2 = Df_PA2_t.drop(zeros_contigs, axis=1)

        return(Df_PA2_t2)
    
    
    def save_PA(self, Pathway, name=None):
        if name is None:
            name_save = Pathway / "Df_PA.csv.gzip"
        else:
            name_save = Pathway / name
        
        DF_PA = self.calculate_PA(df_tree = self.Protein_hierarchy , DF_proteins = self.DF_proteins
                               , DF_proteins2 = self.DF_proteins2, levPA = self.levPA, levPA_T = self.levPA_T, 
                                  treshold = self.treshold, use_count=self.use_count)
        if DF_PA.shape[0] < 2:
            pass
        else:
            DF_PA.to_csv(name_save, compression="gzip")
        
        
        
    def save_PA_MG(self, Pathway, name=None):
        
        if name is None:
            name_save = Pathway / "Df_PA.csv.gz"
        else:
            name_save = Pathway / name
        
        DF_PA = self.calculate_PA_MG(df_tree = self.Protein_hierarchy , DF_proteins = self.DF_proteins
                               , DF_proteins2 = self.DF_proteins2, levPA = self.levPA, use_count=self.use_count)
        
        if DF_PA.shape[0] < 1:   # to check for simulation (2 the default)
            pass
        else:
            DF_PA.to_csv(name_save, compression="gzip")
        
    
    def save_Unifrac(self, Df_PA, Pathway, name=None):
        
        
        if name is None:
            name_save = Pathway / "Unifrac_Df_PA.csv.gz"
        else:
            name_save = Pathway / name
        
        
        self.prepare_Unifrac(Df_PA = Df_PA, new_tree = self.tree_nwk_estimated, table_biom_dir = self.df_biom_save, tree_biom_dir = self.tree_biom_save)
        Unifrac_distance = self.calculate_Unifrac(table_biom_dir = self.df_biom_save, tree_biom_dir = self.tree_biom_save, weighted_unifrac=self.weighted_unifrac)
        Unifrac_distance.to_csv(name_save, compression="gzip")
    
    def prepare_Unifrac(self, Df_PA, new_tree, table_biom_dir, tree_biom_dir):
        
        '''Function for calculating the unifrac distance, the input is the presence absence matrix, and the protein hierarchy in              the newick format, the output is the biom tree and the biom table stored in the tree_biom_save
           and df_biom_save directories'''
        
        print("---Computing Unifrac Distance---")

        ########################## ADDED
        if isinstance(new_tree, Path):
            tree1 = TreeNode.read(str(new_tree))
        else:
            tree1 = new_tree
        ##########################

        #####
        if type(Df_PA.index[0])!=str:
            new_index = []
            for j in Df_PA.index:
                new_index.append(str(j))
            Df_PA.index = new_index
        #####
        
        
        index_zeros = Df_PA.index[Df_PA.sum(axis=1)==0].tolist()
        
        if len(index_zeros)>0:
            Df_PA1 = Df_PA.drop(index_zeros)
            
            # Skip BioPython round-trip that corrupts tree structure
            # Instead, use scikit-bio directly for tree pruning
            if isinstance(new_tree, Path):
                tree1 = TreeNode.read(str(new_tree))
            else:
                tree1 = new_tree
            
            # Remove tips that correspond to zero-sum rows
            tips_to_remove = []
            for tip in tree1.tips():
                if tip.name in index_zeros:
                    tips_to_remove.append(tip)
            
            # Remove tips from tree
            for tip in tips_to_remove:
                tip.parent.remove(tip)
            
            # Remove single-child internal nodes
            for node in tree1.postorder():
                if not node.is_tip() and len(node.children) == 1:
                    child = node.children[0]
                    if node.parent:
                        node.parent.append(child)
                        node.parent.remove(node)
                    else:
                        # This node is root, make child the new root
                        tree1 = child
                        child.parent = None
        else:
            if isinstance(new_tree, Path):
                tree1 = TreeNode.read(str(new_tree))
            else:
                tree1 = new_tree
            Df_PA1 = Df_PA.copy()

        #####
        
        table2 = biom.table.Table(Df_PA1.values, observation_ids=list(Df_PA1.index), sample_ids=list(Df_PA1.columns))
        
        obs_ids = list(Df_PA.index)
        tree_ids = [tip.name for tip in tree1.tips()]  # or tree1.tips()

        # Normalize IDs to handle underscore/space mismatch from BioPython processing
        normalized_obs_ids = [id.replace('_', ' ') for id in obs_ids]
        normalized_tree_ids = [id.replace('_', ' ') for id in tree_ids]
        
        common = set(normalized_obs_ids) & set(normalized_tree_ids)

        if not common:
            raise ValueError(
                f"No overlap between table IDs and tree tips:\n"
                f"  table IDs sample: {obs_ids[:5]}\n"
                f"  tree IDs sample:  {tree_ids[:5]}"
            )
        
        # Fix tree tip names to match table IDs (use underscores)
        for tip in tree1.tips():
            tip.name = tip.name.replace(' ', '_')
        
        
        res_table, res_tree = table2.align_tree(tree1)
        
        
        with biom.util.biom_open(table_biom_dir, 'w') as f:
            res_table.to_hdf5(f, generated_by='MyScript')
        

        res_tree.write(tree_biom_dir)
        
        
    def calculate_Unifrac(self, table_biom_dir, tree_biom_dir, weighted_unifrac):
        
        '''Function that calculate the Unifrac distance between all the virus contigs'''
        
        
        try:
            # Check ID alignment before running UniFrac
            from biom import load_table
            from skbio import TreeNode
            
            table = load_table(str(table_biom_dir))
            tree = TreeNode.read(str(tree_biom_dir))
            
            # Get IDs from both
            table_ids = set(table.ids(axis='observation'))  # Features/proteins
            tree_tip_ids = set([tip.name for tip in tree.tips()])
            
            
            if len(table_ids.intersection(tree_tip_ids)) == 0:
                print("ERROR: NO OVERLAPPING IDs between tree and table!")
            
            # Check for zero-length branches that cause NaN in UniFrac
            branch_lengths = [node.length for node in tree.traverse() if node.length is not None]
            zero_lengths = sum(1 for length in branch_lengths if length == 0.0)
            total_branches = len(branch_lengths)
            min_length = min(branch_lengths) if branch_lengths else 0
            max_length = max(branch_lengths) if branch_lengths else 0
            
            
            if zero_lengths > 0:
                print(f"WARNING: {zero_lengths} zero-length branches found! This causes NaN in UniFrac.")
                for node in tree.traverse():
                    if node.length is not None and node.length == 0.0:
                        node.length = 1e-6  # Set very small but non-zero length
            
            if weighted_unifrac:
                print(f"Computing weighted UniFrac with matrix type: {self.get_matrix_type_description()}")
                unifrac_result = unifrac.weighted_normalized_fp32(str(table_biom_dir), str(tree_biom_dir))
            else:
                print(f"Computing unweighted UniFrac with matrix type: {self.get_matrix_type_description()}")
                unifrac_result = unifrac.unweighted_fp32(str(table_biom_dir), str(tree_biom_dir))
            
            
            if hasattr(unifrac_result, '_data'):
                sample_data = unifrac_result._data[:5, :5]
                print(sample_data)

        
        except Exception as e:
            # Load table and tree for error reporting only
            table = load_table(str(table_biom_dir))
            tree = TreeNode.read(str(tree_biom_dir))
            unifrac_type = "weighted" if weighted_unifrac else "unweighted"
            print(f"ERROR: Failed to compute {unifrac_type} UniFrac: {str(e)}")
            print(f"Matrix shape: {table.shape}")
            print(f"Matrix type: {self.get_matrix_type_description()}")
            print(f"Tree tips: {len(list(tree.tips()))}")
            raise RuntimeError(f"UniFrac calculation failed: {str(e)}")
        
        df_unifrac = pd.DataFrame(unifrac_result._data, columns=unifrac_result._ids, index=unifrac_result._ids)
        
        # Check for and fix NaN values that cause clustering to fail
        nan_count = np.isnan(df_unifrac.values).sum()
        if nan_count > 0:
            df_unifrac = df_unifrac.fillna(1.0)
        
        # Ensure diagonal is 0.0 (distance from genome to itself)
        np.fill_diagonal(df_unifrac.values, 1)

        mask_ = np.triu(np.ones(df_unifrac.shape, dtype=bool))
        df_unifrac_masked = df_unifrac.mask(mask_, 1)

        return df_unifrac_masked
    

    def calculate_Jaccard_or_Cosine(self, df, use_count):
        """Calculate Jaccard or Cosine similarity based on distance_type."""
        if self.distance_type == "jaccard":
            # For Jaccard, convert to boolean for binary similarity
            arr = df.T.values.astype(bool)
            distances = pdist(arr, metric='jaccard')
        elif self.distance_type == "cosine":
            # For Cosine, use the count values directly
            arr = df.T.values
            distances = pdist(arr, metric='cosine')
        else:
            raise ValueError(f"calculate_Jaccard_or_Cosine called with invalid distance_type: {self.distance_type}")
           

        jaccard_distances_square = squareform(distances)
        matrix = jaccard_distances_square.copy()
        matrix = np.array(matrix)
        matrix[np.triu_indices(matrix.shape[0])] = 1
        matrix1 = pd.DataFrame(matrix, index=df.columns, columns=df.columns)
        return matrix1
    
    
    
    def get_Unifrac(self):
        
        '''Wrapper function for calculating the Unifrac distance'''
        
        self.Df_PA = self.calculate_PA(df_tree = self.Protein_hierarchy, DF_proteins = self.DF_proteins, DF_proteins2 = self.DF_proteins2, lev = self.lev, treshold = self.treshold)
            
        self.prepare_Unifrac(Df_PA = self.Df_PA, new_tree = self.tree_nwk_estimated, table_biom_dir = self.df_biom_save, tree_biom_dir = self.tree_biom_save)
            
        self.Unifrac_distance = self.calculate_Unifrac(table_biom_dir = self.df_biom_save, tree_biom_dir = self.tree_biom_save, weighted_unifrac=self.weighted_unifrac)

    
    def compute_and_save_distance(self, df, df_name, path_distance):
        print(f"Computing {self.distance_type} distance for {df_name} with shape: {df.shape}")
        
        if self.distance_type.startswith("unifrac"):
            name = f"Unifrac_{df_name}"
            self.save_Unifrac(Df_PA=df, Pathway=path_distance, name=name)

        elif self.distance_type in ["jaccard", "cosine"]:
            distance_df = self.calculate_Jaccard_or_Cosine(df, self.use_count)
            name = f"Distance_{self.distance_type}_{df_name}"  # Use correct distance type name
            distance_df.to_csv(os.path.join(path_distance, name), compression="gzip")

        else:
            raise ValueError(f"Unsupported distance_type: {self.distance_type}")


# +
class Abundance():
    
    def __init__(self, DF_metadata, DF_VC_ab, DF_VC_estimation, levAb, col1 = "disease", col2 = "Disease_Type", save = True):
        self.DF_metadata = DF_metadata
        self.DF_VC_ab = DF_VC_ab
        self.DF_VC_estimation = DF_VC_estimation
        self.levAb = levAb
        self.col1 = col1
        self.col2 = col2
        self.save = save
        
    
    def aggregate(self, df, df2, levAb):
    
        '''Function for aggregate the data abundance and match to the metadata'''
    
        map_hierarchy = defaultdict(list)

        map_hierarchy_s1 = {}

        no_na = []

        for n in df2.index:
            if df2.loc[n, levAb] is np.nan:
                pass
            else:
                no_na.append(n)

        df2 = df2.loc[no_na]
        filter1 = list(set(df2.index).intersection(df.index))
        df2 = df2.loc[filter1]


        for i in df.index:
            if i in df2.index:
                map_hierarchy_s1[i] = df2.loc[i, levAb]

        for j,i in map_hierarchy_s1.items():
            map_hierarchy[i].append(j)

        zeros_VC = np.zeros([df2[levAb].unique().__len__(), df.columns.__len__()])
        DF_VC = pd.DataFrame(zeros_VC, columns = df.columns)
        DF_VC.index = map_hierarchy.keys()

        for k in map_hierarchy.keys():
            sub1 = np.sum(df.loc[map_hierarchy[k]])
            DF_VC.loc[k] = sub1
            
        return(DF_VC)
    
    

    def get_aggregation(self, save = False, pathway_save = ""):
        
        
        
        aggregation = self.aggregate(self.DF_VC_ab, self.DF_VC_estimation, self.levAb)
        aggregation_t = aggregation.transpose()
        aggregate_abundance_filter = aggregation_t.loc[list(set(aggregation_t.index).intersection(self.DF_metadata.index))]
        
        aggregate_abundance_filter[self.col1] = self.DF_metadata[self.col2].loc[aggregate_abundance_filter.index]
        self.Aggregation_VC_metadata = aggregate_abundance_filter
        
        if save:
            aggregate_abundance_filter.to_csv(pathway_save, compression = "gzip")    
        
        return(aggregate_abundance_filter)
        
    def get_aggregation_multiple_DF(self, Pathway, lev):
        
        res_aggregations = {}
        
        for df_VC_name in sorted_listdir(Pathway):
            df_path = Pathway+df_VC_name
            df_VC=pd.read_csv(df_path, index_col=0)
            aggregation = self.aggregate(self.DF_VC_ab, df_VC, lev)
            aggregation_t = aggregation.transpose()
            aggregate_abundance_filter = aggregation_t.loc[list(set(aggregation_t.index).intersection(self.DF_metadata.index))]
        
            aggregate_abundance_filter[self.col1] = self.DF_metadata[self.col2].loc[aggregate_abundance_filter.index]
            res_aggregations[df_VC_name] = aggregate_abundance_filter
        return(res_aggregations)
    
    def save_aggregation_multiple_DF(self, Pathway, lev, Pathway_save):
        
        result_aggregations = self.get_aggregation_multiple_DF(Pathway=Pathway, lev = lev, Pathway_save=Pathway_save)
        
        for dfs_name, df_obj in result_aggregations.items():
            path_save = Path(Pathway_save) / f"Abundance_of_{dfs_name}"
            df_obj.to_csv(path_save)
        
        
        
# -



# +
class Construct_VC(Construct_Network, Network_clustering, Contruct_tree):
    
    
    def __init__(self, Unifrac_distance, save = False, threshold_values = [], threshold = 0.5, 
                 min_votu_size=0, unweighted_vOTU = False, weighted_tree = True, with_sparsity = False, sparsity_value = 0.99, seed_ = 42):
        
        self.seed_ = seed_
        self.Unifrac_distance = Unifrac_distance
        self.save = save
        self.threshold_values = threshold_values
        self.threshold = threshold
        self.min_votu_size = min_votu_size
        self.unweighted_vOTU = unweighted_vOTU
        self.weighted_tree = weighted_tree
        self.with_sparsity = with_sparsity
        self.sparsity_value = sparsity_value
        
    
    def construct_virus_clusters(self, UT_DF_unifrac_1, threshold = 0.5, min_votu_size = 0, only_unweighted=False, weighted_tree=True, with_sparsity = False, sparsity_value = 0.99):
        
        if with_sparsity:
            for i in np.arange(0.001, 0.999, 0.001)[::-1]:
              max_edge = UT_DF_unifrac_1.shape[0]*(UT_DF_unifrac_1.shape[1]-1)/2
              tot_edge = np.where(np.array(UT_DF_unifrac_1)<i)
              sparsity = 1-len(tot_edge[0])/max_edge
            
              if sparsity < sparsity_value:
                pass
              else:
                threshold = i
                break
            self.threshold = threshold
        
        res_net_VC1, G_network_VC1 = self.create_network_from_unifrac_distance(UT_DF_unifrac_1, threshold, min_votu_size)
        Consensus_t_VC1 = self.get_networks(res_net_VC1, G_network_VC1, unweighted = only_unweighted)

        tree_df_VC1 = self.construct_tree_df(Consensus_t_VC1, is_protein_clustering=False)

        tree_fin_VC1 = self.Construct_tree_consensus(tree_df_VC1, weighted_tree = weighted_tree)
        tree_fin2_VC1 = Phylo.read(StringIO(str(tree_fin_VC1[0])), "newick")

        return(tree_fin2_VC1, tree_df_VC1)
    
    def construct_virus_clusters_MG(self, UT_DF_unifrac_1, threshold = 0.5, min_votu_size = 0, only_unweighted=False, weighted_tree=True , multigraph = True):

        res_net_VC1, G_network_VC1 = self.create_network_from_unifrac_distance_MG(UT_DF_unifrac_1, threshold, min_votu_size, multigraph = multigraph)
        if multigraph:
            Consensus_t_VC1 = self.get_networks_MG(res_net_VC1, G_network_VC1, unweighted = only_unweighted)
        else:
            Consensus_t_VC1 = self.get_networks(res_net_VC1, G_network_VC1, unweighted = only_unweighted)

        tree_df_VC1 = self.construct_tree_df(Consensus_t_VC1, is_protein_clustering=False)

        tree_fin_VC1 = self.Construct_tree_consensus(tree_df_VC1, weighted_tree = weighted_tree)
        tree_fin2_VC1 = Phylo.read(StringIO(str(tree_fin_VC1[0])), "newick")

        return(tree_fin2_VC1, tree_df_VC1)
    
    
    def get_VC(self, path_saveT="", path_saveDF=""):
        
        tree_VC, DF_tree_VC = self.construct_virus_clusters(UT_DF_unifrac_1 = self.Unifrac_distance, 
                                                      threshold = self.threshold, min_votu_size = self.min_votu_size,
                                                           only_unweighted=self.unweighted_vOTU,
                                                           weighted_tree = self.weighted_tree, with_sparsity = self.with_sparsity, sparsity_value = self.sparsity_value)
                                                           
        if self.save:
            if path_saveT:
                Phylo.write(tree_VC, path_saveT, "newick")
            #tree_VC.write(path_saveT, "newick")
            DF_tree_VC.to_csv(path_saveDF, compression="gzip")
            
        self.tree_VC = tree_VC
        self.DF_tree_VC = DF_tree_VC
        
    
    def get_VC_MG(self, path_saveT="", path_saveDF="", multigraph = True):
        
        tree_VC, DF_tree_VC = self.construct_virus_clusters_MG(UT_DF_unifrac_1 = self.Unifrac_distance, 
                                                      threshold = self.threshold, min_votu_size = self.min_votu_size,
                                                           only_unweighted=self.unweighted_vOTU,
                                                           weighted_tree = self.weighted_tree, multigraph = multigraph)
        if self.save:
            if path_saveT:
                Phylo.write(tree_VC, path_saveT, "newick")
            #tree_VC.write(path_saveT, "newick")
            DF_tree_VC.to_csv(path_saveDF, compression="gzip")
            
        self.tree_VC = tree_VC
        self.DF_tree_VC = DF_tree_VC
    
    
    
        
    def construct_virus_clusters_from_vContactv2(self, DF, min_votu_size = 0, only_unweighted=False, weighted_tree=True):

        res_net_VC1, G_network_VC1 = self.create_network_from_Vcontactv2(DF, min_votu_size)
        Consensus_t_VC1 = self.get_networks(res_net_VC1, G_network_VC1, unweighted = only_unweighted)

        tree_df_VC1 = self.construct_tree_df(Consensus_t_VC1, is_protein_clustering=False)

        tree_fin_VC1 = self.Construct_tree_consensus(tree_df_VC1, weighted_tree = weighted_tree)
        tree_fin2_VC1 = Phylo.read(StringIO(str(tree_fin_VC1[0])), "newick")

        return(tree_fin2_VC1, tree_df_VC1)
    
        
    def get_VC_from_Vcontactv2(self, path_saveT="", path_saveDF=""):
        
        tree_VC, DF_tree_VC = self.construct_virus_clusters_from_vContactv2(DF = self.Unifrac_distance, 
                                                       min_votu_size = self.min_votu_size,
                                                           only_unweighted=self.unweighted_vOTU,
                                                           weighted_tree = self.weighted_tree)
        if self.save:
            Phylo.write(tree_VC, path_saveT, "newick")
            DF_tree_VC.to_csv(path_saveDF, compression="gzip")
            
        self.tree_VC = tree_VC
        self.DF_tree_VC = DF_tree_VC
    
    
    def VCs_different_treshold(self, unifrac_distance, threshold_values = [], min_votu_size = 0):
        
        dictionary_VCs_tree = {}
        dictionary_VCs_DF = {}
        
        for thresh in threshold_values:
            tree_df_VC2, DF_tree_VC = self.construct_virus_clusters(UT_DF_unifrac_1 = unifrac_distance, treshold = thresh)
            
            dictionary_VCs_tree["tree_threshold_"+str(thresh)]    
            dictionary_VCs_DF["DF_hierarchy_threshold_"+str(thresh)] = DF_tree_VC

        store_result = {}
        
        store_result["trees"] = dictionary_VCs_tree
        store_result["DFs"] = dictionary_VCs_DF
        
        return(store_result)
    
    def store_VCs_diff_threshold(self):
        
        self.VC_diff_threshold = self.VCs_different_treshold(Unifrac_distance = self.Unifrac_distance
                                                             , threshold_values = self.threshold_values,
                                                             min_votu_size = self.min_votu_size)
        
    def save_VCs_diff_threshold(self, Pathway_trees, Pathway_DFs):
        
        res_diff_threshold = self.VCs_different_treshold(Unifrac_distance = self.Unifrac_distance
                                                             , threshold_values = self.threshold_values,
                                                             min_votu_size = self.min_votu_size)
        
        for tree_name, tree_obj in res_diff_threshold["trees"].items():
            path_saveT = Path(Pathway_trees) / f"{tree_name}.nwk"
            tree_obj.write(str(path_saveT), "newick")
            
        for DF_name, DF_obj in res_diff_threshold["DFs"].items():
            path_saveDF = Path(Pathway_DFs) / f"{DF_name}.csv"
            DF_obj.to_csv(path_saveDF)     
        
        
# -



class Sensitivity(Abundance, Network_clustering):
    
    def __init__(self, Prot_SC_tree_df1, DF_proteins, Virus_contig_IBD1, metadata_IBD, hierarchy_protein_filtering = [],
                 tresholds_values = [],
                                 hierarchy_protein_filtering_B = True, lev = "lev10",
                                 path_import_tree="data/IBD_data/Protein_results/output_tree_proteins_IBD_correct_weights_fin_D_2.nwk", 
                                 path_writing_table="data/IBD_data/Protein_results/table_IBD_biom_weights_D_3.biom", 
                                 path_write_tree="data/IBD_data/Protein_results/tree_IBD_protein_weights_D_3.nwk",
                                 pathway_1_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/trees/",
                                 pathway_2_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/hierarchy_df/",
                                 final_path_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/result_abundance/",
                                 minimum_number = 0,save = False,lev_agg="lev0",levPA = "lev0",
                 final_path_2 = "data/IBD_data/contig_data/VCs_weights/test_parameters/result_unifrac/", seed_ = 42):
        
        self.seed_ = seed_
        self.DF_proteins2 = DF_proteins.set_index("protein_id")
        self.Prot_SC_tree_df1 = Prot_SC_tree_df1
        self.DF_proteins= DF_proteins
        self.Virus_contig_IBD1 = Virus_contig_IBD1
        self.metadata_IBD = metadata_IBD
        self.hierarchy_protein_filtering = hierarchy_protein_filtering
        self.hierarchy_protein_filtering_B = hierarchy_protein_filtering_B
        
        self.tresholds_values = tresholds_values
        self.lev = lev
        self.path_import_tree=path_import_tree
        self.path_writing_table=path_writing_table
        self.path_write_tree=path_write_tree
        self.pathway_1_1 = pathway_1_1
        self.pathway_2_1 = pathway_2_1
        self.final_path_2 = final_path_2
        self.final_path_1 = final_path_1
        self.minimum_number = minimum_number
        self.save = save
        self.lev_agg = lev_agg
        self.levPA = levPA
    
    
    def wrap_function_VC_abundance_from_Protein_Clusters(self, Prot_SC_tree_df1, DF_proteins2,DF_proteins, Virus_contig_IBD1, metadata_IBD, hierarchy_protein_filtering = [], hierarchy_protein_filtering_B = True, tresholds_values = [], lev = "lev10",
                                                        path_import_tree="data/IBD_data/Protein_results/output_tree_proteins_IBD_correct_weights_fin_D_2.nwk", 
                                                        path_writing_table="data/IBD_data/Protein_results/table_IBD_biom_weights_D_3.biom", 
                                                        path_write_tree="data/IBD_data/Protein_results/tree_IBD_protein_weights_D_3.nwk",
                                                        pathway_1_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/trees/",
                                                        pathway_2_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/hierarchy_df/",
                                                        final_path_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/result_abundance/",
                                                        minimum_number = 0):
        



        if hierarchy_protein_filtering_B:

            Count_lev10 = Counter(Prot_SC_tree_df1[lev]) 

            for minimum_protein in hierarchy_protein_filtering:

                print("########### ------ Starting The Computation ------ #############")

                remove_low_protein_net = []
                for i,j in Count_lev10.items():
                    if j<minimum_protein:
                        remove_low_protein_net.append(i)

                remove_prot = []

                O = 0
                for i in remove_low_protein_net:
                    O+=1
                    S1 = Prot_SC_tree_df1[Prot_SC_tree_df1[lev]==i]
                    remove_prot.extend(S1.index)

                print("---Construct the dataset---")
                Prot_SC_tree_df_after_filtering = Prot_SC_tree_df1.drop(remove_prot)
                print("---Construct the presence/absence---")
                Prot_SC_tree_df_filter = self.presence_absence(DF_proteins2 = DF_proteins2,DF_proteins=DF_proteins, Prot_SC_tree_df = Prot_SC_tree_df_after_filtering, minimum_number = minimum_number)
                print("---Construct the unifrac distance---")
                unifrac_distance = get_for_unifrac(Df_IBD_PA_filter_t = Prot_SC_tree_df_filter,
                                                  path_import_tree=path_import_tree, 
                                                  path_writing_table=path_writing_table, 
                                                  path_write_tree=path_write_tree)

                print("---Construct the Virus Clusters---")
                for tresh in tresholds_values:
                    pathway_1 = Path(pathway_1_1) / f"tree_VC_minimum_protein_{minimum_protein}_treshold_{tresh}.csv"
                    pathway_2 = Path(pathway_2_1) / f"df_VC_minimum_protein_{minimum_protein}_treshold_{tresh}.csv"

                    tree_df_VC2, IBD_tree_df_VC2 = self.construct_virus_clusters(UT_DF_unifrac_IBD1 = unifrac_distance, treshold = tresh, 
                                                                                  pathway_1 = pathway_1, pathway_2 = pathway_2)


                    number_of_proteins = (
                        f"__number_of_proteins_{len(Prot_SC_tree_df_after_filtering.index)}"
                        f"_number_of_PC_{len(Prot_SC_tree_df_after_filtering['lev0'].unique())}"
                        f"_number_of_protein_level_{len(Prot_SC_tree_df1.columns) - 1}"
                        f"_number_of_VC_{len(IBD_tree_df_VC2['lev0'].unique())}"
                        f"_number_of_VC_level_{len(IBD_tree_df_VC2.columns) - 1}__"
                    )

                    final_path = Path(final_path_1) / f"df_abundance_VC_{minimum_protein}_treshold_{tresh}{number_of_proteins}.csv"

                    aggregate_VC_abundance = aggregate(Virus_contig_IBD1, IBD_tree_df_VC2, "lev0")
                    aggregate_VC_abundance_t = aggregate_VC_abundance.transpose()

                    filter_aggregate_VC_abundance_t = aggregate_VC_abundance_t.loc[list(set(aggregate_VC_abundance_t.index).intersection(metadata_IBD.index))]
                    filter_aggregate_VC_abundance_t["disease"] = metadata_IBD["Disease_Type"].loc[filter_aggregate_VC_abundance_t.index]

                    filter_aggregate_VC_abundance_t.to_csv(final_path)
        else:
            pass


    def presence_absence(self, DF_proteins2, DF_proteins, Prot_SC_tree_df, minimum_number = 0, levPA = "lev0"):

        Count = Counter(Prot_SC_tree_df[levPA])

        #subset = []
        #A = 0
        PCs_map_IBD = {}

        for i,j in Count.items():
            #if A%100==0:
            #    print(A)
            #A+=1
            if j>minimum_number:

                S1 = Prot_SC_tree_df[Prot_SC_tree_df[levPA]==i]
                PCs_map_IBD[i] = S1.index.tolist()
                #subset.extend(S1.index.tolist())


        keys_IBD = PCs_map_IBD.keys() # Change here
        Df_IBD_PA = pd.DataFrame(np.zeros([len(DF_proteins["contig_id"].unique()), keys_IBD.__len__()]), columns=keys_IBD)
        Df_IBD_PA.index = DF_proteins["contig_id"].unique().tolist()

        S=0
        for k in PCs_map_IBD.keys():
            #print(S)
            S+=1
            contigs = DF_proteins2.loc[PCs_map_IBD[k],"contig_id"].tolist()
            Df_IBD_PA.loc[contigs, k] = 1

        Df_IBD_PA_filter = Df_IBD_PA.copy()

        Df_IBD_PA_filter_t = Df_IBD_PA_filter.transpose()

        zeros_contigs = []
        for i in Df_IBD_PA_filter_t.columns:
            if np.sum(Df_IBD_PA_filter_t.loc[:,i])==0:
                zeros_contigs.append(i)

        Df_IBD_PA_filter_t = Df_IBD_PA_filter_t.drop(zeros_contigs, axis=1)
        return(Df_IBD_PA_filter_t)


    # Function for create the Unifrac distance

    def get_for_unifrac(self, Df_IBD_PA_filter_t,
                path_import_tree="data/IBD_data/Protein_results/output_tree_proteins_IBD_correct_weights_fin_D_2.nwk", 
                path_writing_table="data/IBD_data/Protein_results/table_IBD_biom_weights_D_3.biom", 
                path_write_tree="data/IBD_data/Protein_results/tree_IBD_protein_weights_D_3.nwk"):


        new_tree_protein_min5 = TreeNode.read(path_import_tree)


        table2 = biom.table.Table(Df_IBD_PA_filter_t.values, observation_ids=list(Df_IBD_PA_filter_t.index), sample_ids=list(Df_IBD_PA_filter_t.columns))

        res_table_IBD, res_tree_IBD = table2.align_tree(new_tree_protein_min5)

        with biom.util.biom_open(path_writing_table, 'w') as f:
            res_table_IBD.to_hdf5(f, generated_by='MyScript')

        res_tree_IBD.write(path_write_tree)


        start = time.time()
        Unifrac_unweighted_IBD = unifrac.unweighted_fp32(path_writing_table, path_write_tree)
        #Unifrac_unweighted_IBD = unifrac.unweighted(res_table_IBD, res_tree_IBD)

        print("tot time for running: ", time.time()-start)

        Df_unifrac_IBD = Unifrac_unweighted_IBD._data
        Df_unifrac_IBD = pd.DataFrame(Df_unifrac_IBD, columns = Unifrac_unweighted_IBD._ids)
        Df_unifrac_IBD.index = Unifrac_unweighted_IBD._ids

        UT_DF_unifrac_IBD = Df_unifrac_IBD.copy()
        mask_IBD = np.triu(np.ones(UT_DF_unifrac_IBD.shape, dtype=bool))
        UT_DF_unifrac_IBD = UT_DF_unifrac_IBD.mask(mask_IBD, 1)

        return(UT_DF_unifrac_IBD)

    def construct_virus_clusters(self, UT_DF_unifrac_IBD1, treshold = 0.5, pathway_1 = "", pathway_2 = ""):

        res_net_IBD_VC1, G_network_IBD_VC1 = self.create_network_from_unifrac_distance(UT_DF_unifrac_IBD1, treshold, 0)
        Consensus_t_IBD_VC1 = self.get_networks(res_net_IBD_VC1, G_network_IBD_VC1, unweighted = False)

        IBD_tree_df_VC1 = self.construct_tree_df(Consensus_t_IBD_VC1, is_protein_clustering=False)
        IBD_tree_df_VC1.to_csv(pathway_1)

        tree_fin_VC1 = self.Construct_tree_consensus(IBD_tree_df_VC1)
        tree_fin2_VC1 = Phylo.read(StringIO(str(tree_fin_VC1[0])), "newick")
        Phylo.write(tree_fin2_VC1, pathway_2, "newick")
        return(tree_fin_VC1, IBD_tree_df_VC1)





    def wrap_function_PA_unifrac(self, Prot_SC_tree_df1, DF_proteins2, DF_proteins, hierarchy_protein_filtering = [], 
                                 hierarchy_protein_filtering_B = True, lev = "lev10",
                                 path_import_tree="data/IBD_data/Protein_results/output_tree_proteins_IBD_correct_weights_fin_D_2.nwk", 
                                 path_writing_table="data/IBD_data/Protein_results/table_IBD_biom_weights_D_3.biom", 
                                 path_write_tree="data/IBD_data/Protein_results/tree_IBD_protein_weights_D_3.nwk",
                                 pathway_1_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/trees/",
                                 pathway_2_1 = "data/IBD_data/contig_data/VCs_weights/test_parameters/hierarchy_df/",
                                 final_path_2 = "data/IBD_data/contig_data/VCs_weights/test_parameters/result_abundance/",
                                 minimum_number = 0):

        
        '''This function is a wrap function, it accept the pathway of the newick tree, the dataframe of the hierarchy,
        and the pathway of where to store the biom table dataframe and the tree associated with the biom table, 
        the pathway of where to store the results, that are the virus contigs, PCs presence/absence, and the unifrac 
        distances between virus contigs'''


        Count_lev10 = Counter(Prot_SC_tree_df1[lev]) 

        for minimum_protein in hierarchy_protein_filtering:

            print("########### ------ starting the computation ------ #############")

            remove_low_protein_net = []
            for i,j in Count_lev10.items():
                if j<minimum_protein:
                    remove_low_protein_net.append(i)

            remove_prot = []

            O = 0
            for i in remove_low_protein_net:
                O+=1
                S1 = Prot_SC_tree_df1[Prot_SC_tree_df1[lev]==i]
                remove_prot.extend(S1.index)

            print("---Construct The Dataset---")
            Prot_SC_tree_df_after_filtering = Prot_SC_tree_df1.drop(remove_prot)
            print("---Construct The Presence/Absence---")
            Prot_SC_tree_df_filter = self.presence_absence(DF_proteins2 = DF_proteins2,DF_proteins=DF_proteins, Prot_SC_tree_df = Prot_SC_tree_df_after_filtering, minimum_number = minimum_number)
            print("---Construct The Unifrac Distance---")
            unifrac_distance = self.get_for_unifrac(Df_IBD_PA_filter_t = Prot_SC_tree_df_filter,
                                              path_import_tree=path_import_tree, 
                                              path_writing_table=path_writing_table, 
                                              path_write_tree=path_write_tree)


            number_of_proteins = (
                f"__number_of_proteins_{len(Prot_SC_tree_df_after_filtering.index)}"
                f"_number_of_PC_{len(Prot_SC_tree_df_after_filtering['lev0'].unique())}"
                f"_number_of_protein_level_{len(Prot_SC_tree_df1.columns) - 1}__"
            )

            final_path_pa = Path(final_path_2) / f"df_PA_{minimum_protein}{number_of_proteins}.csv.gz"
            final_path_unifrac = Path(final_path_2) / f"df_unifrac_{minimum_protein}{number_of_proteins}.csv.gz"

            unifrac_distance.to_csv(final_path_unifrac, compression="gzip")
            Prot_SC_tree_df_filter.to_csv(final_path_pa, compression="gzip")
    
            
            
        
    
    def wrap_function_VC_abundance_from_Calculated_unifrac(self, final_path, save = False, lev_agg = "lev0"):
        
        
        for tresh in tresholds_values:
            pathway_1 = Path(pathway_1_1) / f"tree_VC_minimum_protein_{minimum_protein}_treshold_{tresh}.csv"
            pathway_2 = Path(pathway_2_1) / f"df_VC_minimum_protein_{minimum_protein}_treshold_{tresh}.csv"

        
            tree_df_VC2, IBD_tree_df_VC2 = construct_virus_clusters(UT_DF_unifrac_IBD1 = unifrac_distance, treshold = tresh, 
                                                                                  pathway_1 = pathway_1, pathway_2 = pathway_2)


            number_of_proteins = (
                f"__number_of_proteins_{len(Prot_SC_tree_df_after_filtering.index)}"
                f"_number_of_PC_{len(Prot_SC_tree_df_after_filtering['lev0'].unique())}"
                f"_number_of_protein_level_{len(Prot_SC_tree_df1.columns) - 1}"
                f"_number_of_VC_{len(IBD_tree_df_VC2['lev0'].unique())}"
                f"_number_of_VC_level_{len(IBD_tree_df_VC2.columns) - 1}__"
            )

            final_path = Path(final_path_1) / f"df_abundance_VC_{minimum_protein}_treshold_{tresh}{number_of_proteins}.csv"

        
            aggregate_VC_abundance = aggregate(Virus_contig_IBD1, IBD_tree_df_VC2, lev)
            aggregate_VC_abundance_t = aggregate_VC_abundance.transpose()

            filter_aggregate_VC_abundance_t = aggregate_VC_abundance_t.loc[list(set(aggregate_VC_abundance_t.index).intersection(metadata_IBD.index))]
            filter_aggregate_VC_abundance_t["disease"] = metadata_IBD["Disease_Type"].loc[filter_aggregate_VC_abundance_t.index]
            if save:
                filter_aggregate_VC_abundance_t.to_csv(final_path)
            
     
    def call_wrap_wrap_function_VC_abundance_from_Protein_Clusters(self):
        self.wrap_function_VC_abundance_from_Protein_Clusters(Prot_SC_tree_df1 = self.Prot_SC_tree_df1, DF_proteins2= self.DF_proteins2,DF_proteins= self.DF_proteins, Virus_contig_IBD1 = self.Virus_contig_IBD1, metadata_IBD = self.metadata_IBD, hierarchy_protein_filtering = self.hierarchy_protein_filtering, hierarchy_protein_filtering_B = self.hierarchy_protein_filtering_B,
                                                              tresholds_values = self.tresholds_values, lev = self.lev,
                                                        path_import_tree=self.path_import_tree, 
                                                        path_writing_table=self.path_writing_table, 
                                                        path_write_tree=self.path_write_tree,
                                                        pathway_1_1 = self.pathway_1_1,
                                                        pathway_2_1 =self.pathway_2_1,
                                                        final_path_1 =self.final_path_1,
                                                        minimum_number = self.minimum_number)
    
    
    def call_wrap_wrap_function_PA_unifrac(self):
        
        self.wrap_function_PA_unifrac(Prot_SC_tree_df1 = self.Prot_SC_tree_df1, DF_proteins2= self.DF_proteins2,DF_proteins= self.DF_proteins, hierarchy_protein_filtering = self.hierarchy_protein_filtering, hierarchy_protein_filtering_B = self.hierarchy_protein_filtering_B, lev = self.lev,
                                                        path_import_tree=self.path_import_tree, 
                                                        path_writing_table=self.path_writing_table, 
                                                        path_write_tree=self.path_write_tree,
                                                        pathway_1_1 = self.pathway_1_1,
                                                        pathway_2_1 =self.pathway_2_1,
                                                        final_path_2 =self.final_path_2,
                                                        minimum_number = self.minimum_number)


def prune_recursive(node, tips_to_remove):
    if node.is_terminal():
        if node.name in tips_to_remove:
            return None  # Remove this tip
        else:
            return node  # Keep other tips
    else:
        # Recursively process child nodes
        new_children = []
        for child in node.clades:
            new_child = prune_recursive(child, tips_to_remove)
            if new_child:
                new_children.append(new_child)
        if new_children:
            node.clades = new_children
            return node
        else:
            return None
