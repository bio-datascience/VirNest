"""
VirNest Pipeline Execution
==========================

Complete pipeline execution module for the VirNest viral genome clustering pipeline.

This module contains both the core pipeline orchestration logic and high-level execution
functions, providing a unified interface for running VirNest with default or custom parameters.

Pipeline Steps:
    1. Protein Clustering: Build hierarchical clusters from protein similarity networks
    2. Matrix Generation: Create count or presence/absence matrices for viral genomes
    3. Distance Calculation: Compute phylogenetic or similarity-based distances
    4. Viral Clustering: Group genomes into viral operational taxonomic units (vOTUs)

Functions:
    Core Pipeline (internal orchestration):
        compute_protein_clusters: Hierarchical clustering of protein similarity data using nSBM
        compute_presence_absence: Generate genome-by-protein matrices for distance calculations
        compute_distance: Calculate pairwise distances (UniFrac, Jaccard, Cosine) between genomes
        compute_votu: Create viral taxonomic units from distance matrices using thresholds
    
    High-Level Execution (public interface):
        run_virnest: Execute pipeline with default configuration settings
        run_virnest_custom: Execute pipeline with custom parameters and validation

Classes:
    VirNestLogger: Rich-styled logging with colored panels for different message types

Architecture:
    This module focuses on pipeline execution logic:
    - Data loading and preprocessing
    - VirNest core algorithm orchestration  
    - File I/O and intermediate result management
    - Error handling for pipeline steps
    - High-level execution with configuration management
    
    UI concerns (progress tracking, user interaction) are handled by cli.py

Dependencies:
    - VirNest: Core clustering algorithms and distance calculations
    - pandas: Data manipulation and CSV/matrix operations
    - pathlib: Cross-platform file path handling
    - Bio.Phylo: Newick tree file operations for phylogenetic methods
    - utils.config: Configuration and directory management
    - utils.virnest_shared_utils: Shared utility functions for distance metrics
"""

from __future__ import annotations
from datetime import datetime
from io import StringIO
import json
from virnest import __version__
from rich.console import Console
from rich.panel import Panel
from rich.text import Text
from rich.rule import Rule
import pandas as pd
from Bio import Phylo

import sys
import os
import time
from pathlib import Path
from typing import Optional, List


from .utils.config import (
    VirNestConfig,
    get_global_config,
    set_output_dir,
)
from .utils.virnest_shared_utils import sorted_listdir
from .utils.virnest_shared_utils import (
    default_votu_thresholds,
    get_distance_name,
    show_welcome_banner,
    get_matrix_type_description,
    get_distance_description,
    should_use_weighted_unifrac,
    should_use_count_matrix,
    validate_distance_type,
)
from .utils.ui import display_config_and_command, VirNestProgressTracker

from .preprocessing.compute_protein_similarity import main as compute_protein_similarity_main
from .preprocessing.generate_genome_matrix import run_generate_genome_matrix
from .preprocessing.predict_genes import run_prodigal


def ensure_parent_dir(path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path

from . import VirNest
from .annotation import (
    load_reference_taxonomy,
    annotate_votu_df,
    majority_vote_taxonomy,
    aggregate_votu_abundance,
)


from pathlib import Path

def show_params_help():
    """
    Display VirNest parameters help with proper tables and formatting.
    """
    console.print()
    console.rule("[bold cyan]VirNest Parameters Guide[/bold cyan]", style="cyan")
    console.print()
    
    # Inputs/Outputs Panel with table
    io_table = Table(show_header=False, box=None, padding=(0, 1))
    io_table.add_column("Name", width=20)
    io_table.add_column("Description", width=50)
    
    io_table.add_row("[bold]REQUIRED INPUTS[/bold]", "")
    io_table.add_row("[bold yellow]protein_network[/bold yellow]", "Path to protein similarity file [dim](.m8)[/dim]")
    io_table.add_row("[bold yellow]protein_mapping[/bold yellow]", "Path to protein-to-contig mapping [dim](.csv)[/dim]")
    io_table.add_row("[bold yellow]output_dir[/bold yellow]", "Directory for results")
    io_table.add_row("", "")
    io_table.add_row("[bold]PIPELINE OUTPUTS[/bold]", "")
    io_table.add_row("[cyan]protein_clusters/[/cyan]", "Hierarchical protein clustering results")
    io_table.add_row("[cyan]matrices/[/cyan]", "Count or presence/absence matrices")
    io_table.add_row("[cyan]distances/[/cyan]", "Pairwise distance calculations")
    io_table.add_row("[cyan]votu/[/cyan]", "Viral clustering results and trees")

    io_panel = Panel(
        io_table,
        title="[bold]INPUTS & OUTPUTS[/bold]",
        border_style="cyan",
        padding=(1, 1)
    )
    console.print(io_panel)
    console.print()
    
    # Core Algorithm Panel with table
    alg_table = Table(show_header=False, box=None, padding=(0, 1))
    alg_table.add_column("Parameter", width=20)
    alg_table.add_column("Description", width=50)
    
    alg_table.add_row("[bold yellow]multigraph[/bold yellow]", "Graph model [dim](--multigraph or --single-tree)[/dim]")
    alg_table.add_row("", "Default: True [dim](recommended)[/dim]")
    alg_table.add_row("", "")
    alg_table.add_row("[bold yellow]distance_type[/bold yellow]", "Distance metric [dim](--distance-type, -d)[/dim]")
    alg_table.add_row("", "Options: unifrac_weighted, unifrac_unweighted,")
    alg_table.add_row("", "         jaccard, cosine")
    alg_table.add_row("", "Default: unifrac_unweighted")
    alg_table.add_row("", "[dim]Note: Automatically selects matrix type[/dim]")

    algorithm_panel = Panel(
        alg_table,
        title="[bold]CORE ALGORITHM SETTINGS[/bold]",
        border_style="cyan",
        padding=(1, 1)
    )
    console.print(algorithm_panel)
    console.print()
    
    # Step Parameters Panel with table
    steps_table = Table(show_header=False, box=None, padding=(0, 1))
    steps_table.add_column("Parameter", width=25)
    steps_table.add_column("Description", width=45)
    
    steps_table.add_row("[bold cyan]STEP 1: PROTEIN CLUSTERING[/bold cyan]", "")
    steps_table.add_row("[bold yellow]protein_network_threshold[/bold yellow]", "Min proteins for connections [dim](--protein-network-threshold)[/dim]")
    steps_table.add_row("", "Default: 2")
    steps_table.add_row("[bold yellow]e_value[/bold yellow]", "E-value cutoff [dim](--e-value)[/dim]")
    steps_table.add_row("", "Default: 1e-5")
    steps_table.add_row("[bold yellow]bit_score[/bold yellow]", "Bit score threshold [dim](--bit-score)[/dim]")
    steps_table.add_row("", "Default: 50")
    steps_table.add_row("[bold yellow]random_seed[/bold yellow]", "Reproducibility seed [dim](--seed)[/dim]")
    steps_table.add_row("", "Default: 42")
    steps_table.add_row("[bold yellow]weighted_proteins[/bold yellow]", "Use weighted protein clustering [dim](--weighted-proteins/--unweighted-proteins)[/dim]")
    steps_table.add_row("", "Default: True")
    steps_table.add_row("", "")
    
    steps_table.add_row("[bold cyan]STEP 2: MATRIX GENERATION[/bold cyan]", "")
    steps_table.add_row("[bold yellow]min_protein_thresholds[/bold yellow]", "Cluster size filter for single-tree mode [dim](--min-protein-thresholds)[/dim]")
    steps_table.add_row("", "Default: [2]")
    steps_table.add_row("", "[dim]Only active in single-tree mode[/dim]")
    steps_table.add_row("", "")
    
    steps_table.add_row("[bold cyan]STEP 4: VIRAL CLUSTERING[/bold cyan]", "")
    steps_table.add_row("[bold yellow]votu_thresholds[/bold yellow]", "Distance thresholds [dim](--votu-thresholds, -vt)[/dim]")
    steps_table.add_row("", "Default: [0.8]")
    steps_table.add_row("[bold yellow]min_votu_size[/bold yellow]", "Minimum vOTU size [dim](--min-votu-size)[/dim]")
    steps_table.add_row("", "Default: 0")
    steps_table.add_row("[bold yellow]weighted_vOTU[/bold yellow]", "Use weighted vOTU clustering [dim](--weighted-votu/--unweighted-votu)[/dim]")
    steps_table.add_row("", "Default: False")
    steps_table.add_row("[bold yellow]weighted_tree[/bold yellow]", "Use weighted tree construction [dim](--weighted-tree/--unweighted-tree)[/dim]")
    steps_table.add_row("", "Default: True")

    steps_panel = Panel(
        steps_table,
        title="[bold]PIPELINE PARAMETERS[/bold]",
        border_style="cyan",
        padding=(1, 1)
    )
    console.print(steps_panel)
    console.print()
    
    # Usage Panel
    usage_content = """[bold]Basic usage (all defaults):[/bold]
python run_virnest.py

[bold]Custom parameters:[/bold]
python run_virnest.py --distance-type jaccard --single-tree
python run_virnest.py --votu-thresholds 0.1 0.2 0.3
python run_virnest.py -d cosine --weighted-votu --min-votu-size 5

[bold]Multiple options (single line):[/bold]
python run_virnest.py --distance-type jaccard --single-tree --votu-thresholds 0.1 0.2 --min-protein-thresholds 2 5 --weighted-votu --output-dir results"""

    # Print usage examples without panel (so no | characters get copied)
    console.print("[bold]USAGE EXAMPLES[/bold]")
    console.print()
    console.print(usage_content)
    console.print()


class VirNestLogger:
    """
    Custom logger with Rich-styled formatting panels.
    
    Provides colored logging output using Rich panels for better visual distinction
    between different message types (info, success, error). Each message type has
    its own color scheme and styling.
    
    Methods:
        info(message, title): Display informational messages in blue panels
        success(message, title): Display success messages in green panels  
        error(message, title): Display error messages in red panels and exit
        
    Example:
        >>> logger = VirNestLogger()
        >>> logger.info("Pipeline starting...")
        >>> logger.success("Analysis completed!")
        >>> logger.error("File not found")  # This will exit the program
    """
    
    def __init__(self):
        self.console = Console()
    
    def info(self, message: str, title: str = "INFO"):
        """Log informational messages with a blue panel."""
        self.console.print(Panel(
            Text(message, style="bold white"),
            title=f"[bold blue]{title}[/bold blue]",
            border_style="blue",
            padding=(1, 2)
        ))
    
    def success(self, message: str, title: str = "SUCCESS"):
        """Log success messages with a green panel."""
        self.console.print(Panel(
            Text(message, style="bold white"),
            title=f"[bold green]{title}[/bold green]",
            border_style="green",
            padding=(1, 2)
        ))
    
    def warning(self, message: str, title: str = "WARNING"):
        """Log warnings with a yellow panel; the pipeline continues."""
        self.console.print(Panel(
            Text(message, style="bold white"),
            title=f"[bold yellow]{title}[/bold yellow]",
            border_style="yellow",
            padding=(1, 2)
        ))

    def error(self, message: str, title: str = "ERROR"):
        """Log error messages with a red panel and exit."""
        self.console.print(Panel(
            Text(message, style="bold white"),
            title=f"[bold red]{title}[/bold red]",
            border_style="red",
            padding=(1, 2)
        ))
        sys.exit(1)


# Initialize logger
logger = VirNestLogger()

# Initialize console for beautiful output
console = Console(width=80)


def save_run_parameters(config: VirNestConfig, command: str = None):
    """
    Save run parameters and configuration to a log file for reproducibility.

    Creates a comprehensive log of all parameters used in the VirNest run,
    including timestamp, command used, and all configuration values.

    Args:
        config (VirNestConfig): The configuration object with all parameters
        command (str, optional): The command line used to run VirNest
    """

    if config.params.use_reference:
        protein_similarity_file = config.intermediate_paths.MMSEQS2_OUTPUT_MERGED
        protein_mapping_file = config.intermediate_paths.MERGED_PROTEIN2CONTIG
    else:
        protein_similarity_file = config.intermediate_paths.MMSEQS2_OUTPUT
        protein_mapping_file = config.intermediate_paths.PA_MATRIX

    # Create log entry
    log_entry = {
        "timestamp": datetime.now().isoformat(),
        "virnest_version": __version__,
        "command": command,
        "parameters": {
            "algorithm": {
                "distance_type": config.params.distance_type,
                "multigraph": config.params.multigraph,
                "weighted_proteins": config.params.weighted_proteins,
                "weighted_vOTU": config.params.weighted_vOTU,
                "weighted_tree": config.params.weighted_tree,
                "random_seed": config.params.seed_
            },
            "protein_clustering": {
                "protein_network_threshold": config.params.protein_network_threshold,
                "e_value": config.params.e_value,
                "bit_score": config.params.bit_score,
                "min_component_size": config.params.min_protein_component_size
            },
            "matrix_generation": {
                "use_count_matrix": should_use_count_matrix(config.params.distance_type),
                "min_protein_thresholds": config.params.min_prot_in_procs
            },
            "distance_calculation": {
                "distance_metric": get_distance_name(config.params.distance_type),
                "description": get_distance_description(config.params.distance_type),
                "matrix_type": get_matrix_type_description(config.params.distance_type),
                "weighted_unifrac": should_use_weighted_unifrac(config.params.distance_type)
            },
            "viral_clustering": {
                "vOTU_thresholds": config.params.vOTU_thresholds,
                "min_votu_size": config.params.min_votu_size
            }
        },
        "input_files": {
            "protein_network": str(protein_similarity_file),
            "protein_mapping": str(protein_mapping_file),
        },
        "output_directory": str(config.output_paths.VIRNEST_OUTPUT_DIR)
    }

    log_file = config.output_paths.VIRNEST_OUTPUT_DIR / "virnest_run_log.json"
    log_file.parent.mkdir(parents=True, exist_ok=True)

    with open(log_file, "w") as f:
        json.dump(log_entry, f, indent=2)

    return str(log_file)

def read_protein_mapping(path: str) -> pd.DataFrame:
    """Protein-to-contig mapping with columns protein_id and contig_id: comma- or tab-separated,
    optionally gzipped. Warns about duplicated protein_id rows."""
    import gzip
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        header = handle.readline()
    sep = "\t" if header.count("\t") > header.count(",") else ","
    df = pd.read_csv(path, sep=sep)
    missing = [c for c in ("protein_id", "contig_id") if c not in df.columns]
    if missing:
        raise ValueError(f"protein mapping {path}: missing column(s) {', '.join(missing)} "
                         f"(found: {', '.join(map(str, df.columns))})")
    dup = int(df["protein_id"].duplicated().sum())
    if dup:
        console.print(f"[yellow]Note:[/yellow] {dup} duplicated protein_id rows in {Path(path).name}.")
    return df


def compute_protein_clusters(protein_network: str, multigraph: bool, e_value: float, 
                                    bit_score: int, protein_network_threshold: int, min_component_size: int,
                                    random_seed: int, distance_type: str) -> Tuple[str, str]:
    """
    Perform hierarchical clustering of protein similarity data.
    
    This function builds a network from protein similarity data and performs
    hierarchical clustering to group similar proteins together. The clustering
    results are used downstream for genome distance calculations.
    
    Args:
        protein_network (str): Path to protein similarity file (.m8, .csv, .tsv)
        multigraph (bool): Whether to use multigraph mode for clustering
        e_value (float): E-value threshold for filtering similarities
        bit_score (int): Bit score threshold for filtering similarities
        protein_network_threshold (int): Minimum proteins required for connections
        min_component_size (int): Minimum size for connected components
        random_seed (int): Random seed for reproducible clustering
        distance_type (str): Distance metric type (affects output format)
        
    Returns:
        Tuple[str, str]: Paths to (cluster_dataframes_dir, tree_files_dir)
        
    Raises:
        ValueError: If input file format is not supported
    """

    # Get current config directories
    config = get_global_config()
    
    if config.params.use_reference:
        protein_similarity_file = config.intermediate_paths.MMSEQS2_OUTPUT_MERGED
        protein_mapping_file = config.intermediate_paths.MERGED_PROTEIN2CONTIG
    else:
        protein_similarity_file = config.intermediate_paths.MMSEQS2_OUTPUT
        protein_mapping_file = config.intermediate_paths.PA_MATRIX
    
    PCS_DF_DIR = config.output_paths.PCS_DF_DIR
    PCS_TREE_DIR = config.output_paths.PCS_TREE_DIR
    
    # File loading and processing
    protein_file = Path(protein_network)
    name = protein_file.name.lower()
    comp = 'gzip' if name.endswith('.gz') else None
    base = name[:-3] if comp else name
    if base.endswith(('.m8', '.tab', '.tsv', '.txt')):
        sep = '\t'
    elif base.endswith('.csv'):
        sep = ','
    else:
        raise ValueError(f"Unsupported protein-network file {protein_file.name!r}: expected "
                         ".m8, .tab, .tsv, .txt (tab-separated) or .csv, optionally gzipped")
    
    # Load and process data
    pro_pro_net = pd.read_csv(protein_file, sep=sep, compression=comp, header=None)
    
    if "E-value" not in pro_pro_net.columns:
        if len(pro_pro_net.columns) == 13:
            pro_pro_net.set_index(0, inplace=True)
        columns_name = [
            "Query accession", "Target accession", "Sequence identity", "Length",
            "Mismatches", "Gap openings", "Query start", "Query end", "Target start",
            "Target end", "E-value", "Bit score"
        ]
        pro_pro_net.columns = columns_name
    
    # Filter data
    protein_eval = pro_pro_net[pro_pro_net["E-value"] <= e_value]
    protein_filtered = protein_eval[protein_eval["Bit score"] >= bit_score]
    
    # Build network
    network_constructor = VirNest.Construct_Network(
        protein_filtered, treshold=min_component_size, min_prot_per_component=min_component_size
    )
    network_constructor.create_Protein_network()
    _comps = network_constructor.ALL_networks
    _kept = sum(len(c) for c in _comps["greater_1000"])
    _dropped = sum(len(c) for c in _comps["lower_1000"])
    if not _comps["greater_1000"]:
        raise ValueError(f"no protein-network component has at least {min_component_size} proteins "
                         f"({_dropped} proteins in total): nothing to cluster. Use more contigs, or a smaller "
                         f"minimum component size (run-network --min-protein-component-size).")
    if _dropped:
        console.print(f"[yellow]Note:[/yellow] {_dropped} of {_kept + _dropped} proteins are in protein-network "
                      f"components with fewer than {min_component_size} proteins and are not clustered "
                      f"({len(_comps['greater_1000'])} components kept).")
    
    # Clustering
    analyzer = VirNest.Network_clustering(
        network_constructor, seed_=random_seed, distribution_type="real-exponential", unweighted=not config.params.weighted_proteins
    )
    analyzer.get_hierarchy()
    
    # Optimized protein clustering: create only what's needed for each distance type
    tree_builder = VirNest.Contruct_tree(analyzer)
    
    PCS_DF_DIR = Path(PCS_DF_DIR)
    PCS_TREE_DIR = Path(PCS_TREE_DIR)
    PCS_DF_DIR.mkdir(parents=True, exist_ok=True)
    PCS_TREE_DIR.mkdir(parents=True, exist_ok=True)

    if multigraph:
        if distance_type.startswith("unifrac"):
            # UniFrac methods: Create full hierarchies + phylogenetic trees
            tree_builder.store_DFs_hierarchy(analyzer, PCS_DF_DIR)
            tree_builder.Construct_tree_consensus_MG(
                store_path_trees=PCS_TREE_DIR, store_path_dfs=PCS_DF_DIR
            )
        else:
            # Jaccard/Cosine: Create minimal cluster assignments only
            tree_builder.create_minimal_cluster_assignments(analyzer, PCS_DF_DIR)

    else:
        if distance_type.startswith("unifrac"):
            # UniFrac: Create full hierarchies + phylogenetic trees
            tree_builder.tree_df = tree_builder.construct_tree_df(
                tree_builder.output_nSBM_GT_res_hierarchy.Consensus_t_df, 
                is_protein_clustering=True
            )
            tree_builder.tree_nwk = tree_builder.Construct_tree_consensus(
                tree_builder.tree_df, lev_conTree=tree_builder.lev_conTree, 
                dir_t=tree_builder.dir_t, name=tree_builder.name, 
                weighted_tree=tree_builder.weighted_tree
            )
            tree_fin = Phylo.read(StringIO(str(tree_builder.tree_nwk[0])), "newick")
            tree_path = PCS_TREE_DIR / "Tree_result_PCs.nwk"
            tree_path.parent.mkdir(parents=True, exist_ok=True)
            Phylo.write(tree_fin, tree_path, "newick")
            
            # Save full hierarchy DataFrame
            df_path = PCS_DF_DIR / "DF_result_PCs.csv.gz"
            df_path.parent.mkdir(parents=True, exist_ok=True)
            tree_builder.tree_df.to_csv(df_path, compression="gzip")
        else:
            # Jaccard/Cosine: Create minimal cluster assignments only
            tree_builder.create_minimal_cluster_assignments(analyzer, PCS_DF_DIR)
    
    return str(PCS_DF_DIR), str(PCS_TREE_DIR)


def compute_presence_absence(protein_mapping: str, multigraph: bool, pc_path: str,
                                    protein_network_threshold: int, distance_type: str, min_protein_thresholds: List[int]) -> str:
    """
    Generate matrices from protein clusters and genome mapping.
    
    Creates matrices showing which protein clusters are present in which genomes.
    The matrix type (count vs presence/absence) is automatically selected based
    on the distance metric being used.
    
    Args:
        protein_mapping (str): Path to protein-to-genome mapping file
        multigraph (bool): Whether using multigraph clustering mode
        pc_path (str): Path to protein clustering results directory
        protein_network_threshold (int): Minimum proteins threshold
        distance_type (str): Distance metric (determines matrix type)
        min_protein_thresholds (List[int]): Minimum protein thresholds for single-tree mode
        
    Returns:
        str: Path to generated presence/absence matrices directory
    """

    # Get current config and the correct PA directory based on distance type
    config = get_global_config()
    PA_DIR = config.get_pa_output_dir(distance_type)
    use_count = should_use_count_matrix(distance_type)
    
    # Load protein mapping
    df_proteins = read_protein_mapping(protein_mapping)
    
    pc_path_obj = Path(pc_path)
    PA_DIR.mkdir(parents=True, exist_ok=True)
    
    if multigraph:
        if distance_type.startswith("unifrac"):
            # UniFrac: Process multiple hierarchy files (original method)
            hierarchy_files = [f for f in sorted_listdir(pc_path_obj) if f.endswith('.csv') or f.endswith('.gz')]
            
            for df_n in hierarchy_files:
                name = f"DF_Presence_Absence_MG_{df_n}"
                prot_hierarchy = pd.read_csv(pc_path_obj / df_n, index_col=0)
                
                vir_obj = VirNest.Distance_calculation(
                    DF_proteins=df_proteins, Protein_hierarchy=prot_hierarchy,
                    df_biom_save="", tree_biom_save="", treshold=protein_network_threshold,
                    levPA_T="lev_final", levPA="lev0", tree_nwk_estimated="", 
                    distance_type=distance_type  
                )
                vir_obj.save_PA_MG(Pathway=PA_DIR, name=name)
        else:
            # Jaccard/Cosine: Process component-wise files (same as UniFrac)
            hierarchy_files = [f for f in sorted_listdir(pc_path_obj) if f.endswith('.csv') or f.endswith('.gz')]
            
            for df_n in hierarchy_files:
                name = f"DF_Presence_Absence_MG_{df_n}"
                prot_hierarchy = pd.read_csv(pc_path_obj / df_n, index_col=0)
                
                vir_obj = VirNest.Distance_calculation(
                    DF_proteins=df_proteins, Protein_hierarchy=prot_hierarchy,
                    df_biom_save="", tree_biom_save="", treshold=protein_network_threshold,
                    levPA_T="lev_final", levPA="lev0", tree_nwk_estimated="", 
                    distance_type=distance_type  
                )
                vir_obj.save_PA_MG(Pathway=PA_DIR, name=name)
    else:
        if distance_type.startswith("unifrac"):
            # UniFrac: Process single hierarchy file (original method)
            pc_file = pc_path_obj / "DF_result_PCs.csv.gz" if pc_path_obj.is_dir() else pc_path_obj
            tree_df = pd.read_csv(pc_file, index_col=0)
            levPA_T = tree_df.columns[-1]
        else:
            # Jaccard/Cosine: Process component-wise files (same as UniFrac)
            hierarchy_files = [f for f in sorted_listdir(pc_path_obj) if f.endswith('.csv') or f.endswith('.gz')]
            if hierarchy_files:
                # Combine all component files for single-tree mode
                # Protein-cluster labels restart in every component (0, 1, ...); prefix them with
                # the component index so that clusters of different components stay distinct.
                combined_dfs = []
                for k, file_name in enumerate(hierarchy_files):
                    df = pd.read_csv(pc_path_obj / file_name, index_col=0)
                    df = df.apply(lambda col: col.map(lambda v: v if pd.isna(v) else f"c{k}_{v}"))
                    combined_dfs.append(df)
                
                if combined_dfs:
                    tree_df = pd.concat(combined_dfs, ignore_index=False)
                    levPA_T = tree_df.columns[-1]
                else:
                    tree_df = pd.DataFrame(columns=['lev0'])
                    levPA_T = "lev0"
            else:
                # Fallback: create empty DataFrame
                tree_df = pd.DataFrame(columns=['lev0'])
                levPA_T = "lev0"
        
        for i in min_protein_thresholds:
            name = f"DF_Presence_absence_treshold_{i}.csv.gz"
            vir_obj = VirNest.Distance_calculation(
                DF_proteins=df_proteins, Protein_hierarchy=tree_df,
                df_biom_save="", tree_biom_save="", treshold=i,
                levPA_T=levPA_T, levPA="lev0", tree_nwk_estimated="", 
                distance_type=distance_type  
            )
            vir_obj.save_PA(Pathway=PA_DIR, name=name)
    
    _report_contigs_without_clusters(PA_DIR, df_proteins)
    return str(PA_DIR)


def compute_distance(protein_mapping: str, multigraph: bool, pa_path: str, 
                            tree_path: str, protein_network_threshold: int, distance_type: str,
                            weighted_unifrac: bool, use_count: bool) -> str:
    """
    Calculate distances between viral genomes using specified distance metric.
    
    Computes pairwise distances between genomes based on their protein content
    and phylogenetic relationships. Supports multiple distance metrics including
    UniFrac (weighted/unweighted), Jaccard, and Cosine similarity.
    
    Args:
        protein_mapping (str): Path to protein-to-genome mapping file
        multigraph (bool): Whether using multigraph clustering mode
        pa_path (str): Path to presence/absence matrices directory
        tree_path (str): Path to phylogenetic trees directory
        protein_network_threshold (int): Minimum proteins threshold
        distance_type (str): Distance metric to calculate
        weighted_unifrac (bool): Whether to use weighted UniFrac
        use_count (bool): Whether to use count data vs presence/absence
        
    Returns:
        str: Path to computed distance matrices directory
    """
    
    step_start_time = time.time()
    
    # Load protein mapping
    df_proteins = read_protein_mapping(protein_mapping)
    
    # Get the correct output directory using config
    config = get_global_config()
    output_dir = config.get_distance_output_dir(distance_type)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Set up BIOM directories only for UniFrac
    if distance_type.startswith("unifrac"):
        BIOM_DIR = config.output_paths.BIOM_DIR
        BIOM_DIR.mkdir(parents=True, exist_ok=True)
        df_biom_save = BIOM_DIR / "df_biom_analysis.biom"
        tree_biom_save = BIOM_DIR / "tree_biom_analysis.nwk"
    else:
        df_biom_save = ""
        tree_biom_save = ""
    
    # Process PA matrices
    pa_path_obj = Path(pa_path)
    pa_files = [f for f in sorted_listdir(pa_path_obj) if f.endswith('.csv') or f.endswith('.gz')]
    
    processed_files = 0
    total_files = len(pa_files)
    fallback_files: List[str] = []   # UniFrac matrices too small for UniFrac (computed as Jaccard/cosine)
    failed_files: List[str] = []     # matrices whose distance computation raised an error
    
    for df_name in pa_files:
        df_path = pa_path_obj / df_name
        df = pd.read_csv(df_path, index_col=0, compression="gzip")
        
        # Special case handling for UniFrac distances when matrix is small
        if distance_type.startswith("unifrac"):
            if df.shape[0] < 3 or df.shape[1] < 3:
                
                # Create a temporary distance object to use _configure_distance_settings
                temp_distance_obj = VirNest.Distance_calculation(
                    DF_proteins=df_proteins, 
                    Protein_hierarchy="",
                    df_biom_save="", 
                    tree_biom_save="",
                    treshold=protein_network_threshold, 
                    tree_nwk_estimated="",
                    distance_type="jaccard" if distance_type == "unifrac_unweighted" else "cosine"
                )
                
                # Calculate distance using the appropriate fallback method
                fallback_type = "jaccard" if distance_type == "unifrac_unweighted" else "cosine"
                distance_matrix = temp_distance_obj.calculate_Jaccard_or_Cosine(df, temp_distance_obj.use_count)
                
                # Save the result with appropriate naming
                output_filename = f"Unifrac_{df_name}"  # Keep UniFrac naming for consistency
                output_file = output_dir / output_filename
                Path(output_file).parent.mkdir(parents=True, exist_ok=True)
                output_file = ensure_parent_dir(output_file)
                distance_matrix.to_csv(output_file, compression="gzip")
                fallback_files.append(df_name)

                processed_files += 1
                continue
        else:
            # For Jaccard/Cosine, use the original threshold
            if df.shape[0] < 1 or df.shape[1] < 1:
                continue
        
        # Set tree file for UniFrac only
        tree_file = ""
        if distance_type.startswith("unifrac"):
            if multigraph:
                tree_id = df_name.split("_Presence_Absence_MG_")[1].split(".")[0]
                tree_file = Path(tree_path) / f"TreeOF_{tree_id}.nwk"
            else:
                tree_file = Path(tree_path) / "Tree_result_PCs.nwk"
        
        try:
            # Allow debug output to show UniFrac calculation details
            distance_obj = VirNest.Distance_calculation(
                DF_proteins=df_proteins, 
                Protein_hierarchy="",
                df_biom_save=df_biom_save, 
                tree_biom_save=tree_biom_save,
                treshold=protein_network_threshold, 
                tree_nwk_estimated=tree_file,
                distance_type=distance_type  
            )
            
            # Handle different distance types
            if distance_type.startswith("unifrac"):
                # For UniFrac distances, use the standard method
                distance_obj.save_Unifrac(Df_PA=df, Pathway=output_dir, name=f"Unifrac_{df_name}")
            else:
                # For jaccard and cosine, calculate and save manually
                distance_matrix = distance_obj.calculate_Jaccard_or_Cosine(df, use_count)
                output_filename = f"Distance_{distance_type}_{df_name}"
                output_file = output_dir / output_filename
                Path(output_file).parent.mkdir(parents=True, exist_ok=True)
                output_file = ensure_parent_dir(output_file)
                distance_matrix.to_csv(output_file, compression="gzip")
                
        except Exception as e:
            print(f"Warning: could not compute distances for {df_name!r}: {e}")
            failed_files.append(f"{df_name}: {type(e).__name__}: {e}")
            continue

        processed_files += 1

    _report_distance_step(output_dir, distance_type, total_files, fallback_files, failed_files)
    return str(output_dir)


def _report_contigs_without_clusters(pa_dir: Path, df_proteins: pd.DataFrame) -> None:
    """List contigs of the protein mapping that are in no presence/absence matrix (none of their proteins
    is in a protein cluster, e.g. all in components below the minimum size); they cannot be in a vOTU."""
    in_matrices = set()
    for f in sorted_listdir(pa_dir):
        if f.endswith((".csv", ".gz")):
            in_matrices.update(map(str, pd.read_csv(Path(pa_dir) / f, index_col=0, nrows=0).columns))
    contigs = set(map(str, df_proteins["contig_id"].unique()))
    missing = sorted(contigs - in_matrices)
    path = Path(pa_dir) / "contigs_without_protein_clusters.txt"
    path.write_text("".join(f"{c}\n" for c in missing))
    if missing:
        console.print(f"[yellow]Note:[/yellow] {len(missing)} of {len(contigs)} contigs have no protein in a protein "
                      f"cluster and cannot be assigned to a vOTU; listed in {path.name}.")


def _report_unassigned(distance_dfs, df_votu: pd.DataFrame, out_dir: Path, thresh: float) -> None:
    """List the contigs of the distance matrices that are in no vOTU (no distance below the threshold,
    or a gene-sharing component removed by --min-votu-size)."""
    in_matrices = set()
    for d in distance_dfs:
        in_matrices.update(map(str, d.index))
    missing = sorted(in_matrices - set(map(str, df_votu.index)))
    path = out_dir / f"unassigned_contigs_treshold_{thresh}.txt"
    path.write_text("".join(f"{c}\n" for c in missing))
    if missing:
        console.print(f"[yellow]Note:[/yellow] {len(missing)} of {len(in_matrices)} contigs are in no vOTU at "
                      f"threshold {thresh} (no gene-sharing edge); listed in {path.name}.")


def _report_distance_step(output_dir: Path, distance_type: str, total: int,
                          fallback_files: List[str], failed_files: List[str]) -> None:
    """Print and save what the distance step did not compute as requested."""
    report = {"distance_type": distance_type, "matrices": total,
              "fallback_to_jaccard_or_cosine": fallback_files, "failed": failed_files}
    with open(Path(output_dir) / "distance_report.json", "w") as handle:
        json.dump(report, handle, indent=1)
    if fallback_files:
        console.print(f"[yellow]Note:[/yellow] {len(fallback_files)} of {total} presence/absence matrices have fewer "
                      f"than 3 rows or columns; their distances were computed as "
                      f"{'Jaccard' if distance_type == 'unifrac_unweighted' else 'cosine'} instead of UniFrac "
                      f"(file names keep the Unifrac_ prefix). See distance_report.json.")
    if failed_files:
        console.print(f"[bold yellow]Warning:[/bold yellow] distances could not be computed for {len(failed_files)} of "
                      f"{total} matrices; their contigs are missing from the vOTU step. See distance_report.json.")


def compute_votu(thresholds: List[float], multigraph: bool, distance_path: str, distance_type: str,
                 random_seed: Optional[int] = None):
    """
    Create viral operational taxonomic units (vOTUs) from distance matrices.
    
    Groups viral genomes into taxonomic units based on distance thresholds.
    This is the final step that produces the main output of VirNest analysis.
    
    Args:
        thresholds (List[float]): Distance thresholds for clustering
        multigraph (bool): Whether using multigraph clustering mode
        distance_path (str): Path to distance matrices directory
        distance_type (str): Distance metric used for clustering
        random_seed (int, optional): Seed of the vOTU nSBM fits; defaults to the run's ``--seed`` (42)
        
    Note:
        Creates both hierarchy DataFrames and phylogenetic trees for vOTUs.
        Results are saved to the vOTU output directories.
    """

    # Get current config directories
    config = get_global_config()
    seed = random_seed if random_seed is not None else getattr(config.params, "seed_", 42)
    VC_DF_DIR = config.output_paths.VC_DF_DIR
    VC_TREE_DIR = config.output_paths.VC_TREE_DIR
    
    VC_DF_DIR.mkdir(parents=True, exist_ok=True)
    VC_TREE_DIR.mkdir(parents=True, exist_ok=True)  # Always create virus_tree directory
    
    # Get distance files
    distance_path_obj = Path(distance_path)
    distance_files = [f for f in sorted_listdir(distance_path_obj) if f.endswith('.csv') or f.endswith('.gz')]
    distance_files = [f for f in distance_files if f != ".ipynb_checkpoints"]
    
    # Collect all valid distance dataframes
    valid_dfs = []
    for df_name in distance_files:
        df_path = distance_path_obj / df_name
        df = pd.read_csv(df_path, index_col=0, compression="gzip")
        
        if df.shape[0] > 0:
            valid_dfs.append(df)
    
    # Skip if no valid distance files found
    if not valid_dfs:
        print("Warning: No valid distance files found for clustering")
        return
    
    # Use the first valid dataframe for single tree, or all for multigraph
    df = valid_dfs[0] if valid_dfs else None
        
    for i, thresh in enumerate(thresholds):
        # Log which threshold is being processed if multiple thresholds
        if len(thresholds) > 1:
            console.print(f"[bold yellow]->[/bold yellow] Processing vOTU threshold {i+1}/{len(thresholds)}: [cyan]{thresh}[/cyan]")
        
        save_df = VC_DF_DIR / f"vOTU_DF_treshold_{thresh}.csv.gz"
        
        # Always save virus clustering trees (hierarchy info), regardless of distance method
        save_tree = VC_TREE_DIR / f"vOTU_Tree_treshold_{thresh}.nwk"
        
        if multigraph:
            vir_obj = VirNest.Construct_VC(
                Unifrac_distance=valid_dfs, save=True,
                threshold_values=thresholds, threshold=thresh, min_votu_size=config.params.min_votu_size,
                unweighted_vOTU=not config.params.weighted_vOTU, weighted_tree=config.params.weighted_tree,
                seed_=seed
            )
            vir_obj.get_VC_MG(path_saveT=save_tree, path_saveDF=save_df, multigraph=multigraph)
        else:
            vir_obj = VirNest.Construct_VC(
                Unifrac_distance=df, save=True,
                threshold_values=[], threshold=thresh, min_votu_size=config.params.min_votu_size,
                unweighted_vOTU=not config.params.weighted_vOTU, weighted_tree=config.params.weighted_tree,
                seed_=seed
            )
            vir_obj.get_VC(path_saveT=save_tree, path_saveDF=save_df)
            
        # Always load the plain hierarchy for downstream steps
        df_votu = pd.read_csv(save_df, index_col=0, compression="gzip")
        _report_unassigned(valid_dfs, df_votu, VC_DF_DIR, thresh)

        if config.params.use_reference:
            tax_df = load_reference_taxonomy(
                str(config.intermediate_paths.REFERENCE_TAXONOMY),
                reference_prefix=config.params.reference_prefix
            )
            df_votu_annot = annotate_votu_df(df_votu, tax_df)

            # --- annotated hierarchy (query + RefSeq with full taxonomy) ---
            save_df_annot = ensure_parent_dir(
                VC_DF_DIR / f"vOTU_DF_treshold_{thresh}.annotated.csv.gz"
            )
            df_votu_annot.to_csv(save_df_annot, index=False, compression="gzip")

            # --- taxonomy-annotated hierarchy (query only, majority-vote taxonomy) ---
            df_votu_tax = majority_vote_taxonomy(df_votu_annot)
            save_df_tax = ensure_parent_dir(
                VC_DF_DIR / f"vOTU_DF_treshold_{thresh}.taxonomy_annotated.csv.gz"
            )
            df_votu_tax.to_csv(save_df_tax, index=False, compression="gzip")

        # --- vOTU abundance (only when an abundance matrix was explicitly provided) ---
        abund_path = config.input_paths.ABUNDANCE_MATRIX_RAW
        if abund_path is not None and abund_path.exists():
            try:
                abund_results = aggregate_votu_abundance(df_votu, abund_path)
                for level, abund_df in abund_results.items():
                    save_abund = ensure_parent_dir(
                        VC_DF_DIR / f"vOTU_abundance_{level}_treshold_{thresh}.csv.gz"
                    )
                    abund_df.to_csv(save_abund, compression="gzip")
            except Exception as exc:
                console.print(f"[yellow]Warning: vOTU abundance aggregation skipped: {exc}[/yellow]")



def run_virnest(
    genome_file: str,
    abundance_matrix: str | None = None,
    threshold_values: Optional[List[float]] = None,
    distance_type: str = "unifrac_unweighted",
    multigraph: bool = True,
    protein_threshold: int = 2,
    e_value: float = 1e-5,
    bit_score: int = 50,
    output_dir: Optional[str] = None,
    random_seed: int = 42,
    weighted_proteins: bool = True,
    min_protein_thresholds: Optional[List[int]] = None,
    min_protein_component_size: int = 60,
    min_votu_size: int = 0,
    weighted_votu: bool = False,
    weighted_tree: bool = True,
    use_reference: bool = False,
    reference_prefix: str = "REFSEQ|",
) -> None:
    """
    Execute the full VirNest pipeline starting from contigs/raw inputs.

    Parameters
    ----------
    genome_file
        Input contig/genome FASTA.
    abundance_matrix
        Input abundance/count matrix.
    threshold_values
        vOTU clustering thresholds.
    distance_type
        Distance metric to use.
    multigraph
        Whether to use multigraph mode.
    protein_threshold
        Protein network threshold.
    e_value
        MMseqs/Foldseek e-value threshold.
    bit_score
        Bit score threshold.
    output_dir
        Output directory for the full run.
    random_seed
        Random seed.
    weighted_proteins
        Whether to use weighted proteins.
    min_protein_thresholds
        Minimum protein thresholds for genome matrix generation.
    min_votu_size
        Minimum vOTU size.
    weighted_votu
        Whether vOTU clustering is weighted.
    weighted_tree
        Whether tree construction is weighted.
    use_reference
        Whether to use merged/reference-aware paths.
    reference_prefix
        Prefix for reference entries.
    """

    threshold_values = threshold_values or default_votu_thresholds(multigraph)
    min_protein_thresholds = min_protein_thresholds or [2]

    # -----------------------------
    # Setup config (use global singleton so downstream helpers see the right paths)
    # -----------------------------
    if output_dir is not None:
        set_output_dir(Path(output_dir))

    config = get_global_config()

    # set raw input paths and propagate to module-level globals
    config.input_paths.GENOME_FILE = Path(genome_file)
    if abundance_matrix is not None:
        config.input_paths.ABUNDANCE_MATRIX_RAW = Path(abundance_matrix)

    # align config schema with actual parameter names
    # (update_parameters calls _setup_legacy_compatibility internally)
    config.update_parameters(
        vOTU_thresholds=threshold_values,
        distance_type=distance_type,
        multigraph=multigraph,
        protein_network_threshold=protein_threshold,
        e_value=e_value,
        bit_score=bit_score,
        seed_=random_seed,
        weighted_proteins=weighted_proteins,
        min_prot_in_procs=min_protein_thresholds,
        min_protein_component_size=min_protein_component_size,
        min_votu_size=min_votu_size,
        weighted_vOTU=weighted_votu,
        weighted_tree=weighted_tree,
        use_reference=use_reference,
        reference_prefix=reference_prefix,
    )

    config.create_output_directories(config.params.distance_type)

    # -----------------------------
    # UI / metadata
    # -----------------------------
    show_welcome_banner()
    save_run_parameters(config, f"python {Path(__file__).name}")
    display_config_and_command(config, f"python {Path(__file__).name}")

    console.print("")
    console.print(Rule(style="cyan"))
    console.print(Rule("[bold cyan]Starting VirNest Pipeline[/bold cyan]", style="cyan"))

    progress_tracker = VirNestProgressTracker()

    def _file_done(p: Path) -> bool:
        return p.exists() and p.stat().st_size > 0

    def _dir_done(d: Path, pattern: str = "*.csv*") -> bool:
        return d.is_dir() and any(d.glob(pattern))

    def _skip(label: str) -> None:
        console.print(f"[bold cyan]  {label}[/bold cyan] [green]— skipped (cached)[/green]")

    try:
        # ==========================================================
        # STEP 0: PREPARE INPUTS FROM CONTIGS  (checkpointed per sub-step)
        # ==========================================================
        protein_similarity_file = (config.intermediate_paths.MMSEQS2_OUTPUT_MERGED
                                   if config.params.use_reference
                                   else config.intermediate_paths.MMSEQS2_OUTPUT)
        protein_mapping_file = (config.intermediate_paths.MERGED_PROTEIN2CONTIG
                                if config.params.use_reference
                                else config.intermediate_paths.PA_MATRIX)

        _prodigal_done = _file_done(config.intermediate_paths.PRODIGAL_PROTEINS)
        _sim_done      = _file_done(protein_similarity_file)
        _mapping_done  = _file_done(protein_mapping_file)

        if _prodigal_done and _sim_done and _mapping_done:
            _skip("STEP 0: Input Preparation")
        else:
            progress_tracker.log_step_start(
                0,
                "Input Preparation",
                "Generating protein similarity and protein-to-contig mapping from raw contigs",
            )
            with progress_tracker.create_progress_display() as progress:
                if _prodigal_done:
                    _skip("Prodigal gene prediction")
                else:
                    progress.add_task("Predicting genes with Prodigal...")
                    run_prodigal()

                if _sim_done:
                    _skip("MMseqs2 protein similarity")
                else:
                    progress.add_task("Computing protein similarity from contigs...")
                    compute_protein_similarity_main()

                if _mapping_done:
                    _skip("Genome/protein mapping matrix")
                else:
                    progress.add_task("Generating genome/protein mapping matrix...")
                    run_generate_genome_matrix()

            progress_tracker.log_step_complete("Input Preparation")

        if not protein_similarity_file.exists():
            raise FileNotFoundError(f"Protein similarity file not found: {protein_similarity_file}")
        if not protein_mapping_file.exists():
            raise FileNotFoundError(f"Protein mapping file not found: {protein_mapping_file}")

        # ==========================================================
        # STEP 1: PROTEIN CLUSTERING  (checkpointed)
        # ==========================================================
        pc_df_dir  = config.output_paths.PCS_DF_DIR
        pc_tree_dir = config.output_paths.PCS_TREE_DIR

        if _dir_done(pc_df_dir):
            _skip("STEP 1: Protein Clustering")
        else:
            progress_tracker.log_step_start(
                1,
                "Protein Clustering",
                "Building hierarchical protein clusters",
            )
            with progress_tracker.create_progress_display() as progress:
                progress.add_task("Running protein clustering...")
                pc_df_dir, pc_tree_dir = compute_protein_clusters(
                    str(protein_similarity_file),
                    config.params.multigraph,
                    config.params.e_value,
                    config.params.bit_score,
                    config.params.protein_network_threshold,
                    config.params.min_protein_component_size,
                    config.params.seed_,
                    config.params.distance_type,
                )
            progress_tracker.log_step_complete("Protein Clustering")

        # ==========================================================
        # STEP 2: MATRIX GENERATION  (checkpointed)
        # ==========================================================
        matrix_step_name = f"{get_matrix_type_description(config.params.distance_type)} Generation"
        pa_dir = config.get_pa_output_dir(config.params.distance_type)

        if _dir_done(pa_dir):
            _skip(f"STEP 2: {matrix_step_name}")
        else:
            progress_tracker.log_step_start(
                2,
                matrix_step_name,
                f"Computing {get_matrix_type_description(config.params.distance_type).lower()} across viral genomes",
            )
            with progress_tracker.create_progress_display() as progress:
                progress.add_task(f"Computing {get_matrix_type_description(config.params.distance_type).lower()}...")
                pa_dir = compute_presence_absence(
                    str(protein_mapping_file),
                    config.params.multigraph,
                    pc_df_dir,
                    config.params.protein_network_threshold,
                    config.params.distance_type,
                    config.params.min_prot_in_procs,
                )
            progress_tracker.log_step_complete(matrix_step_name)

        # ==========================================================
        # STEP 3: DISTANCE CALCULATION  (checkpointed)
        # ==========================================================
        distance_dir = config.get_distance_output_dir(config.params.distance_type)

        if _dir_done(distance_dir):
            _skip("STEP 3: Distance Calculation")
        else:
            progress_tracker.log_step_start(
                3,
                "Distance Calculation",
                f"Computing {get_distance_description(config.params.distance_type)}",
            )
            with progress_tracker.create_progress_display() as progress:
                progress.add_task(f"Computing {get_matrix_type_description(config.params.distance_type).lower()}...")
                distance_dir = compute_distance(
                    str(protein_mapping_file),
                    config.params.multigraph,
                    pa_dir,
                    pc_tree_dir,
                    config.params.protein_network_threshold,
                    config.params.distance_type,
                    should_use_weighted_unifrac(config.params.distance_type),
                    should_use_count_matrix(config.params.distance_type),
                )
            progress_tracker.log_step_complete("Distance Calculation")

        # ==========================================================
        # STEP 4: VOTU CLUSTERING  (checkpointed)
        # ==========================================================
        votu_dir = config.output_paths.VC_DF_DIR

        if _dir_done(votu_dir, "vOTU_DF_treshold_*.csv.gz"):
            _skip("STEP 4: Viral Clustering")
        else:
            progress_tracker.log_step_start(
                4,
                "Viral Clustering",
                "Grouping viral genomes into vOTUs",
            )
            with progress_tracker.create_progress_display() as progress:
                progress.add_task("Computing viral clusters (vOTUs)...")
                compute_votu(
                    config.params.vOTU_thresholds,
                    config.params.multigraph,
                    distance_dir,
                    config.params.distance_type,
                )
            progress_tracker.log_step_complete("Viral Clustering")

        # ==========================================================
        # STEP 5: ANNOTATION + ABUNDANCE  (checkpointed)
        # ==========================================================
        if config.input_paths.ABUNDANCE_MATRIX_RAW is not None:
            from .annotation import (
                load_reference_taxonomy,
                annotate_votu_df,
                majority_vote_taxonomy,
                aggregate_votu_abundance,
            )
            import pandas as pd

            if _dir_done(votu_dir, "vOTU_annotated_*.csv"):
                _skip("STEP 5: Annotation + Abundance")
            else:
                progress_tracker.log_step_start(
                    5,
                    "Annotation + Abundance",
                    "Majority-vote taxonomy and per-vOTU abundance aggregation",
                )
                ref_tax_path = config.intermediate_paths.REFERENCE_TAXONOMY
                if not ref_tax_path.exists():
                    if config.params.use_reference:
                        logger.warning(f"Reference taxonomy not found at {ref_tax_path} — skipping annotation")
                else:
                    ref_taxonomy = load_reference_taxonomy(str(ref_tax_path))
                    for votu_file in sorted(votu_dir.glob("vOTU_DF_treshold_*.csv.gz")):
                        thr = votu_file.stem.split("treshold_")[1].replace(".csv", "")
                        votu_df = pd.read_csv(votu_file, index_col=0, compression="gzip")

                        annotated = annotate_votu_df(votu_df, ref_taxonomy)
                        voted = majority_vote_taxonomy(annotated)
                        voted.to_csv(votu_dir / f"vOTU_annotated_treshold_{thr}.csv", index=False)

                        for level, abd_df in aggregate_votu_abundance(
                            votu_df, config.input_paths.ABUNDANCE_MATRIX_RAW
                        ).items():
                            abd_df.to_csv(votu_dir / f"vOTU_abundance_treshold_{thr}_{level}.csv")

                progress_tracker.log_step_complete("Annotation + Abundance")

        success_panel = Panel(
            f"[bold green]VirNest pipeline completed successfully! Results in:\n{config.output_paths.VIRNEST_OUTPUT_DIR}[/bold green]",
            title="[bold green]SUCCESS[/bold green]",
            border_style="green",
            padding=(1, 2),
        )
        console.print(success_panel)

    except KeyboardInterrupt:
        console.print()
        interrupt_msg = "[bold yellow]Pipeline interrupted by user (Ctrl+C)[/bold yellow]"
        if progress_tracker.current_step:
            interrupt_msg += f"\n[dim]Interrupted during: {progress_tracker.current_step}[/dim]"

        console.print(
            Panel(
                interrupt_msg,
                title="[bold yellow]USER INTERRUPT[/bold yellow]",
                border_style="yellow",
                padding=(1, 2),
            )
        )
        sys.exit(1)

    except Exception as e:
        console.print()
        error_msg = f"[bold red]Pipeline failed with error:\n{str(e)}[/bold red]"
        if progress_tracker.current_step:
            error_msg += f"\n[dim]Error occurred in step: {progress_tracker.current_step}[/dim]"

        console.print(
            Panel(
                error_msg,
                title="[bold red]ERROR[/bold red]",
                border_style="red",
                padding=(1, 2),
            )
        )
        sys.exit(1)


def run_virnest_custom(
    threshold_values: Optional[List[float]] = None,
    distance_type: str = "unifrac_unweighted",
    multigraph: bool = True,
    protein_threshold: int = 2,
    e_value: float = 1e-5,
    bit_score: int = 50,
    output_dir: Optional[str] = None,
    random_seed: int = 42,
    weighted_proteins: bool = True,
    min_protein_thresholds: Optional[List[int]] = None,
    min_protein_component_size: int = 60,
    min_votu_size: int = 0,
    weighted_votu: bool = False,
    weighted_tree: bool = True,
    use_reference: bool = False,
    reference_prefix: str = "REFSEQ|",
):
    """
    Execute VirNest pipeline with custom parameters.
    
    This function allows running the VirNest pipeline with user-specified parameters,
    providing flexibility while maintaining proper validation and error handling.
    
    Args:
        threshold_values (List[float], optional): vOTU clustering thresholds. Defaults to [0.8].
        distance_type (str): Distance metric to use. Defaults to "unifrac_unweighted".
        multigraph (bool): Whether to use multigraph mode. Defaults to True.
        protein_threshold (int): Minimum proteins per cluster. Defaults to 2.
        e_value (float): E-value threshold for filtering. Defaults to 1e-5.
        bit_score (int): Bit score threshold. Defaults to 50.
        output_dir (str, optional): Custom output directory. Defaults to global config.
        
    Raises:
        ValueError: If distance_type is not valid or input files don't exist
        FileNotFoundError: If required input files are missing
    """
    
    # Set defaults
    if threshold_values is None:
        threshold_values = default_votu_thresholds(multigraph)
    if min_protein_thresholds is None:
        min_protein_thresholds = [2]
    
    # Validate distance type
    try:
        distance_type = validate_distance_type(distance_type)
    except ValueError as e:
        logger.error(f"Invalid distance type: {e}")
    
    # Set output directory first
    if output_dir:
        set_output_dir(Path(output_dir))
    else:
        set_output_dir(VIRNEST_OUTPUT_DIR)
    
    # Get the global config 
    config = get_global_config()
    config.update_parameters(
        distance_type=distance_type,
        multigraph=multigraph,
        protein_network_threshold=protein_threshold,
        e_value=e_value,
        bit_score=bit_score,
        vOTU_thresholds=threshold_values,
        seed_=random_seed,
        weighted_proteins=weighted_proteins,
        min_prot_in_procs=min_protein_thresholds,
        min_votu_size=min_votu_size,
        weighted_vOTU=weighted_votu,
        weighted_tree=weighted_tree
    )
        
    config.create_output_directories(distance_type)

    # Select input files based on use_reference flag
    protein_similarity_file = (config.intermediate_paths.MMSEQS2_OUTPUT_MERGED
                               if use_reference else config.intermediate_paths.MMSEQS2_OUTPUT)
    protein_mapping_file = (config.intermediate_paths.MERGED_PROTEIN2CONTIG
                            if use_reference else config.intermediate_paths.PA_MATRIX)

    # Check input files
    if not protein_similarity_file.exists():
        logger.error(f"Input file not found: {protein_similarity_file}")
    if not protein_mapping_file.exists():
        logger.error(f"Input file not found: {protein_mapping_file}")

    # Import UI functions locally to avoid circular imports
    from .cli import display_config_and_command, VirNestProgressTracker
    
    
    # Show welcome banner
    show_welcome_banner()
    
    # Reconstruct the actual CLI command that was used
    import sys
    actual_command = " ".join(sys.argv)
    
    # Save run parameters for reproducibility
    save_run_parameters(config, actual_command)
    
    # Display configuration and command
    display_config_and_command(config, actual_command)
    
    console.print("")
    console.print(Rule(style="cyan"))
    console.print(Rule("[bold cyan]Starting VirNest Pipeline[/bold cyan]", style="cyan"))
    
    # Initialize progress tracker
    progress_tracker = VirNestProgressTracker()
    
    try:
        # Step 1: Protein Clustering
        progress_tracker.log_step_start(1, "Protein Clustering", 
                                       "Building hierarchical protein clusters")
        
        with progress_tracker.create_progress_display() as progress:
            task = progress.add_task("Running protein clustering...")
            pc_df_dir, pc_tree_dir = compute_protein_clusters(
                str(protein_similarity_file), multigraph, e_value, bit_score,
                protein_threshold, min_protein_component_size, random_seed, distance_type
            )
        
        progress_tracker.log_step_complete("Protein Clustering")
        
        # Step 2: Matrix Generation
        matrix_step_name = f"{get_matrix_type_description(distance_type)} Generation"
        progress_tracker.log_step_start(2, matrix_step_name,
                                       f"Computing {get_matrix_type_description(distance_type).lower()} across viral genomes")
        
        with progress_tracker.create_progress_display() as progress:
            task = progress.add_task(f"Computing {get_matrix_type_description(distance_type).lower()}...")
            pa_dir = compute_presence_absence(
                str(protein_mapping_file), multigraph, pc_df_dir, protein_threshold,
                distance_type, min_protein_thresholds
            )
        
        progress_tracker.log_step_complete(matrix_step_name)
        
        # Step 3: Distance Calculation  
        progress_tracker.log_step_start(3, "Distance Calculation",
                                       f"Computing {get_distance_description(distance_type)}")
        
        with progress_tracker.create_progress_display() as progress:
            task = progress.add_task(f"Computing {get_matrix_type_description(config.params.distance_type).lower()}...")
            distance_dir = compute_distance(
                str(protein_mapping_file), config.params.multigraph, pa_dir, pc_tree_dir,
                config.params.protein_network_threshold, config.params.distance_type,
                should_use_weighted_unifrac(config.params.distance_type),
                should_use_count_matrix(config.params.distance_type)
            )
                
        progress_tracker.log_step_complete("Distance Calculation")
        
        # Step 4: Viral Clustering (vOTUs)
        progress_tracker.log_step_start(4, "Viral Clustering", 
                                       "Grouping viral genomes into vOTUs")
        
        with progress_tracker.create_progress_display() as progress:
            task = progress.add_task("Computing viral clusters (vOTUs)...")
            compute_votu(threshold_values, multigraph, distance_dir, distance_type)
        
        progress_tracker.log_step_complete("Viral Clustering")
        
        # Success message
        success_panel = Panel(
            f"[bold green]VirNest pipeline completed successfully! Results in:\n{config.output_paths.VIRNEST_OUTPUT_DIR}[/bold green]",
            title="[bold green]SUCCESS[/bold green]",
            border_style="green",
            padding=(1, 2)
        )
        console.print(success_panel)
        
    except KeyboardInterrupt:
        console.print()
        interrupt_msg = "[bold yellow]Pipeline interrupted by user (Ctrl+C)[/bold yellow]"
        if 'progress_tracker' in locals() and progress_tracker.current_step:
            interrupt_msg += f"\n[dim]Interrupted during: {progress_tracker.current_step}[/dim]"
        
        interrupt_panel = Panel(
            interrupt_msg,
            title="[bold yellow]USER INTERRUPT[/bold yellow]",
            border_style="yellow",
            padding=(1, 2)
        )
        console.print(interrupt_panel)
        sys.exit(1)
        
    except Exception as e:
        console.print()
        error_msg = f"[bold red]Pipeline failed with error:\n{str(e)}[/bold red]"
        if 'progress_tracker' in locals() and progress_tracker.current_step:
            error_msg += f"\n[dim]Error occurred in step: {progress_tracker.current_step}[/dim]"
        
        error_panel = Panel(
            error_msg,
            title="[bold red]ERROR[/bold red]",
            border_style="red",
            padding=(1, 2)
        )
        console.print(error_panel)
        sys.exit(1)

if __name__ == "__main__":
    import sys
    import argparse
    
    # Check for --help flag first
    if len(sys.argv) > 1 and sys.argv[1] in ['--help', '-h', 'help']:
        show_params_help()
        sys.exit(0)
    
    # Create argument parser
    parser = argparse.ArgumentParser(description="VirNest: Viral Genome Clustering Pipeline")
    
    # Algorithm settings
    parser.add_argument('--distance-type', '-d', default='unifrac_unweighted',
                       choices=['unifrac_weighted', 'unifrac_unweighted', 'jaccard', 'cosine'],
                       help='Distance metric (default: unifrac_unweighted)')
    parser.add_argument('--multigraph', action='store_true', default=True,
                       help='Use multigraph mode (default)')
    parser.add_argument('--single-tree', dest='multigraph', action='store_false',
                       help='Use single-tree mode')
    
    # Protein clustering
    parser.add_argument('--protein-network-threshold', type=int, default=2,
                       help='Minimum proteins for connections (default: 2)')
    parser.add_argument('--e-value', type=float, default=1e-5,
                       help='E-value threshold (default: 1e-5)')
    parser.add_argument('--bit-score', type=int, default=50,
                       help='Bit score threshold (default: 50)')
    parser.add_argument('--seed', type=int, default=42,
                       help='Random seed (default: 42)')
    parser.add_argument('--weighted-proteins', action='store_true', default=True,
                       help='Use weighted protein clustering (default)')
    parser.add_argument('--unweighted-proteins', dest='weighted_proteins', action='store_false',
                       help='Use unweighted protein clustering')
    
    # Matrix generation
    parser.add_argument('--min-protein-thresholds', type=int, nargs='+', default=[2],
                       help='Cluster size filter for single-tree mode (default: [2])')
    
    # Viral clustering  
    parser.add_argument('--votu-thresholds', '-vt', type=float, nargs='+', default=None,
                       help='vOTU distance thresholds (default: 0.1 with multigraph, 0.8 without)')
    parser.add_argument('--min-votu-size', type=int, default=0,
                       help='Minimum vOTU size (default: 0)')
    parser.add_argument('--weighted-votu', action='store_true', default=False,
                       help='Use weighted vOTU clustering')
    parser.add_argument('--unweighted-votu', dest='weighted_votu', action='store_false',
                       help='Use unweighted vOTU clustering (default)')
    parser.add_argument('--weighted-tree', action='store_true', default=True,
                       help='Use weighted tree construction (default)')
    parser.add_argument('--unweighted-tree', dest='weighted_tree', action='store_false',
                       help='Use unweighted tree construction')
    
    # Output
    parser.add_argument('--output-dir', type=str, default=None,
                       help='Custom output directory')
    
    # Check if any arguments were provided (excluding script name)
    if len(sys.argv) == 1:
        # No arguments provided - run with defaults
        run_virnest()
    else:
        # Arguments provided - parse them and run with custom parameters
        args = parser.parse_args()
        
        # Run VirNest with custom parameters from CLI
        run_virnest_custom(
            threshold_values=args.votu_thresholds,
            distance_type=args.distance_type,
            multigraph=args.multigraph,
            protein_threshold=args.protein_network_threshold,
            e_value=args.e_value,
            bit_score=args.bit_score,
            output_dir=args.output_dir,
            random_seed=args.seed,
            weighted_proteins=args.weighted_proteins,
            min_protein_thresholds=args.min_protein_thresholds,
            min_votu_size=args.min_votu_size,
            weighted_votu=args.weighted_votu,
            weighted_tree=args.weighted_tree
        )