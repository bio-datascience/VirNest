#!/usr/bin/env python3
"""
VirNest Command Line Interface
===============================

Command-line interface for the VirNest viral genome clustering pipeline.

This module provides a clean CLI interface that orchestrates the VirNest pipeline execution.
The interface handles user input, validation, progress tracking, and UI display while 
delegating all pipeline logic to the separate pipeline module.

Key Features:
    - Multiple distance metrics (UniFrac weighted/unweighted, Jaccard, Cosine)
    - Both multigraph and single-tree clustering modes
    - Rich progress tracking with professional UI
    - Automatic matrix type selection based on distance metric
    - Input validation with detailed error reporting
    - Clean separation between interface and pipeline logic

Classes:
    StepTimeColumn: Custom progress column showing elapsed time per step
    VirNestProgressTracker: Comprehensive progress tracking for pipeline execution

Functions:
    CLI Interface:
        validate_input_file: Validate input files with proper extension handling
        run_complete_pipeline: Main pipeline orchestration command (imports from run_virnest module)
        version: Display VirNest version and system information
        
    UI Components (moved from virnest_shared_utils):
        create_files_table: Create formatted table showing input files
        create_config_table: Create formatted configuration summary table
        format_command_for_display: Format command lists with proper line breaks for display

Architecture:
    This CLI module focuses purely on user interface concerns:
    - Command-line argument parsing (Typer)
    - Input validation and error handling
    - Rich UI components and progress display (including moved table formatting functions)
    - Pipeline orchestration (delegates to run_virnest.py)
    
    All actual pipeline logic is in the separate run_virnest.py module.
    CLI-specific display functions were moved here from virnest_shared_utils to maintain
    proper separation of concerns and minimize shared dependencies.

"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path
from io import StringIO
from typing import List, Optional, Tuple
from datetime import datetime
from contextlib import redirect_stdout

bad_inline = os.environ.get("MPLBACKEND", "").startswith("module://matplotlib_inline")
if bad_inline:
    os.environ["MPLBACKEND"] = "Agg"

import matplotlib
matplotlib.use("Agg", force=True)

import pandas as pd
import numpy as np
from Bio import Phylo
import typer

from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn, TimeElapsedColumn, ProgressColumn
from rich.table import Table
from rich.text import Text
from rich.rule import Rule
from rich.prompt import Confirm
from rich import box
from rich.panel import Panel
from rich.syntax import Syntax

from .utils.config import set_output_dir, get_global_config
from .utils.virnest_shared_utils import (
    get_valid_distance_types,
    get_distance_description,
    should_use_count_matrix,
    should_use_weighted_unifrac,
    get_matrix_type_description,
    validate_distance_type,
    get_distance_name,
    show_welcome_banner,
)

# The pipeline modules (graph-tool, unifrac) are imported inside the commands, so that
# `virnest --help` and `virnest version` work without them.

# Initialize Rich console
console = Console(force_terminal=True, width=80)
# CLI-only utility functions (moved from virnest_shared_utils)
def create_files_table(protein_network: str, protein_mapping: str, output_dir: str) -> Table:
    """
    Create a formatted Rich table displaying input file paths.
    
    Generates a professionally styled table showing the paths to input files
    used in the VirNest pipeline. Used in CLI interface for configuration display.
    
    Args:
        protein_network (str): Path to protein similarity network file
        protein_mapping (str): Path to protein-to-contig mapping file  
        output_dir (str): Path to output directory
        
    Returns:
        Table: Rich table object with formatted input file information
        
    Note:
        This function was moved from virnest_shared_utils.py as it's only used by CLI.
    """
    table = Table(box=box.ROUNDED, show_header=True, header_style="bold cyan")
    table.add_column("Input", style="bold")
    table.add_column("Path", style="dim")
    
    table.add_row("Protein Network", str(protein_network))
    table.add_row("Protein Mapping", str(protein_mapping))
    table.add_row("Output Directory", str(output_dir))
    
    return table

def create_config_table(config, title: str = "Configuration") -> Table:
    """
    Create a comprehensive Rich table displaying VirNest configuration parameters.
    
    Generates a professionally styled table showing all pipeline parameters including
    algorithm settings, thresholds, and clustering options. Used in CLI for 
    configuration preview and validation.
    
    Args:
        config: VirNestConfig object containing all pipeline parameters
        title (str, optional): Table title. Defaults to "Configuration".
        
    Returns:
        Table: Rich table object with formatted configuration information
        
    Note:
        This function was moved from virnest_shared_utils.py as it's only used by CLI.
        Automatically formats distance metrics, thresholds, and boolean settings
        for clear display.
    """
    table = Table(box=box.ROUNDED, show_header=False, padding=(0, 1))
    table.add_column("Parameter", style="bold", width=35)
    table.add_column("Value", style="cyan", width=40)
    
    # Get matrix type description and distance name
    matrix_desc = get_matrix_type_description(config.params.distance_type)
    distance_name = get_distance_name(config.params.distance_type)
    
    # ALGORITHM SETTINGS
    table.add_row("[bold cyan]ALGORITHM SETTINGS[/bold cyan]", "")
    
    # Graph Model (default: True = multigraph)
    graph_model = "VirNest-MULTIGRAPH" if config.params.multigraph else "VirNest-SINGLE-TREE"
    if config.params.multigraph:  # Default is True
        graph_model = f"[dim]{graph_model}[/dim]"
    table.add_row("Graph Model", graph_model)
    
    # Distance Metric (default: unifrac_unweighted)
    distance_display = distance_name
    if config.params.distance_type == "unifrac_unweighted":  # Default
        distance_display = f"[dim]{distance_name}[/dim]"
    table.add_row("Distance Metric", distance_display)
    
    table.add_row("Matrix Type", f"[dim]{matrix_desc} (auto-selected)[/dim]")
    table.add_row("", "")  # Empty row for spacing
    
    # STEP 1: PROTEIN CLUSTERING  
    table.add_row("[bold cyan]STEP 1: PROTEIN CLUSTERING[/bold cyan]", "")
    
    # Protein Network Threshold (default: 2)
    pnt_value = str(config.params.protein_network_threshold)
    if config.params.protein_network_threshold == 2:  # Default
        pnt_value = f"[dim]{pnt_value}[/dim]"
    table.add_row("Protein Network Threshold", pnt_value)
    
    # E-Value Cutoff (default: 1e-5)
    evalue_display = str(config.params.e_value)
    if config.params.e_value == 1e-5:  # Default
        evalue_display = f"[dim]{evalue_display}[/dim]"
    table.add_row("E-Value Cutoff", evalue_display)
    
    # Bit Score Threshold (default: 50)
    bit_score_display = str(config.params.bit_score)
    if config.params.bit_score == 50:  # Default
        bit_score_display = f"[dim]{bit_score_display}[/dim]"
    table.add_row("Bit Score Threshold", bit_score_display)
    
    # Weighted Proteins (default: True)
    weighted_prot = "Yes" if config.params.weighted_proteins else "No"
    if config.params.weighted_proteins:  # Default is True
        weighted_prot = f"[dim]{weighted_prot}[/dim]"
    table.add_row("Weighted Proteins", weighted_prot)
    
    # Random Seed (default: 42)
    seed_display = str(config.params.seed_)
    if config.params.seed_ == 42:  # Default
        seed_display = f"[dim]{seed_display}[/dim]"
    table.add_row("Random Seed", seed_display)
    table.add_row("", "")  # Empty row for spacing
    
    # STEP 2: MATRIX GENERATION
    table.add_row("[bold cyan]STEP 2: MATRIX GENERATION[/bold cyan]", "")
    # Always show min-protein-thresholds with explanation
    if not config.params.multigraph:
        min_prot_thresholds = config.params.min_prot_in_procs
        if len(min_prot_thresholds) == 1:
            min_prot_str = str(min_prot_thresholds[0])
        else:
            min_prot_str = ", ".join(map(str, min_prot_thresholds))
        
        # Check if it's default value [2]
        if min_prot_thresholds == [2]:  # Default
            min_prot_str = f"[dim]{min_prot_str}[/dim]"
        table.add_row("Min Protein Thresholds", min_prot_str)
    else:
        table.add_row("Min Protein Thresholds", "[dim]not used (multigraph uses all levels)[/dim]")
    table.add_row("", "")  # Empty row for spacing
    
    # STEP 3: DISTANCE CALCULATION
    table.add_row("[bold cyan]STEP 3: DISTANCE CALCULATION[/bold cyan]", "")
    table.add_row("Distance Metric", "[dim]set above[/dim]")
    table.add_row("", "")  # Empty row for spacing
    
    # STEP 4: VIRAL CLUSTERING (vOTUs)
    table.add_row("[bold cyan]STEP 4: VIRAL CLUSTERING[/bold cyan]", "")
    
    # Format thresholds properly - show first one if multiple, or join with commas
    thresholds = config.params.vOTU_thresholds
    if len(thresholds) == 1:
        threshold_str = str(thresholds[0])
    else:
        threshold_str = ", ".join(map(str, thresholds))
    
    # Check if it's default value [0.8]
    if thresholds == [0.8]:  # Default
        threshold_str = f"[dim]{threshold_str}[/dim]"
    table.add_row("vOTU Thresholds", threshold_str)
    
    # Min vOTU Size (default: 0)
    min_votu_display = str(config.params.min_votu_size)
    if config.params.min_votu_size == 0:  # Default
        min_votu_display = f"[dim]{min_votu_display}[/dim]"
    table.add_row("Min vOTU Size", min_votu_display)
    
    # Weighted vOTU (default: False)
    weighted_votu = "Yes" if config.params.weighted_vOTU else "No"
    if not config.params.weighted_vOTU:  # Default is False
        weighted_votu = f"[dim]{weighted_votu}[/dim]"
    table.add_row("Weighted vOTU", weighted_votu)
    
    # Weighted Tree (default: True)
    weighted_tree = "Yes" if config.params.weighted_tree else "No"
    if config.params.weighted_tree:  # Default is True
        weighted_tree = f"[dim]{weighted_tree}[/dim]"
    table.add_row("Weighted Tree", weighted_tree)
    
    return table

def format_command_for_display(cmd: List[str]) -> str:
    """
    Format command list for display with proper line breaks and readability.
    
    Takes a command line argument list and formats it for display in CLI interfaces
    with proper line breaks and indentation to improve readability of long commands.
    
    Args:
        cmd (List[str]): List of command line arguments
        
    Returns:
        str: Formatted command string with line breaks and indentation
        
    Note:
        This function was moved from virnest_shared_utils.py as it's only used by CLI.
        Adds backslash line continuations before each --option for readability.
    """
    cmd_str = " ".join(cmd)
    # Add line breaks for readability
    cmd_str = cmd_str.replace(" --", " \\\n  --")
    return cmd_str


def rich_log(message: str, level: str = "info"):
    """
    Print a styled log message to the console using Rich formatting.
    
    Provides colored logging output with level-based styling for better visual
    distinction between different message types. Used in CLI and config validation.
    
    Args:
        message (str): The message to display
        level (str, optional): Message level (info, success, warning, error). Defaults to "info".
        
    Note:
        This function was moved from virnest_shared_utils.py. Used by CLI and config.py.
    """
    colors = {
        "info": "blue",
        "success": "green", 
        "warning": "yellow",
        "error": "red"
    }
    
    console.print(f"[bold {colors.get(level, 'blue')}]→[/bold {colors.get(level, 'blue')}] {message}")

def display_config_and_command(config, actual_command=None):
    """
    Display configuration panel with pipeline parameters and I/O information.
    
    Shows the configuration table with input/output directory information integrated cleanly.
    Used in pipeline interfaces for user feedback.
    
    Args:
        config: VirNestConfig object with all pipeline parameters
        actual_command: The actual command that was run (used to extract actual file paths)
    """
    # Configuration panel with integrated I/O information
    config_table = create_config_table(config)
    
    # Create a separate I/O info section to add below the config table
    from rich.console import Group
    
    # Extract actual input file paths from command line arguments if available
    input_network_path = "[dim]default[/dim]"
    input_mapping_path = "[dim]default[/dim]"
    output_directory = str(config.output_paths.VIRNEST_OUTPUT_DIR)
    
    if actual_command:
        import shlex
        try:
            args = shlex.split(actual_command)
            # Parse command line arguments to find actual file paths
            for i, arg in enumerate(args):
                if arg in ["--protein-network", "-p"] and i + 1 < len(args):
                    input_network_path = args[i + 1]
                elif arg in ["--protein-mapping", "-m"] and i + 1 < len(args):
                    input_mapping_path = args[i + 1]
                elif arg in ["--output-dir", "--output", "-o"] and i + 1 < len(args):
                    output_directory = args[i + 1]
        except:
            # Fallback to config defaults if parsing fails
            input_network_path = str(config.intermediate_paths.MMSEQS2_OUTPUT)
            input_mapping_path = str(config.intermediate_paths.PA_MATRIX)
    else:
        # Use config defaults when no command provided
        input_network_path = str(config.intermediate_paths.MMSEQS2_OUTPUT)
        input_mapping_path = str(config.intermediate_paths.PA_MATRIX)
    
    # Format I/O paths cleanly with proper colors
    # Check if paths are already styled (default values) or need styling (user-specified paths)
    network_display = input_network_path if input_network_path.startswith("[dim]") else f"[dim]{input_network_path}[/dim]"
    mapping_display = input_mapping_path if input_mapping_path.startswith("[dim]") else f"[dim]{input_mapping_path}[/dim]"
    output_display = f"[dim]{output_directory}[/dim]"
    
    io_info = Group(
        "",  # Empty line for spacing
        "[bold cyan]INPUT/OUTPUT DIRECTORIES[/bold cyan]",
        f"[white]Input Network:[/white] {network_display}",
        f"[white]Input Mapping:[/white] {mapping_display}", 
        f"[white]Output Directory:[/white] {output_display}",
        "",  # Empty line for spacing
        "[dim]Need help with parameters? Run:[/dim] [bold blue]python run_virnest.py --help[/bold blue]"
    )
    
    config_content = Group(
        config_table,
        io_info
    )
    
    config_panel = Panel(
        config_content,
        title="[bold]Pipeline Configuration[/bold]",
        border_style="cyan",
        padding=(1, 1)
    )
    console.print(config_panel)

class StepTimeColumn(ProgressColumn):
    """Custom column that shows time elapsed since step start."""
    
    def __init__(self, step_start_time: float):
        """
        Initialize the time tracking column.
        
        Args:
            step_start_time (float): Unix timestamp when the step started
        """
        super().__init__()
        self.step_start_time = step_start_time
    
    def render(self, task):
        """
        Render the elapsed time as formatted text.
        
        Args:
            task: Rich progress task (required by interface)
            
        Returns:
            Text: Formatted time string in MM:SS or HH:MM:SS format
        """
        elapsed = time.time() - self.step_start_time
        hours = int(elapsed // 3600)
        minutes = int((elapsed % 3600) // 60)
        seconds = int(elapsed % 60)
        
        if hours > 0:
            return Text(f"{hours:02d}:{minutes:02d}:{seconds:02d}", style="white")
        else:
            return Text(f"{minutes:02d}:{seconds:02d}", style="white")

# Create main Typer app
app = typer.Typer(
    name="virnest",
    help="VirNest: Metagenomic Virus Clustering & Hierarchy Analysis",
    rich_markup_mode="rich",
    no_args_is_help=True,
    add_completion=False
)

class VirNestProgressTracker:
    """Professional progress tracker with percentage-based progress bars."""
    
    def __init__(self):
        """
        Initialize the progress tracker.
        
        Sets up console output, timing, and step tracking for pipeline progress.
        """
        self.console = Console(width=80)
        self.start_time = time.time()
        self.step_times = {}
        self.current_step = None
        
    def create_progress_display(self, step_start_time: float = None) -> Progress:
        """
        Create a Rich progress display for a pipeline step.
        
        Args:
            step_start_time (float, optional): Start time for the step. 
                Defaults to current step time.
                
        Returns:
            Progress: Rich progress display with spinner and time tracking
        """
        if step_start_time is None:
            step_start_time = self.step_times.get(self.current_step, time.time())
        
        return Progress(
            SpinnerColumn(style="yellow"),
            TextColumn("[bold cyan]{task.description}"),
            StepTimeColumn(step_start_time),          
            console=self.console,
            transient=False,
        )
    
    def log_step_start(self, step_num: int, step_name: str, description: str = ""):
        """
        Log the start of a pipeline step with professional formatting.
        
        Args:
            step_num (int): Step number in the pipeline sequence
            step_name (str): Name of the pipeline step
            description (str, optional): Additional description of the step
        """
        self.current_step = step_name
        self.step_times[step_name] = time.time()
        
        self.console.print(Rule(style="cyan"))
        self.console.print(f"[bold cyan]STEP {step_num}: {step_name.upper()}[/bold cyan]")
        if description:
            self.console.print(f"[dim]{description}[/dim]")
        self.console.print()
        self.console.print(f"[white]Started: {datetime.now().strftime('%H:%M:%S')}[/white]")
        self.console.print()
        
    def log_step_complete(self, step_name: str):
        """
        Log the completion of a pipeline step.
        
        Args:
            step_name (str): Name of the completed step
        """
        self.console.print(
            Panel(
                f"[bold green]Completed {step_name}[/bold green]",
                border_style="green",
                box=box.ROUNDED
            )
        )
        self.console.print()

# Initialize global progress tracker
progress_tracker = VirNestProgressTracker()

@app.command(help="Show VirNest version information")
def version():
    """
    Display VirNest version and system information.
    
    Shows the current VirNest version, Python version, and documentation links.
    Useful for troubleshooting and verifying installation.
    """
    from virnest import __version__
    console.print(f"[bold cyan]VirNest[/bold cyan] {__version__}")
    console.print("Python version:", sys.version.split()[0])
    console.print("For documentation visit: https://bio-datascience.github.io/VirNest")


def validate_input_file(file_path: str, extensions: List[str]) -> Path:
    """
    Validate input file with proper extension handling.
    
    Args:
        file_path: Path to the input file
        extensions: List of valid file extensions
        
    Returns:
        Validated Path object
        
    Raises:
        typer.BadParameter: If file doesn't exist or has wrong extension
    """
    path = Path(file_path)
    
    # Check if file exists
    if not path.exists():
        console.print(f"[bold red]ERROR:[/bold red] File not found")
        console.print(f"Path: {file_path}")
        console.print(f"Absolute path: {path.absolute()}")
        console.print(f"Current directory: {os.getcwd()}")
        raise typer.BadParameter(f"File not found: {file_path}")
    
    # Check file extension 
    file_str = str(path).lower()
    valid_extension = False
    
    for ext in extensions:
        ext_lower = ext.lower()
        if file_str.endswith(ext_lower):
            valid_extension = True
            break
            
        # Special handling for compound extensions
        if ext_lower == '.gz' and any(file_str.endswith(f'{other_ext}.gz') 
                                     for other_ext in ['.csv', '.tsv', '.m8', '.tab']):
            valid_extension = True
            break
            
        # Handle cases like .csv.gz, .tsv.gz, .m8.gz
        if ext_lower in ['.csv', '.tsv', '.m8'] and file_str.endswith(f'{ext_lower}.gz'):
            valid_extension = True
            break
    
    if not valid_extension:
        console.print(f"[bold red]ERROR:[/bold red] Invalid file extension")
        console.print(f"File: {file_path}")
        console.print(f"Extension found: {path.suffix}")
        console.print(f"Expected extensions: {extensions}")
        raise typer.BadParameter(f"Invalid file extension. Expected: {extensions}")
    
    return path

def _check_common(multigraph: bool, distance_type: str, votu_thresholds: Optional[List[float]],
                  weighted_votu: bool, seed: int, min_votu_size: int) -> None:
    """Reject invalid parameter combinations before anything is written."""
    valid = get_valid_distance_types()
    if distance_type not in valid:
        raise typer.BadParameter(f"--distance-type must be one of {', '.join(valid)} (got {distance_type!r})")
    if weighted_votu and multigraph:
        raise typer.BadParameter("--weighted-votu is only available with --no-multigraph "
                                 "(VirNest-MG builds an unweighted multigraph)")
    for t in votu_thresholds or []:
        if not 0 < t <= 1:
            raise typer.BadParameter(f"--votu-thresholds must be in (0, 1] (got {t})")
    if seed < 0:
        raise typer.BadParameter(f"--seed must be >= 0 (got {seed})")
    if min_votu_size < 0:
        raise typer.BadParameter(f"--min-votu-size must be >= 0 (got {min_votu_size})")


THRESHOLD_HELP = "vOTU distance threshold(s) t; default 0.1 with --multigraph (VirNest-MG), 0.8 with --no-multigraph (VirNest)"
NO_EFFECT = "No effect; kept for compatibility."


@app.command(name="run-pipeline", help="Run VirNest or VirNest-MG from contig sequences (Prodigal + MMseqs2 + clustering)")
def run_complete_pipeline(
    genome_file: str = typer.Argument(..., help="Viral contigs, FASTA (.fa/.fasta/.fna, optionally .gz)"),
    output: str = typer.Argument(..., help="Output directory"),
    abundance_matrix: Optional[str] = typer.Option(None, help="Contig abundance table (CSV/TSV), aggregated to vOTUs"),
    multigraph: bool = typer.Option(True, help="--multigraph: VirNest-MG; --no-multigraph: VirNest"),
    distance_type: str = typer.Option("unifrac_unweighted", help="unifrac_unweighted, unifrac_weighted, jaccard or cosine"),
    votu_thresholds: Optional[List[float]] = typer.Option(None, help=THRESHOLD_HELP),
    min_protein_thresholds: List[int] = typer.Option([2], hidden=True, help=NO_EFFECT),
    min_votu_size: int = typer.Option(0, help="Drop gene-sharing components with fewer contigs"),
    weighted_votu: bool = typer.Option(False, help="Weight gene-sharing edges by 1 - distance (VirNest only)"),
    e_value: float = typer.Option(1e-5, help="Keep protein hits with E-value <= this"),
    bit_score: int = typer.Option(50, help="Keep protein hits with bit score >= this"),
    protein_network_threshold: int = typer.Option(2, hidden=True, help=NO_EFFECT),
    seed: int = typer.Option(42, help="Random seed of the nSBM fits (protein network and gene-sharing network)"),
    weighted_proteins: bool = typer.Option(True, help="Use bit scores as edge covariates in the protein nSBM"),
    weighted_tree: bool = typer.Option(True, help="Zero-length branches for padding nodes of the vOTU tree (the protein tree always uses them)"),
    use_reference: bool = typer.Option(False, help="Add NCBI viral RefSeq v211 proteins and annotate vOTUs"),
    reference_prefix: str = typer.Option("REFSEQ|", help="Prefix of reference sequence identifiers"),
):
    """Run the complete pipeline starting from contig sequences."""
    _check_common(multigraph, distance_type, votu_thresholds, weighted_votu, seed, min_votu_size)
    from .run_virnest import run_virnest

    console.print("")
    console.print(Rule("[bold cyan]VirNest Pipeline[/bold cyan]", style="cyan"))
    console.print("")

    genome_file = str(validate_input_file(genome_file, [".fa", ".fasta", ".fna", ".gz"]))
    if abundance_matrix is not None:
        abundance_matrix = str(validate_input_file(abundance_matrix, [".csv", ".tsv", ".txt", ".gz"]))

    run_virnest(
        genome_file=genome_file,
        abundance_matrix=abundance_matrix,
        threshold_values=votu_thresholds,
        distance_type=distance_type,
        multigraph=multigraph,
        protein_threshold=protein_network_threshold,
        e_value=e_value,
        bit_score=bit_score,
        output_dir=output,
        random_seed=seed,
        weighted_proteins=weighted_proteins,
        min_protein_thresholds=min_protein_thresholds,
        min_votu_size=min_votu_size,
        weighted_votu=weighted_votu,
        weighted_tree=weighted_tree,
        use_reference=use_reference,
        reference_prefix=reference_prefix,
    )


@app.command(name="run-network",
             help="Run VirNest or VirNest-MG from an existing protein similarity network "
                  "(e.g. vConTACT2's protein_network.tab, as in the manuscript)")
def run_from_network(
    protein_network: str = typer.Argument(..., help="Protein hits, BLAST tabular (12 columns: query, target, ..., evalue, bitscore); .gz allowed"),
    protein_mapping: str = typer.Argument(..., help="CSV/TSV with columns protein_id and contig_id; .gz allowed"),
    output: str = typer.Argument(..., help="Output directory (must not contain results of another run)"),
    multigraph: bool = typer.Option(True, help="--multigraph: VirNest-MG; --no-multigraph: VirNest"),
    distance_type: str = typer.Option("unifrac_unweighted", help="unifrac_unweighted, unifrac_weighted, jaccard or cosine"),
    votu_thresholds: Optional[List[float]] = typer.Option(None, help=THRESHOLD_HELP),
    min_protein_component_size: int = typer.Option(60, help="Keep protein-network components with at least this many proteins"),
    e_value: float = typer.Option(1e-5, help="Keep protein hits with E-value <= this"),
    bit_score: int = typer.Option(50, help="Keep protein hits with bit score >= this"),
    seed: int = typer.Option(42, help="Random seed of the nSBM fits (protein network and gene-sharing network)"),
):
    """Run the four pipeline steps on a protein network and a protein-to-contig mapping."""
    _check_common(multigraph, distance_type, votu_thresholds, False, seed, 0)
    if min_protein_component_size < 1:
        raise typer.BadParameter("--min-protein-component-size must be >= 1")
    network = validate_input_file(protein_network, [".m8", ".tab", ".tsv", ".csv", ".txt", ".gz"])
    mapping = validate_input_file(protein_mapping, [".csv", ".tsv", ".txt", ".gz"])
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise typer.BadParameter(f"output directory {out} is not empty; use a new directory for each run")
    thresholds = votu_thresholds or [0.1 if multigraph else 0.8]

    from .run_virnest import compute_protein_clusters, compute_presence_absence, compute_distance, compute_votu

    set_output_dir(str(out))
    console.print(Rule(f"[bold cyan]VirNest{'-MG' if multigraph else ''} from a protein network[/bold cyan]", style="cyan"))
    pc_df, pc_tree = compute_protein_clusters(str(network), multigraph, e_value, bit_score, 2,
                                              min_protein_component_size, seed, distance_type)
    pa = compute_presence_absence(str(mapping), multigraph, pc_df, 2, distance_type, [2])
    dist = compute_distance(str(mapping), multigraph, pa, pc_tree, 2, distance_type,
                            should_use_weighted_unifrac(distance_type), should_use_count_matrix(distance_type))
    compute_votu(thresholds, multigraph, dist, distance_type, random_seed=seed)
    console.print(f"[green]Done.[/green] vOTU hierarchy: {out / 'vOTU' / 'hierarchy'}")


if __name__ == "__main__":
    app()
