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
from typing import List, Tuple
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

from .run_virnest import (
    compute_protein_clusters,
    compute_presence_absence,
    compute_distance,
    compute_votu,
)

from .preprocessing.compute_protein_similarity import run_mmseqs2 as compute_protein_similarity_main
from .preprocessing.generate_genome_matrix import main as generate_genome_matrix_main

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
            from utils.config import MMSEQS2_OUTPUT, PA_MATRIX
            input_network_path = str(MMSEQS2_OUTPUT)
            input_mapping_path = str(PA_MATRIX)
    else:
        # Use config defaults when no command provided
        from utils.config import MMSEQS2_OUTPUT, PA_MATRIX
        input_network_path = str(MMSEQS2_OUTPUT)
        input_mapping_path = str(PA_MATRIX)
    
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
    console.print("[bold cyan]VirNest Pipeline[/bold cyan]")
    console.print("Python version:", sys.version.split()[0])
    console.print("For documentation visit: https://github.com/your-org/virnest")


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

@app.command(name="run-pipeline", help="Execute the complete VirNest pipeline")
def run_complete_pipeline(
    genome_file: str,
    output: str,
    abundance_matrix: str | None = None,
    multigraph: bool = True,
    distance_type: str = "unifrac_unweighted",
    votu_thresholds: List[float] = [0.8],
    min_protein_thresholds: List[int] = [2],
    min_votu_size: int = 0,
    weighted_votu: bool = False,
    e_value: float = 1e-5,
    bit_score: int = 50,
    protein_network_threshold: int = 2,
    seed: int = 42,
    weighted_proteins: bool = True,
    weighted_tree: bool = True,
    use_reference: bool = False,
    reference_prefix: str = "REFSEQ|",
):
    """
    Execute the complete VirNest pipeline starting from contigs/raw inputs.
    """
    from pathlib import Path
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

if __name__ == "__main__":
    app()
