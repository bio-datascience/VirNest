"""
VirNest Shared Utilities
========================

Shared utility functions used across multiple VirNest modules (cli.py, run_virnest.py, config.py).

This module contains only functions that are genuinely reused in multiple places, following the
principle of creating shared utilities only when there's actual code duplication to eliminate.
CLI-specific functions have been moved to cli.py for better separation of concerns.

Shared Functions (used by multiple modules):
    Distance Logic (used by cli.py, run_virnest.py, config.py):
        - get_valid_distance_types(): Available distance metrics list
        - validate_distance_type(): Input validation with error messages
        - should_use_count_matrix(): Matrix type selection logic
        - should_use_weighted_unifrac(): UniFrac weighting logic
        - get_distance_description(): Human-readable metric descriptions
        - get_distance_name(): Short names for distance metrics
        - get_matrix_type_description(): Matrix type descriptions
        
    Directory Naming (used by cli.py, config.py):
        - get_directory_name(): Output directory naming conventions
        - get_pa_directory_name(): Matrix directory naming conventions

Architecture Note:
    Functions in this module are only kept here if they are used by 2+ unrelated modules.
    CLI-only functions have been moved to cli.py to follow the principle of minimal 
    shared utilities and clear separation of concerns.

Example:
    >>> # Distance validation (used by cli.py, run_virnest.py, config.py)
    >>> distance = validate_distance_type("jaccard")
    >>> use_count = should_use_count_matrix(distance)
    >>> directory = get_directory_name(distance)
    >>> 
    >>> # Core utilities (genuinely shared)
    >>> # UI functions have been moved to cli.py
"""

import os
import re
from typing import List
from rich.console import Console
from rich.table import Table
from rich import box
from rich.panel import Panel
from rich.console import Group
from rich.table import Table

console = Console()

def default_votu_thresholds(multigraph: bool) -> List[float]:
    """vOTU threshold used in the paper for each mode: 0.1 for VirNest-MG, 0.8 for VirNest."""
    return [0.1] if multigraph else [0.8]


def get_valid_distance_types() -> List[str]:
    """Return list of valid distance types."""
    return ["unifrac_weighted", "unifrac_unweighted", "jaccard", "cosine"]

def validate_distance_type(distance_type: str) -> str:
    """Validate and return distance type."""
    valid_types = get_valid_distance_types()
    if distance_type not in valid_types:
        raise ValueError(f"distance_type must be one of {valid_types}, got {distance_type}")
    return distance_type

def get_distance_description(distance_type: str) -> str:
    """Get human-readable description of distance metric."""
    descriptions = {
        "unifrac_weighted": "Weighted UniFrac",
        "unifrac_unweighted": "Unweighted UniFrac",
        "jaccard": "Jaccard",
        "cosine": "Cosine similarity"
    }
    return descriptions.get(distance_type, distance_type)

def get_distance_name(distance_type: str) -> str:
    """Get short name of distance metric."""
    names = {
        "unifrac_weighted": "Weighted UniFrac",
        "unifrac_unweighted": "Unweighted UniFrac", 
        "jaccard": "Jaccard",
        "cosine": "Cosine Similarity"
    }
    return names.get(distance_type, distance_type)

def should_use_count_matrix(distance_type: str) -> bool:
    """Determine if count matrix should be used based on distance type."""
    count_types = ["unifrac_weighted", "cosine"]
    return distance_type in count_types

def should_use_weighted_unifrac(distance_type: str) -> bool:
    """Determine if weighted UniFrac should be used."""
    return distance_type == "unifrac_weighted"



def get_matrix_type_description(distance_type: str) -> str:
    """Get human-readable description of matrix type."""
    return "Count Matrix" if should_use_count_matrix(distance_type) else "Binary Presence/Absence Matrix"

def get_directory_name(distance_type: str) -> str:
    """Get directory name for distance results."""
    directory_names = {
        "unifrac_weighted": "unifrac_weighted_results",
        "unifrac_unweighted": "unifrac_unweighted_results",
        "jaccard": "jaccard_results", 
        "cosine": "cosine_results"
    }
    return directory_names.get(distance_type, f"{distance_type}_results")

def get_pa_directory_name(distance_type: str) -> str:
    """Get PA directory name based on matrix type."""
    if should_use_count_matrix(distance_type):
        return "count_matrices"
    else:
        return "presence_absence_matrices"


def show_welcome_banner():
    """Display VirNest welcome banner with workflow panel."""
    # Spacer
    console.print()

    # Main header
    console.rule("[bold cyan]VirNest[/bold cyan]", style="cyan", align="center")
    console.rule("Metagenomic Virus Clustering & Hierarchy Analysis", style="cyan", align="center")
    console.print()

    # Create a simple, clean workflow table
    steps = [
    "[cyan]1. Protein Clustering[/cyan]\n   Sequence-based clustering to define protein families.",
    "[cyan]2. Matrix Construction[/cyan]\n   Build count or presence–absence matrices for each genome.",
    "[cyan]3. Distance Computation[/cyan]\n   Calculate distances between genome profiles.",
    "[cyan]4. Taxonomic Clustering[/cyan]\n   Cluster genomes into viral OTUs based on distances."
    ]

    # Join steps into a single string with spacing
    content = "\n\n".join(steps)

    # Wrap in a cyan-bordered panel
    workflow_panel = Panel(
        content,
        title="[bold]Workflow[/bold]",
        border_style="cyan",
        padding=(1, 2),
        expand=True
    )

    # Render
    console.print(workflow_panel)




def sorted_listdir(path) -> list:
    """Directory entries in natural order (DF_2 before DF_10), independent of the filesystem.

    os.listdir order differs between filesystems (e.g. APFS on macOS, ext4 on Linux); where the
    pipeline combines several files, that order changes the result, so it is fixed here.
    """
    def key(name: str):
        return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]
    return sorted(os.listdir(path), key=key)
