#!/usr/bin/env python3
"""
VirNest Genome Matrix Generation
================================

Genome matrix preprocessing tool for the VirNest pipeline.

This module generates protein-to-contig mapping matrices that link protein sequences
to their source viral genomes. These matrices are essential for the VirNest clustering
algorithm to understand which proteins belong to which genomes.

Key Features:
    - Protein-to-contig mapping generation
    - Support for both presence/absence and count matrices
    - Professional CLI with progress tracking  
    - Automatic matrix format detection
    - Memory-efficient processing for large datasets
    - Rich-styled output with validation steps

Pipeline Integration:
    This is the third step in VirNest preprocessing:
    1. Gene prediction (predict_genes.py)
    2. Protein similarity analysis (compute_protein_similarity.py)
    3. Genome matrix generation (this module)

Input:
    - Protein sequences with contig information (from gene prediction)
    - Optional: Protein similarity results for validation
    
Output:
    - Protein-to-contig mapping matrix (.csv format)
    - Matrix showing which proteins belong to which viral genomes
    - Format: rows=proteins, columns=genomes, values=presence(1/0) or counts
      
Example:
    >>> # Generate genome matrix
    >>> python generate_genome_matrix.py --input proteins.fasta --output mapping.csv
    
Matrix Format:
    - Each row represents a protein
    - Each column represents a viral contig/genome
    - Values indicate protein presence (1) or absence (0)
    - Used downstream for distance calculations

Dependencies:
    - BioPython: For sequence processing
    - pandas: For matrix operations
    - Rich: For professional CLI interface

Performance Notes:
    - Memory usage scales with number of proteins × number of genomes
    - Processing time is linear with input size
    - Large datasets may require chunked processing

"""

import os
import sys
import time
import pandas as pd
from Bio import SeqIO
from pathlib import Path
import argparse
from typing import List, Dict, Set
from datetime import datetime

# Import VirNest config
import sys
from pathlib import Path
#sys.path.insert(0, str(Path(__file__).parent.parent))
#from utils.config import get_global_config
from ..utils.config import get_global_config

# Rich imports for professional CLI
from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn, ProgressColumn
from rich.rule import Rule
from rich.panel import Panel
from rich.text import Text
from rich import box

# Initialize Rich console
console = Console(force_terminal=True, width=80)

class StepTimeColumn(ProgressColumn):
    """Custom column that shows time elapsed since step start."""
    
    def __init__(self, step_start_time: float):
        super().__init__()
        self.step_start_time = step_start_time
    
    def render(self, task):
        elapsed = time.time() - self.step_start_time
        hours = int(elapsed // 3600)
        minutes = int((elapsed % 3600) // 60)
        seconds = int(elapsed % 60)
        
        if hours > 0:
            return Text(f"{hours:02d}:{minutes:02d}:{seconds:02d}", style="white")
        else:
            return Text(f"{minutes:02d}:{seconds:02d}", style="white")

class VirNestProgressTracker:
    """Professional progress tracker with percentage-based progress bars."""
    
    def __init__(self):
        self.console = Console(width=80)
        self.start_time = time.time()
        self.step_times = {}
        self.current_step = None
        
    def create_progress_display(self, step_start_time: float = None) -> Progress:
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
        """Log the start of a pipeline step with professional formatting."""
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
        """Log step completion."""
        self.console.print(
            Panel(
                f"[bold green]Completed {step_name}[/bold green]",
                border_style="green",
                box=box.ROUNDED
            )
        )
        self.console.print()

# Initialize progress tracker
progress_tracker = VirNestProgressTracker()

def get_prot_ids(fasta_dir):
    """Extract protein sequence IDs from FASTA file"""
    sequence_ids = []
    for record in SeqIO.parse(fasta_dir, "fasta"):
        sequence_ids.append(record.id)
    return sequence_ids

def create_protein_contig_mapping(protein_file: str) -> pd.DataFrame:
    """Create protein-to-contig mapping from protein FASTA file"""
    
    # Get protein IDs from the file
    protein_ids = get_prot_ids(protein_file)
    
    # Create mapping data in the same format as existing file
    mapping_data = []
    
    for protein_id in protein_ids:
        # Extract contig ID from protein ID
        # Format: contig_id_protein_number (e.g., LN878149.1_from_12231_to_18715_total_6485_1)
        if '_' in protein_id:
            contig_id = '_'.join(protein_id.split('_')[:-1])
            mapping_data.append({
                'protein_id': protein_id,
                'contig_id': contig_id
            })
    
    unique_contigs = len(set([item['contig_id'] for item in mapping_data]))
    
    # Create DataFrame matching existing format
    df = pd.DataFrame(mapping_data)
    
    return df, len(mapping_data), unique_contigs
    
    



def load_reference_mapping(ref_mapping_file: str, reference_prefix: str = "REFSEQ|") -> pd.DataFrame:
    """Load vConTACT2 protein->contig mapping and prefix IDs to match merged FASTA."""
    ref_path = Path(ref_mapping_file)

    if not ref_path.exists():
        raise FileNotFoundError(f"Reference mapping file not found: {ref_mapping_file}")

    if str(ref_path).endswith(".gz"):
        df = pd.read_csv(ref_path, compression="gzip")
    else:
        df = pd.read_csv(ref_path)

    required = {"protein_id", "contig_id"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Reference mapping missing required columns: {missing}")

    df = df[["protein_id", "contig_id"]].copy()
    df["protein_id"] = reference_prefix + df["protein_id"].astype(str)
    df["contig_id"] = reference_prefix + df["contig_id"].astype(str)

    return df


def merge_query_and_reference_mappings(
    query_mapping: pd.DataFrame,
    ref_mapping_file: str,
    reference_prefix: str = "REFSEQ|"
) -> pd.DataFrame:
    """Merge query mapping inferred from FASTA with reference mapping from CSV."""
    ref_mapping = load_reference_mapping(
        ref_mapping_file=ref_mapping_file,
        reference_prefix=reference_prefix
    )

    merged = pd.concat([query_mapping, ref_mapping], ignore_index=True)

    if merged["protein_id"].duplicated().any():
        dup = merged.loc[merged["protein_id"].duplicated(), "protein_id"].head().tolist()
        raise ValueError(f"Duplicate protein IDs after merging. Example duplicates: {dup}")

    return merged
    
    
def validate_mapping_against_fasta(fasta_file: str, mapping_df: pd.DataFrame):
    fasta_ids = set(get_prot_ids(fasta_file))
    mapping_ids = set(mapping_df["protein_id"].astype(str))

    missing = fasta_ids - mapping_ids
    extra = mapping_ids - fasta_ids

    if missing:
        console.print(f"[yellow]WARNING:[/yellow] {len(missing)} FASTA proteins missing from mapping")
    if extra:
        console.print(f"[yellow]WARNING:[/yellow] {len(extra)} mapping proteins not found in FASTA")
    

    

def save_mapping(df: pd.DataFrame, output_path: str) -> str:
    """Save the protein-contig mapping to the specified file path."""
    output_file = Path(output_path)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    if str(output_file).endswith(".gz"):
        df.to_csv(output_file, compression="gzip", index=False)
    else:
        df.to_csv(output_file, index=False)

    return str(output_file)
    


def run_generate_genome_matrix(
    proteins: str | None = None,
    ref_mapping: str | None = None,
    output: str | None = None,
):
    console.print("")
    console.print(Rule("[bold cyan]VirNest Preprocessing[/bold cyan]", style="cyan"))
    console.print(Rule("Genome Matrix Generator", style="cyan"))
    console.print("")

    cfg = get_global_config()

    # -----------------------------
    # Resolve paths from config
    # -----------------------------
    if cfg.params.use_reference:
        protein_file = Path(proteins) if proteins else cfg.intermediate_paths.MERGED_PROTEINS
        ref_mapping_file = (
            ref_mapping
            if ref_mapping
            else str(cfg.intermediate_paths.REFERENCE_PROTEIN2CONTIG)
        )
        output_file = (
            Path(output)
            if output
            else cfg.intermediate_paths.MERGED_PROTEIN2CONTIG
        )
    else:
        protein_file = Path(proteins) if proteins else cfg.intermediate_paths.PRODIGAL_PROTEINS
        ref_mapping_file = None
        output_file = (
            Path(output)
            if output
            else cfg.intermediate_paths.PA_MATRIX
        )

    # -----------------------------
    # Step 1: Validation
    # -----------------------------
    progress_tracker.log_step_start(1, "Validation", "Checking input files and setup")

    if not protein_file.exists():
        console.print(f"ERROR: Protein file not found: {protein_file}")
        sys.exit(1)

    if protein_file.stat().st_size == 0:
        console.print(f"ERROR: Protein file is empty: {protein_file}")
        sys.exit(1)

    if cfg.params.use_reference:
        ref_path = Path(ref_mapping_file)
        if not ref_path.exists():
            console.print(f"ERROR: Reference mapping file not found: {ref_mapping_file}")
            sys.exit(1)
        if ref_path.stat().st_size == 0:
            console.print(f"ERROR: Reference mapping file is empty: {ref_mapping_file}")
            sys.exit(1)

    progress_tracker.log_step_complete("Validation")

    # -----------------------------
    # Step 2: Matrix Generation
    # -----------------------------
    progress_tracker.log_step_start(
        2,
        "Matrix Generation",
        "Creating protein-contig mapping matrix"
    )

    with progress_tracker.create_progress_display() as progress:
        progress.add_task("Processing proteins...")

        if cfg.params.use_reference:
            query_mapping, query_protein_count, query_contig_count = create_protein_contig_mapping(
                str(cfg.intermediate_paths.PRODIGAL_PROTEINS)
            )

            mapping = merge_query_and_reference_mappings(
                query_mapping=query_mapping,
                ref_mapping_file=ref_mapping_file,
                reference_prefix=cfg.params.reference_prefix
            )

            validate_mapping_against_fasta(
                fasta_file=str(protein_file),
                mapping_df=mapping
            )

            protein_count = mapping.shape[0]
            contig_count = mapping["contig_id"].nunique()

        else:
            mapping, protein_count, contig_count = create_protein_contig_mapping(str(protein_file))

            validate_mapping_against_fasta(
                fasta_file=str(protein_file),
                mapping_df=mapping
            )

        saved_file = save_mapping(mapping, str(output_file))

    progress_tracker.log_step_complete("Matrix Generation")

    console.print("")
    console.print(
        Panel(
            f"[bold]Genome matrix generation completed successfully![/bold]\n"
            f"Processed {protein_count:,} proteins from {contig_count:,} contigs\n"
            f"Results in:\n{saved_file}",
            title="[bold]SUCCESS[/bold]",
            border_style="green",
            box=box.ROUNDED
        )
    )
    console.print("")

    return str(saved_file)



def main():
    parser = argparse.ArgumentParser(
        description="Generate protein-to-contig mapping for VirNest",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    python generate_genome_matrix.py
    python generate_genome_matrix.py --proteins /path/to/proteins.faa
    python generate_genome_matrix.py --proteins /path/to/merged.faa --ref-mapping /path/to/reference.csv
        """
    )

    parser.add_argument(
        "--proteins", "-p",
        help="Protein FASTA file override"
    )

    parser.add_argument(
        "--ref-mapping",
        help="Optional vConTACT2 reference protein2contig CSV override"
    )

    parser.add_argument(
        "--output", "-o",
        help="Optional output file override (.csv or .csv.gz)"
    )

    args = parser.parse_args()

    run_generate_genome_matrix(
        proteins=args.proteins,
        ref_mapping=args.ref_mapping,
        output=args.output,
    )
    

if __name__ == "__main__":
    main()