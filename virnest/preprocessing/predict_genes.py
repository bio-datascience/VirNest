#!/usr/bin/env python3
"""
VirNest Gene Prediction Module
==============================

Gene prediction preprocessing tool for the VirNest pipeline using Prodigal.

This module performs gene prediction on viral genome sequences to identify
protein-coding regions. It processes FASTA files containing viral contigs
and generates protein sequences for downstream similarity analysis.

Key Features:
    - Prodigal-based gene prediction optimized for viral genomes
    - Automatic contig subsampling for large datasets
    - Professional CLI with progress tracking
    - Rich-styled output with step-by-step progress
    - Input validation and error handling
    - Configurable output directories

Pipeline Integration:
    This is the first step in VirNest preprocessing, followed by:
    1. Gene prediction (this module)
    2. Protein similarity analysis (compute_protein_similarity.py)
    3. Genome matrix generation (generate_genome_matrix.py)

Input:
    - Viral genome sequences in FASTA format
    
Output:
    - GenBank (.gbk) file with gene coordinates and annotations
    - FASTA (.fasta) file with translated protein sequences
    
Example:
    >>> # Run gene prediction
    >>> python predict_genes.py --input genomes.fasta --output results/
    
Dependencies:
    - Prodigal: Gene prediction software
    - BioPython: For sequence processing
    - Rich: For professional CLI interface

"""

import shutil
import subprocess
import sys
import time
from Bio import SeqIO
from pathlib import Path
from datetime import datetime

def _resolve_tool(name: str) -> str:
    """Find a tool binary: prefer the current conda env's bin dir over system PATH."""
    conda_bin = Path(sys.executable).parent / name
    if conda_bin.exists():
        return str(conda_bin)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"Tool '{name}' not found in conda env or PATH")

# Add parent directory to path for imports
#sys.path.insert(0, str(Path(__file__).parent.parent))
#from utils import config
from ..utils import config

# Rich imports for professional CLI
from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn, ProgressColumn, BarColumn
from rich.rule import Rule
from rich.panel import Panel
from rich.text import Text
from rich.table import Table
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
    
    def create_count_progress_display(self, step_start_time: float = None) -> Progress:
        """Create progress display with count/total format."""
        if step_start_time is None:
            step_start_time = self.step_times.get(self.current_step, time.time())
        
        return Progress(
            SpinnerColumn(style="yellow"),
            TextColumn("[bold cyan]{task.description}"),
            BarColumn(),
            TextColumn("[cyan]{task.completed}/{task.total} contigs"),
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

def create_input_table(input_fasta: Path, output_dir: Path) -> Table:
    """Create a formatted table showing input files - VirNest style."""
    table = Table(box=box.ROUNDED, show_header=True, header_style="bold cyan")
    table.add_column("Input", style="bold")
    table.add_column("Path", style="dim")
    
    table.add_row("Genome File", str(input_fasta))
    table.add_row("Output Directory", str(output_dir))
    
    return table

def create_results_table(contigs: int, proteins: int, gbk_file: Path, protein_file: Path) -> Table:
    """Create a formatted results table - VirNest style."""
    table = Table(box=box.ROUNDED, show_header=False, padding=(0, 1))
    table.add_column("Parameter", style="bold", width=25)
    table.add_column("Value", style="cyan", width=50)
    
    table.add_row("Input Contigs", f"{contigs:,}")
    table.add_row("Predicted Proteins", f"{proteins:,}")
    table.add_row("Proteins per Contig", f"{proteins/contigs:.1f}")
    table.add_row("", "")  # Spacing
    table.add_row("GenBank Output", str(gbk_file.name))
    table.add_row("Protein Output", str(protein_file.name))
    
    return table

def rewrite_fasta(input_file: Path, output_file: Path):
    """Clean protein sequences by removing stop codons and normalizing headers."""
    if not input_file.exists():
        console.print(f"[bold red]ERROR:[/bold red] Protein file does not exist: {input_file}")
        sys.exit(1)
    if input_file.stat().st_size == 0:
        console.print(f"[bold red]ERROR:[/bold red] Protein file is empty: {input_file}")
        sys.exit(1)

    lines = input_file.read_text().splitlines()
    if not any(line.strip().startswith(">") for line in lines):
        console.print(f"[bold red]ERROR:[/bold red] No valid FASTA headers found in protein file.")
        sys.exit(1)

    protein_count = 0
    sequence_lines = []

    with open(output_file, 'w') as f_out:
        for line in lines:
            line = line.strip()
            if line.startswith('>'):
                protein_count += 1
                if sequence_lines:
                    f_out.write(''.join(sequence_lines) + '\n')
                    sequence_lines = []
                new_name = line.split(" #")[0]
                f_out.write(new_name + '\n')
            else:
                sequence_lines.append(line.replace('*', ''))

        if sequence_lines:
            f_out.write(''.join(sequence_lines) + '\n')

    return protein_count

def run_prodigal():
    """Run Prodigal gene prediction pipeline."""
    
    console.print("")
    console.print(Rule("[bold cyan]VirNest Preprocessing[/bold cyan]", style="cyan"))
    console.print(Rule("Gene Prediction", style="cyan"))
    console.print("")
    
    input_fasta = config.GENOME_FILE
    gbk_output = config.PRODIGAL_GBK
    protein_output = config.PRODIGAL_PROTEINS
    # Prodigal reads a normalised copy written under the output folder; the input file is never modified.
    reduced_fasta = config.GENE_PREDICTION_DIR / "input_contigs.fasta"

    # Step 1: Validation
    progress_tracker.log_step_start(1, "Validation", 
                                  "Checking input files and setup")
    
    if not input_fasta.exists():
        console.print(f"ERROR: Input FASTA file not found: {input_fasta}")
        sys.exit(1)
    if input_fasta.stat().st_size == 0:
        console.print(f"ERROR: Input FASTA file is empty.")
        sys.exit(1)

    # Count contigs
    if input_fasta.suffix == ".gz":
        import gzip
        with gzip.open(input_fasta, "rt") as handle:
            all_records = list(SeqIO.parse(handle, "fasta"))
    else:
        all_records = list(SeqIO.parse(str(input_fasta), "fasta"))
    if not all_records:
        console.print(f"ERROR: no FASTA records found in {input_fasta}")
        sys.exit(1)

    try:
        config.GENE_PREDICTION_DIR.mkdir(parents=True, exist_ok=True)
    except Exception as e:
        console.print(f"ERROR: Could not create directory {config.GENE_PREDICTION_DIR}: {e}")
        sys.exit(1)

    SeqIO.write(all_records, reduced_fasta, "fasta")

    # Clean up previous outputs
    for file in [gbk_output, protein_output]:
        if file.exists():
            file.unlink()

    progress_tracker.log_step_complete("Validation")

    # Step 2: Gene Prediction
    progress_tracker.log_step_start(2, "Gene Prediction",
                                  f"Running metagenomic gene prediction on {len(all_records)} contigs")
    
    with progress_tracker.create_progress_display() as progress:
        task = progress.add_task("Running gene prediction...")
        
        try:
            subprocess.run([
                _resolve_tool("prodigal"), "-i", str(reduced_fasta),
                "-o", str(gbk_output),
                "-a", str(protein_output),
                "-p", "meta", "-q"
            ], check=True, capture_output=True, text=True)
            
        except subprocess.CalledProcessError as e:
            console.print(f"ERROR: Prodigal failed: {e}")
            sys.exit(1)

    if not protein_output.exists() or protein_output.stat().st_size == 0:
        console.print(f"ERROR: Prodigal produced no proteins.")
        sys.exit(1)

    progress_tracker.log_step_complete("Gene Prediction")

    # Step 3: Post-processing
    progress_tracker.log_step_start(3, "Post-processing", 
                                  "Cleaning protein sequences and normalizing headers")
    
    with progress_tracker.create_progress_display() as progress:
        task = progress.add_task("Processing sequences...")
        protein_count = rewrite_fasta(protein_output, protein_output)
        
    progress_tracker.log_step_complete("Post-processing")
    
    # Final success panel
    console.print("")
    console.print(
        Panel(
            f"[bold]Gene prediction completed successfully![/bold]\nProcessed {len(all_records):,} contigs → {protein_count:,} proteins\nResults in:\n{config.GENE_PREDICTION_DIR}",
            title="[bold]SUCCESS[/bold]",
            border_style="green",
            box=box.ROUNDED
        )
    )
    console.print("")

if __name__ == "__main__":
    run_prodigal()