#!/usr/bin/env python3
"""
VirNest Protein Similarity Analysis
===================================

Run MMseqs2 on query proteins, optionally merged with reference proteins.
"""

import shutil
import subprocess
import sys
import time
import gzip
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

import requests
from Bio import SeqIO
from Bio.SeqIO.FastaIO import FastaIterator

# Add parent directory to path for imports
#sys.path.insert(0, str(Path(__file__).parent.parent))
#from utils.config import get_global_config
from ..utils.config import get_global_config


from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn, ProgressColumn
from rich.rule import Rule
from rich.panel import Panel
from rich.text import Text
from rich import box


console = Console(force_terminal=True, width=80)


class StepTimeColumn(ProgressColumn):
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
        return Text(f"{minutes:02d}:{seconds:02d}", style="white")


class VirNestProgressTracker:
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
        self.console.print(
            Panel(
                f"[bold green]Completed {step_name}[/bold green]",
                border_style="green",
                box=box.ROUNDED
            )
        )
        self.console.print()


progress_tracker = VirNestProgressTracker()


def _download_file(url: str, target_path: Path, chunk_size: int = 8192) -> None:
    with requests.get(url, stream=True, timeout=120) as response:
        response.raise_for_status()
        with open(target_path, "wb") as handle:
            for chunk in response.iter_content(chunk_size=chunk_size):
                if chunk:
                    handle.write(chunk)


def ensure_reference_viral_genome_dir_and_download(output_dir: Path) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    files_to_download = {
        "ViralRefSeq-prokaryotes-v211.faa.gz":
            "https://bitbucket.org/MAVERICLab/vcontact2/raw/master/vcontact2/data/ViralRefSeq-prokaryotes-v211.faa.gz",
        "ViralRefSeq-prokaryotes-v211.protein2contig.csv":
            "https://bitbucket.org/MAVERICLab/vcontact2/raw/master/vcontact2/data/ViralRefSeq-prokaryotes-v211.protein2contig.csv",
        "ViralRefSeq-prokaryotes-v211.Merged-reference.csv":
            "https://bitbucket.org/MAVERICLab/vcontact2/raw/master/vcontact2/data/ViralRefSeq-prokaryotes-v211.Merged-reference.csv",
    }

    downloaded_files = {}

    for filename, url in files_to_download.items():
        target_path = output_dir / filename
        if target_path.exists():
            console.print(f"[green][OK][/green] Already exists: {target_path}")
            downloaded_files[filename] = str(target_path)
            continue

        console.print(f"[yellow][DOWNLOAD][/yellow] {filename}")
        _download_file(url, target_path)
        console.print(f"[green][SAVED][/green] {target_path}")
        downloaded_files[filename] = str(target_path)

    return downloaded_files


def merge_query_and_reference_proteins(
    query_fasta: Path,
    ref_fasta_gz: Path,
    merged_fasta: Path,
    reference_prefix: str = "REFSEQ|"
) -> Path:
    merged_fasta.parent.mkdir(parents=True, exist_ok=True)

    with open(merged_fasta, "w") as out_handle:
        for rec in SeqIO.parse(str(query_fasta), "fasta"):
            SeqIO.write(rec, out_handle, "fasta")

        with gzip.open(ref_fasta_gz, "rt") as ref_handle:
            for rec in SeqIO.parse(ref_handle, "fasta"):
                rec.id = f"{reference_prefix}{rec.id}"
                rec.name = rec.id
                rec.description = rec.id
                SeqIO.write(rec, out_handle, "fasta")

    return merged_fasta


def is_fasta(file_path: Path) -> bool:
    try:
        with open(file_path) as handle:
            next(FastaIterator(handle))
        return True
    except Exception:
        return False


def run_mmseqs2() -> Path:
    """
    Run MMseqs2 easy-search on query proteins, or query+reference proteins if enabled.
    Returns the output .m8 path.
    """
    cfg = get_global_config()

    console.print("")
    console.print(Rule("[bold cyan]VirNest Preprocessing[/bold cyan]", style="cyan"))
    console.print(Rule("Protein Similarity Analysis", style="cyan"))
    console.print("")

    if cfg.params.use_reference:
        ref_fasta = cfg.intermediate_paths.REFERENCE_PROTEINS
        if not ref_fasta.exists():
            # Fall back to downloading the legacy vConTACT2 v211 subset
            ref_files = ensure_reference_viral_genome_dir_and_download(
                output_dir=cfg.intermediate_paths.REFERENCE_DIR
            )
            ref_fasta = Path(ref_files["ViralRefSeq-prokaryotes-v211.faa.gz"])

        protein_file = merge_query_and_reference_proteins(
            query_fasta=cfg.intermediate_paths.PRODIGAL_PROTEINS,
            ref_fasta_gz=ref_fasta,
            merged_fasta=cfg.intermediate_paths.MERGED_PROTEINS,
            reference_prefix=cfg.params.reference_prefix
        )
        mmseqs2_output = cfg.intermediate_paths.MMSEQS2_OUTPUT_MERGED
    else:
        protein_file = cfg.intermediate_paths.PRODIGAL_PROTEINS
        mmseqs2_output = cfg.intermediate_paths.MMSEQS2_OUTPUT

    cfg.intermediate_paths.MMSEQS2_DIR.mkdir(parents=True, exist_ok=True)

    if not protein_file.exists():
        raise FileNotFoundError(f"Protein file not found: {protein_file}")
    if protein_file.stat().st_size == 0:
        raise ValueError(f"Protein file is empty: {protein_file}")
    if not is_fasta(protein_file):
        raise ValueError(f"Invalid FASTA file: {protein_file}")

    protein_count = 0
    with open(protein_file) as handle:
        for _ in FastaIterator(handle):
            protein_count += 1

    progress_tracker.log_step_start(
        1,
        "Similarity Analysis",
        f"Computing all-vs-all similarities for {protein_count:,} proteins"
    )

    with progress_tracker.create_progress_display() as progress:
        progress.add_task("Running MMseqs2 analysis...")

        subprocess.run(
            [
                _resolve_tool("mmseqs"), "easy-search",
                str(protein_file), str(protein_file),
                str(mmseqs2_output),
                str(mmseqs2_output.parent / "mmseqs_tmp"),
                "--split-memory-limit", "10G",
            ],
            check=True,
            capture_output=True,
            text=True
        )

    progress_tracker.log_step_complete("Similarity Analysis")

    line_count = 0
    if mmseqs2_output.exists():
        with open(mmseqs2_output, "r") as f:
            line_count = sum(1 for _ in f)

    console.print("")
    console.print(
        Panel(
            f"[bold]Protein similarity analysis completed successfully![/bold]\n"
            f"Processed {protein_count:,} proteins → {line_count:,} similarity pairs\n"
            f"Results in:\n{mmseqs2_output}",
            title="[bold]SUCCESS[/bold]",
            border_style="green",
            box=box.ROUNDED
        )
    )
    console.print("")

    return mmseqs2_output


def main():
    run_mmseqs2()


if __name__ == "__main__":
    main()