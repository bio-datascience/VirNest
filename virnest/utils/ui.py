from __future__ import annotations

import time
from datetime import datetime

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


def display_config_and_command(config, command: str = None):
    output_dir = getattr(
        config.output_paths,
        "VIRNEST_OUTPUT_DIR",
        getattr(config.output_paths, "OUTPUT_DIR", "N/A")
    )

    console.print(
        Panel(
            f"[bold]Output Directory:[/bold] {output_dir}\n"
            f"[bold]Distance Metric:[/bold] {config.params.distance_type}\n"
            f"[bold]Multigraph:[/bold] {config.params.multigraph}\n"
            f"[bold]Use reference:[/bold] {config.params.use_reference}"
            + (f"\n[bold]Command:[/bold] {command}" if command else ""),
            title="[bold]Pipeline Configuration[/bold]",
            border_style="cyan",
            box=box.ROUNDED
        )
    )