"""
VirNest Configuration Management
================================

Comprehensive configuration system for the VirNest pipeline with support for multiple
distance metrics, dynamic directory management, and flexible parameter handling.

This module provides:
    - Input/output path management with automatic directory creation
    - Distance-specific directory structures for organized results
    - Parameter validation and default value management
    - Rich-styled logging and configuration display
    - Global configuration state management

Key Classes:
    InputPaths: Management of raw input file paths
    IntermediatePaths: Management of preprocessing and intermediate files
    OutputPaths: Dynamic output directory structure for different analysis types
    VirNestParameters: All pipeline parameters with validation
    VirNestConfig: Complete configuration management system

Features:
    - Automatic distance-specific output directories (e.g., unifrac_results/, jaccard_results/)
    - Matrix type selection based on distance metric (count vs presence/absence)
    - Input file validation with detailed error reporting
    - Configuration export/import capabilities
    - Thread-safe global configuration management

Example:
    >>> config = VirNestConfig()
    >>> config.update_parameters(distance_type="jaccard", multigraph=True)
    >>> config.create_output_directories("jaccard")
    >>> pa_dir = config.get_pa_output_dir("jaccard")
"""

import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union, List
from rich.console import Console
from rich.panel import Panel
from rich.text import Text
from rich import box

# Add the current directory to Python path for imports
current_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(current_dir))

# Import shared utilities to eliminate duplication
from .virnest_shared_utils import (
    get_valid_distance_types, get_distance_name,
    get_distance_description, should_use_count_matrix, should_use_weighted_unifrac,
    get_matrix_type_description, get_directory_name,
    get_pa_directory_name
)

# Initialize Rich console for beautiful logging
console = Console()

@dataclass
class InputPaths:
    """
    Container for paths to all raw input files used in the pipeline.
    
    This class manages paths to the original input data files that serve as the
    starting point for VirNest analysis. It validates file existence and provides
    easy access to input files.
    
    Attributes:
        ROOT_DIR (Path): Root directory of the project
        RAW_DIR (Path): Directory containing raw input files
        GENOME_FILE (Path): Path to viral genome FASTA file
        ABUNDANCE_MATRIX_RAW (Path): Path to raw abundance matrix file
        
    Methods:
        validate(): Check if all required input files exist
        
    Example:
        >>> input_paths = InputPaths(project_root)
        >>> if input_paths.validate():
        ...     print("All input files found")
        >>> genome_file = input_paths.GENOME_FILE
    """
    
    def __init__(self, root_dir: Path):
        self.ROOT_DIR = root_dir
        self.RAW_DIR = root_dir.parent / "data" / "raw"
        
        self.GENOME_FILE = self.RAW_DIR / "genomes" / "filtered_5000_400_genus_similar_IBD.fasta"
        self.ABUNDANCE_MATRIX_RAW = self.RAW_DIR / "abundance_matrix" / "Abundance_matrix.csv"
    
    def validate(self) -> bool:
        """Check whether all required input files exist."""
        required_files = [self.GENOME_FILE, self.ABUNDANCE_MATRIX_RAW]
        missing_files = [f for f in required_files if not f.exists()]
        
        if missing_files:
            # Import rich_log locally to avoid circular imports
            from ..cli import rich_log
            rich_log(f"Missing input files: {[str(f) for f in missing_files]}", "warning")
            return False
        return True

@dataclass
class IntermediatePaths:
    """Container for all intermediate files and processing directories."""

    def __init__(self, root_dir: Path, intermediate_base: Optional[Path] = None):
        self.ROOT_DIR = root_dir
        # Per-run isolation: when a custom output dir is set, intermediates live
        # inside it so concurrent/sequential study runs never overwrite each other.
        self.INTERMEDIATE_DIR = (
            intermediate_base
            if intermediate_base is not None
            else root_dir.parent / "data" / "virnest_preprocesing"
        )
        
        # Gene prediction
        self.GENE_PREDICTION_DIR = self.INTERMEDIATE_DIR / "gene_prediction"
        self.PRODIGAL_GBK = self.GENE_PREDICTION_DIR / "coords.gbk"
        self.PRODIGAL_PROTEINS = self.GENE_PREDICTION_DIR / "prodigal_400_genus_s_ibd_contigs.fasta"
        
        # Reference augmentation — v211 is the canonical reference.
        # VIRNEST_REFERENCE_DIR env var overrides the default so the package
        # works correctly when pip-installed outside its source tree (e.g. Colab).
        _ref_env = os.environ.get("VIRNEST_REFERENCE_DIR")
        self.REFERENCE_DIR = (
            Path(_ref_env) if _ref_env
            else root_dir.parent / "data" / "reference_viral_genome"
        )
        self.REFERENCE_PROTEINS       = self.REFERENCE_DIR / "ViralRefSeq-prokaryotes-v211.faa.gz"
        self.REFERENCE_PROTEIN2CONTIG = self.REFERENCE_DIR / "ViralRefSeq-prokaryotes-v211.protein2contig.csv"
        self.REFERENCE_TAXONOMY       = self.REFERENCE_DIR / "ViralRefSeq-prokaryotes-v211.Merged-reference.csv"
        
        # Merged proteins / mapping
        self.MERGED_PROTEINS = self.GENE_PREDICTION_DIR / "merged_query_reference_proteins.faa"
        self.MERGED_PROTEIN2CONTIG = (
            self.INTERMEDIATE_DIR / "virnest_input" / "presence_absence_matrix" / "merged_proteins_contigs.csv.gz"
        )
        
        # VirNest inputs
        self.VIRNEST_INPUT_DIR = self.INTERMEDIATE_DIR / "virnest_input"
        self.PA_MATRIX = self.VIRNEST_INPUT_DIR / "presence_absence_matrix" / "presence_absence_proteins_contigs.csv.gz"
        self.MMSEQS2_DIR = self.VIRNEST_INPUT_DIR / "protein_similarity"
        self.MMSEQS2_OUTPUT = self.MMSEQS2_DIR / "net_only_genome_400_genus_virn.m8"
        self.MMSEQS2_OUTPUT_MERGED = self.MMSEQS2_DIR / "net_query_plus_refseq.m8"
@dataclass  
class OutputPaths:
    """Container for all output directory paths with dynamic distance type handling."""
    
    def __init__(self, base_output_dir: Path):
        self.VIRNEST_OUTPUT_DIR = base_output_dir
        self._setup_output_structure()
    
    def _setup_output_structure(self):
        """Internal method to assign all structured output paths using standard naming."""
        self.PCS_DF_DIR = self.VIRNEST_OUTPUT_DIR / "procs_results" / "df_results"
        self.PCS_TREE_DIR = self.VIRNEST_OUTPUT_DIR / "procs_results" / "tree_results"
        
        self.VC_DF_DIR = self.VIRNEST_OUTPUT_DIR / "vOTU" / "hierarchy"
        self.VC_TREE_DIR = self.VIRNEST_OUTPUT_DIR / "vOTU" / "virus_tree"
        self.ABUNDANCE_DIR = self.VIRNEST_OUTPUT_DIR / "abundance"
        self.TEMP_DIR = self.VIRNEST_OUTPUT_DIR / "temp"
        self.BIOM_DIR = self.TEMP_DIR / "biom"
    
    def get_pa_dir(self, distance_type: str) -> Path:
        """Get the appropriate PA directory based on distance type."""
        pa_dir_name = get_pa_directory_name(distance_type)
        return self.VIRNEST_OUTPUT_DIR / pa_dir_name
    
    def get_distance_dir(self, distance_type: str) -> Path:
        """Get the appropriate directory for a distance type using dynamic naming."""
        dir_name = get_directory_name(distance_type)  # e.g., "jaccard_results", "cosine_results"
        return self.VIRNEST_OUTPUT_DIR / dir_name
    
    def create_directories(self, distance_type: str = "unifrac_unweighted"):
        """Create all output subdirectories required for the pipeline."""
        # Always create these directories (including VC_TREE_DIR for all methods)
        base_directories = [
            self.VIRNEST_OUTPUT_DIR, self.PCS_DF_DIR, self.VC_DF_DIR, self.VC_TREE_DIR,
            self.ABUNDANCE_DIR, self.TEMP_DIR
        ]
        
        # Only create phylogenetic tree directories for UniFrac
        if distance_type.startswith("unifrac"):
            base_directories.extend([self.PCS_TREE_DIR, self.BIOM_DIR])
        
        # Create PA directory with appropriate name
        pa_dir = self.get_pa_dir(distance_type)
        
        # Create distance-specific directory dynamically
        distance_dir = self.get_distance_dir(distance_type)
        
        # Combine all directories to create
        all_directories = base_directories + [pa_dir, distance_dir]
        
        for directory in all_directories:
            directory.mkdir(parents=True, exist_ok=True)

@dataclass
class PipelineParameters:
    """
    Stores all configurable parameters for running the VirNest pipeline.
    Updated to use explicit distance types and shared utilities.
    """
    
    # Protein clustering parameters
    vOTU_thresholds: List[float] = field(default_factory=lambda: [0.8])
    
    multigraph: bool = True
    e_value: float = 1e-5
    bit_score: int = 50
    protein_network_threshold: int = 2
    min_protein_component_size: int = 60
    align_same_level: bool = True
    weighted_proteins: bool = True
    seed_: int = 42
    distribution_type: str = "real-exponential"
    
    # Presence/absence parameters
    min_prot_in_procs: List[int] = field(default_factory=lambda: [2])
    
    # Distance calculation parameters
    distance_type: str = "unifrac_unweighted"
    
    # Viral clustering parameters
    min_votu_size: int = 0
    weighted_vOTU: bool = False
    weighted_tree: bool = True

    # Reference augmentation
    use_reference: bool = True
    reference_prefix: str = "REFSEQ|"
    
    def __post_init__(self):
        self._validate_parameters()
    
    def _validate_parameters(self):
        valid_distance_types = get_valid_distance_types()
        if self.distance_type not in valid_distance_types:
            raise ValueError(f"distance_type must be one of {valid_distance_types}, got {self.distance_type}")
        
        if not self.vOTU_thresholds or not all(0 <= t <= 1 for t in self.vOTU_thresholds):
            raise ValueError("vOTU_thresholds must be non-empty list of values between 0 and 1")
        
        if self.e_value <= 0:
            raise ValueError("e_value must be positive")
        
        if self.bit_score < 0:
            raise ValueError("bit_score must be non-negative")
        
        if self.protein_network_threshold < 0:
            raise ValueError("protein_network_threshold must be non-negative")
        
        if not isinstance(self.use_reference, bool):
            raise ValueError("use_reference must be True or False")
        
        if not isinstance(self.reference_prefix, str) or len(self.reference_prefix) == 0:
            raise ValueError("reference_prefix must be a non-empty string")
            
    def __post_init__(self):
        """Validate parameters after initialization."""
        self._validate_parameters()
    
    def _validate_parameters(self):
        """Validate parameter values and combinations."""
        # Validate distance type using shared utilities
        valid_distance_types = get_valid_distance_types()
        if self.distance_type not in valid_distance_types:
            raise ValueError(f"distance_type must be one of {valid_distance_types}, got {self.distance_type}")
        
        # Validate thresholds
        if not self.vOTU_thresholds or not all(0 <= t <= 1 for t in self.vOTU_thresholds):
            raise ValueError("vOTU_thresholds must be non-empty list of values between 0 and 1")
        
        # Validate numeric parameters
        if self.e_value <= 0:
            raise ValueError("e_value must be positive")
        
        if self.bit_score < 0:
            raise ValueError("bit_score must be non-negative")
        
        if self.protein_network_threshold < 0:
            raise ValueError("protein_network_threshold must be non-negative")
    
    
    @property
    def use_count(self) -> bool:
        """Determine if count matrix should be used based on distance type."""
        return should_use_count_matrix(self.distance_type)
    
    @property
    def weighted_unifrac(self) -> bool:
        """Determine if weighted UniFrac should be used based on distance type."""
        return should_use_weighted_unifrac(self.distance_type)
    
    def get_matrix_type_description(self) -> str:
        """Get human-readable description of matrix type."""
        return get_matrix_type_description(self.distance_type)
    
    def get_distance_description(self) -> str:
        """Get human-readable description of the distance metric."""
        return get_distance_description(self.distance_type)
    
    def get_distance_name(self) -> str:
        """Get short name of the distance metric."""
        return get_distance_name(self.distance_type)
    
    def get_cli_args(self) -> List[str]:
        """
        Generate CLI arguments list for the virnest_cli.py script.
        Updated for new distance type system.
        """
        args = [
            "--distance-type", self.distance_type,  
            "--protein-network-threshold", str(self.protein_network_threshold),
            "--e-value", str(self.e_value),
            "--bit-score", str(self.bit_score),
            "--seed_", str(self.seed_),
            "--distribution-type", self.distribution_type,
        ]
        
        # Add boolean flags
        if not self.multigraph:
            args.append("--single-tree")
        else:
            args.append("--multigraph")
        
        if not self.weighted_proteins:
            args.append("--unweighted-proteins")
        
        if not self.align_same_level:
            args.append("--no-align-same-level")
        
        if self.weighted_vOTU:
            args.append("--weighted-vOTU")
        
        if not self.weighted_tree:
            args.append("--unweighted-tree")
        
        # Add threshold values
        for threshold in self.vOTU_thresholds:
            args.extend(["--votu-thresholds", str(threshold)])
        
        # Add min protein values
        for min_prot in self.min_prot_in_procs:
            args.extend(["--min-prot-in-procs", str(min_prot)])
        
        return args

class VirNestConfig:
    """
    Unified configuration class for the VirNest pipeline.
    Enhanced with better parameter validation and shared utilities integration.
    """
    
    def __init__(self, root_dir: Optional[Path] = None, output_dir: Optional[Union[str, Path]] = None):
        """Initialize VirNest configuration."""
        # Determine root directory
        if root_dir is None:
            self.root_dir = Path(__file__).resolve().parent.parent
        else:
            self.root_dir = Path(root_dir)
        
        # Setup paths
        self.input_paths = InputPaths(self.root_dir)
        self.intermediate_paths = IntermediatePaths(self.root_dir)
        
        # Default output directory
        default_output = self.root_dir.parent / "data" / "virnest_output"
        if output_dir:
            output_base = Path(output_dir)
        else:
            output_base = Path(os.getenv("VIRNEST_OUTPUT_DIR", default_output))
        
        self.output_paths = OutputPaths(output_base)
        
        # Pipeline parameters
        self.params = PipelineParameters()
        
        # Legacy compatibility - maintain old global variables
        self._setup_legacy_compatibility()
    
    def _setup_legacy_compatibility(self):
        """Set up all global path variables to maintain compatibility with older code."""
        global ROOT_DIR, RAW_DIR, GENOME_FILE, ABUNDANCE_MATRIX_RAW
        global INTERMEDIATE_DIR, GENE_PREDICTION_DIR, PRODIGAL_GBK, PRODIGAL_PROTEINS
        global VIRNEST_OUTPUT_DIR, PCS_DF_DIR, PCS_TREE_DIR, PA_DIR
        global VC_DF_DIR, VC_TREE_DIR, TEMP_DIR, BIOM_DIR
        global REFERENCE_DIR, REFERENCE_PROTEINS, REFERENCE_PROTEIN2CONTIG, REFERENCE_TAXONOMY
        global MERGED_PROTEINS, MERGED_PROTEIN2CONTIG
        global VIRNEST_INPUT_DIR, PA_MATRIX, MMSEQS2_DIR, MMSEQS2_OUTPUT, MMSEQS2_OUTPUT_MERGED
        global USE_REFERENCE, REFERENCE_PREFIX
        
        # Root and input paths
        ROOT_DIR = self.root_dir
        RAW_DIR = self.input_paths.RAW_DIR
        GENOME_FILE = self.input_paths.GENOME_FILE
        ABUNDANCE_MATRIX_RAW = self.input_paths.ABUNDANCE_MATRIX_RAW
        
        # Intermediate paths
        INTERMEDIATE_DIR = self.intermediate_paths.INTERMEDIATE_DIR
        GENE_PREDICTION_DIR = self.intermediate_paths.GENE_PREDICTION_DIR
        PRODIGAL_GBK = self.intermediate_paths.PRODIGAL_GBK
        PRODIGAL_PROTEINS = self.intermediate_paths.PRODIGAL_PROTEINS
        VIRNEST_INPUT_DIR = self.intermediate_paths.VIRNEST_INPUT_DIR
        PA_MATRIX = self.intermediate_paths.PA_MATRIX
        MMSEQS2_DIR = self.intermediate_paths.MMSEQS2_DIR
        MMSEQS2_OUTPUT = self.intermediate_paths.MMSEQS2_OUTPUT
        
        # Output paths
        VIRNEST_OUTPUT_DIR = self.output_paths.VIRNEST_OUTPUT_DIR
        PCS_DF_DIR = self.output_paths.PCS_DF_DIR
        PCS_TREE_DIR = self.output_paths.PCS_TREE_DIR
        PA_DIR = self.output_paths.get_pa_dir(self.params.distance_type) 
        VC_DF_DIR = self.output_paths.VC_DF_DIR
        VC_TREE_DIR = self.output_paths.VC_TREE_DIR
        TEMP_DIR = self.output_paths.TEMP_DIR
        BIOM_DIR = self.output_paths.BIOM_DIR
        
        # Intermediate paths
        INTERMEDIATE_DIR = self.intermediate_paths.INTERMEDIATE_DIR
        GENE_PREDICTION_DIR = self.intermediate_paths.GENE_PREDICTION_DIR
        PRODIGAL_GBK = self.intermediate_paths.PRODIGAL_GBK
        PRODIGAL_PROTEINS = self.intermediate_paths.PRODIGAL_PROTEINS
        
        REFERENCE_DIR = self.intermediate_paths.REFERENCE_DIR
        REFERENCE_PROTEINS = self.intermediate_paths.REFERENCE_PROTEINS
        REFERENCE_PROTEIN2CONTIG = self.intermediate_paths.REFERENCE_PROTEIN2CONTIG
        REFERENCE_TAXONOMY = self.intermediate_paths.REFERENCE_TAXONOMY
        
        MERGED_PROTEINS = self.intermediate_paths.MERGED_PROTEINS
        MERGED_PROTEIN2CONTIG = self.intermediate_paths.MERGED_PROTEIN2CONTIG
        
        VIRNEST_INPUT_DIR = self.intermediate_paths.VIRNEST_INPUT_DIR
        PA_MATRIX = self.intermediate_paths.PA_MATRIX
        MMSEQS2_DIR = self.intermediate_paths.MMSEQS2_DIR
        MMSEQS2_OUTPUT = self.intermediate_paths.MMSEQS2_OUTPUT
        MMSEQS2_OUTPUT_MERGED = self.intermediate_paths.MMSEQS2_OUTPUT_MERGED
        
        # Parameters
        USE_REFERENCE = self.params.use_reference
        REFERENCE_PREFIX = self.params.reference_prefix
    
    def set_output_directory(self, new_output_dir: Union[str, Path]):
        """Reassign the base output directory and reinitialize path attributes."""
        new_output_dir = Path(new_output_dir)
        self.output_paths = OutputPaths(new_output_dir)
        # Isolate intermediate files inside the run's output directory so that
        # parallel or sequential study runs never clobber each other's intermediates.
        self.intermediate_paths = IntermediatePaths(
            self.root_dir,
            intermediate_base=new_output_dir / "intermediate",
        )
        self._setup_legacy_compatibility()
    
    def update_parameters(self, **kwargs):
        """
        Update pipeline parameters with validation.
        
        Args:
            **kwargs: Parameter names and values to update
        """
        for key, value in kwargs.items():
            if hasattr(self.params, key):
                setattr(self.params, key, value)
            else:
                raise ValueError(f"Unknown parameter: {key}")
        
        # Re-validate after updates
        self.params._validate_parameters()
        # Update legacy compatibility after parameter changes
        self._setup_legacy_compatibility()
    
    def create_output_directories(self, distance_type: Optional[str] = None):
        """Create all output folders needed for a run based on the distance type."""
        if distance_type is None:
            distance_type = self.params.distance_type
        self.output_paths.create_directories(distance_type)
    
    def validate_inputs(self) -> bool:
        """Check that all necessary input files are present."""
        return self.input_paths.validate()
    
    def get_distance_output_dir(self, distance_type: Optional[str] = None) -> Path:
        """Get the output directory for a specific distance type."""
        if distance_type is None:
            distance_type = self.params.distance_type
        return self.output_paths.get_distance_dir(distance_type)
    
    def get_pa_output_dir(self, distance_type: Optional[str] = None) -> Path:
        """Get the PA output directory for a specific distance type."""
        if distance_type is None:
            distance_type = self.params.distance_type
        return self.output_paths.get_pa_dir(distance_type)

# Create default global configuration instance
_default_config = VirNestConfig()

def set_output_dir(base_dir: Path):
    """
    Set the global output directory for VirNest pipeline.
    
    Args:
        base_dir (Path): Base directory for all pipeline outputs
    """
    """
    Globally override the output directory used by the pipeline.
    
    This function updates both the configuration instance and
    all global variables for compatibility with older scripts.
    """
    _default_config.set_output_directory(base_dir)

def update_global_config(**kwargs):
    """
    Update the global configuration parameters.
    
    Args:
        **kwargs: Parameter names and values to update
    """
    _default_config.update_parameters(**kwargs)

def get_global_config() -> VirNestConfig:
    """
    Get the current global VirNest configuration.
    
    Returns:
        VirNestConfig: Current global configuration instance
    """
    """Get the global configuration instance."""
    return _default_config

# Export all original path names for backward compatibility
ROOT_DIR = _default_config.root_dir
RAW_DIR = _default_config.input_paths.RAW_DIR
GENOME_FILE = _default_config.input_paths.GENOME_FILE
ABUNDANCE_MATRIX_RAW = _default_config.input_paths.ABUNDANCE_MATRIX_RAW

INTERMEDIATE_DIR = _default_config.intermediate_paths.INTERMEDIATE_DIR
GENE_PREDICTION_DIR = _default_config.intermediate_paths.GENE_PREDICTION_DIR
PRODIGAL_GBK = _default_config.intermediate_paths.PRODIGAL_GBK
PRODIGAL_PROTEINS = _default_config.intermediate_paths.PRODIGAL_PROTEINS
VIRNEST_INPUT_DIR = _default_config.intermediate_paths.VIRNEST_INPUT_DIR
PA_MATRIX = _default_config.intermediate_paths.PA_MATRIX
MMSEQS2_DIR = _default_config.intermediate_paths.MMSEQS2_DIR
MMSEQS2_OUTPUT = _default_config.intermediate_paths.MMSEQS2_OUTPUT

VIRNEST_OUTPUT_DIR = _default_config.output_paths.VIRNEST_OUTPUT_DIR
PCS_DF_DIR = _default_config.output_paths.PCS_DF_DIR
PCS_TREE_DIR = _default_config.output_paths.PCS_TREE_DIR
PA_DIR = _default_config.output_paths.get_pa_dir(_default_config.params.distance_type)
VC_DF_DIR = _default_config.output_paths.VC_DF_DIR
VC_TREE_DIR = _default_config.output_paths.VC_TREE_DIR
TEMP_DIR = _default_config.output_paths.TEMP_DIR
BIOM_DIR = _default_config.output_paths.BIOM_DIR