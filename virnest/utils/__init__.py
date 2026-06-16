"""
VirNest Utilities Module
========================

Configuration management and shared utilities for VirNest pipeline.
"""

from .config import (
    VirNestConfig,
    InputPaths,
    IntermediatePaths, 
    OutputPaths,
    PipelineParameters,
    set_output_dir,
    update_global_config,
    get_global_config
)

from .virnest_shared_utils import (
    get_valid_distance_types,
    validate_distance_type,
    get_distance_description,
    get_distance_name,
    should_use_count_matrix,
    should_use_weighted_unifrac,
    get_matrix_type_description,
    get_directory_name,
    get_pa_directory_name,
    show_welcome_banner
)

__all__ = [
    "VirNestConfig",
    "InputPaths", 
    "IntermediatePaths",
    "OutputPaths",
    "PipelineParameters",
    "set_output_dir",
    "update_global_config", 
    "get_global_config",
    "get_valid_distance_types",
    "validate_distance_type",
    "get_distance_description",
    "get_distance_name",
    "should_use_count_matrix",
    "should_use_weighted_unifrac",
    "get_matrix_type_description",
    "get_directory_name",
    "get_pa_directory_name",
    "show_welcome_banner"
]