"""SmolDock: Protein folding and molecular docking pipeline."""

__version__ = "0.1.0"

from smoldock.pipeline import run_pipeline, PipelineConfig, PipelineResult

__all__ = ["run_pipeline", "PipelineConfig", "PipelineResult", "__version__"]
