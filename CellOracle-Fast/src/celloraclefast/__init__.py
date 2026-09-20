"""CellOracle-Fast public API."""

from .adapter import FitReport, fit_genes_fast
from .core import (
    BackendInfo,
    bagging_ridge,
    bagging_ridge_cpu,
    bagging_ridge_cpu_batched,
    bagging_ridge_cpu_many,
    bagging_ridge_gpu,
    bagging_ridge_gpu_many,
    cuda_available,
    cuda_device_info,
    stats_from_coefficients,
)
from .sampling import BaggingSchedule, generate_bagging_schedule, host_thread_count

__all__ = [
    "BackendInfo",
    "BaggingSchedule",
    "FitReport",
    "bagging_ridge",
    "bagging_ridge_cpu",
    "bagging_ridge_cpu_batched",
    "bagging_ridge_cpu_many",
    "bagging_ridge_gpu",
    "bagging_ridge_gpu_many",
    "cuda_available",
    "cuda_device_info",
    "fit_genes_fast",
    "generate_bagging_schedule",
    "host_thread_count",
    "stats_from_coefficients",
]

__version__ = "0.2.2"
