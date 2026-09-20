"""scTenifoldNet-Fast public API."""

from .cpals import CPResult, cp_als_sparse, tensor_decomposition_fast
from .dregulation import DRegulationResult, boxcox_lambda_mass, d_regulation
from .manifold import (
    correspondence_weight,
    joint_laplacian_dense,
    joint_laplacian_matvec,
    manifold_alignment,
)
from .networks import (
    cpm_normalization,
    make_networks,
    make_networks_threadpool_workers,
)
from .pcnet import (
    apply_prior_soft_constraint,
    pcnet,
    pcr_coefficients_direct,
    pcr_coefficients_gpu,
    pcr_coefficients_loo,
    pcr_coefficients_secular,
    prior_mask_from_edges,
    select_pcnet_backend,
)
from .pipeline import TenifoldResult, compare_tensor_networks, sc_tenifold_net
from .secular import secular_batch_threadpool_workers, secular_topr_batch
from .utils import cuda_available, cuda_device_info, standardize_like_r

__all__ = [
    "CPResult",
    "DRegulationResult",
    "TenifoldResult",
    "apply_prior_soft_constraint",
    "boxcox_lambda_mass",
    "compare_tensor_networks",
    "correspondence_weight",
    "cp_als_sparse",
    "cpm_normalization",
    "cuda_available",
    "cuda_device_info",
    "d_regulation",
    "joint_laplacian_dense",
    "joint_laplacian_matvec",
    "make_networks",
    "make_networks_threadpool_workers",
    "manifold_alignment",
    "pcnet",
    "pcr_coefficients_direct",
    "pcr_coefficients_gpu",
    "pcr_coefficients_loo",
    "pcr_coefficients_secular",
    "prior_mask_from_edges",
    "sc_tenifold_net",
    "secular_batch_threadpool_workers",
    "secular_topr_batch",
    "select_pcnet_backend",
    "standardize_like_r",
    "tensor_decomposition_fast",
]

__version__ = "0.3.2"
