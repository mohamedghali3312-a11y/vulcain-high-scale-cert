"""
vulcain_cert: Certified Polynomial Root-Finding & Primorial NTT Package (VULCAIN v5.1)
"""

from .vulcain_v5_complete import (
    build_l1_wheel,
    isolate_ntt_moduli,
    ntt_cyclic_mul,
    mbc_annealing_v5,
    certify_blocks_smale,
    aberth_ehrlich_fast_refinement,
)

__version__ = "1.2.0"
__all__ = [
    "build_l1_wheel",
    "isolate_ntt_moduli",
    "ntt_cyclic_mul",
    "mbc_annealing_v5",
    "certify_blocks_smale",
    "aberth_ehrlich_fast_refinement",
]
