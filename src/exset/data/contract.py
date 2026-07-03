"""
Data contracts for input/output to exset.
"""

import numpy as np
from typing import Optional
from dataclasses import dataclass

from exset.utils.code_utils import require


@dataclass(frozen=True)
class ExsetInput:
    z: np.ndarray
    R: np.ndarray

    def __post_init__(self):
        require(self.z.ndim == 1, "z must be 1D")
        require(self.R.ndim == 2, "LD matrix must be 2D")
        require(self.R.shape[0] == self.R.shape[1], "LD matrix must be square")
        require(np.allclose(self.R, self.R.T), "LD matrix must be symmetric")
        require(all(np.diag(self.R) == 1), "LD matrix must have 1s on the diagonal")
        require(np.max(np.abs(self.R)) <= 1, "LD matrix must have values between -1 and 1")


@dataclass(frozen=True)
class ExsetOutput:
    reject_H0: bool
    pvalue: Optional[float] = None

    def __post_init__(self):
        require(
            condition=self.pvalue is not None and not (0 <= self.pvalue <= 1),
            message="pvalue must be between 0 and 1"
        )
