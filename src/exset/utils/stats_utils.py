import numpy as np
from scipy.linalg import toeplitz


def AR1(rho: float, n: int) -> np.ndarray:
    """
    Generate an AR(1) correlation matrix of size n x n with parameter rho.
    """
    return rho ** toeplitz(np.arange(n))


def CS(rho: float, n: int) -> np.ndarray:
    """
    Generate a compound symmetry correlation matrix of size n x n with parameter rho.
    """
    return (1 - rho) * np.eye(n) + rho * np.ones((n, n))

