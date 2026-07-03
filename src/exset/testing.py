import numpy as np
from scipy.stats import gamma

from exset.data.contract import ExsetInput, ExsetOutput


class HypothesisTest:
    def __init__(self, inp: ExsetInput, alpha: float = 0.05):
        """
        data input is handled by the ExsetInput dataclass, which checks for valid input.
        """
        self.z = inp.z
        self.R = inp.R
        self.alpha = alpha
    
    def mc_integrate(self, niter: int = 10000) -> ExsetOutput:
        """
        Monte Carlo integration for a hypothesis test.

        Exact as ``niter`` --> infinity and the eigenvalues of the
        pass LD matrix approach the eigenvalues of the true LD matrix
        which the passed LD matrix insteads to estimate.
        """
        ld_eigen, _ = np.linalg.eig(self.R)
        X = np.random.chisquare(
            size=(niter, len(ld_eigen)),
            df=1
        ) * ld_eigen
        stats = np.sum(X, axis=1)
        tau = np.quantile(stats, q=1 - self.alpha)
        return ExsetOutput(
            reject_H0=np.sum(self.z ** 2) > tau,
            pvalue=None
        )


    def gent(self) -> ExsetOutput:
        """
        Test based on Gamma approximation of the set-based test statistic.
        """
        null_e = self.R.shape[0]
        null_v = 2 * np.sum(self.R ** 2)
        test_statistic = np.sum(self.z ** 2)
        pvalue = gamma.sf(
            x=test_statistic,
            a=null_e ** 2 / null_v,
            scale=null_v / null_e
        )
        return ExsetOutput(
            reject_H0=pvalue < self.alpha,
            pvalue=pvalue
        )

