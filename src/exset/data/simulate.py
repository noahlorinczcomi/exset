import yaml
import argparse
import numpy as np
import pandas as pd
from pathlib import Path
from plotnine import (
    ggplot,
    aes,
    geom_density,
    geom_line,
    labs,
    scale_color_manual,
    theme_bw,
    theme,
    element_blank
)

from exset.utils.stats_utils import AR1, CS
from exset.utils.code_utils import require


def load_config(path: str) -> dict:    
    with open(path, "r") as f:
        data = yaml.safe_load(f)
    return data


def verify_config(config: dict) -> None:
    skey = config["simulation"]
    pkey = config["parameters"]

    if pkey["corr_type"] not in ["AR1", "CS"]:
        raise ValueError(f"Invalid correlation type: {pkey['corr_type']}")
    if not (0 <= pkey["corr_rho"] <= 1):
        raise ValueError(f"Invalid correlation parameter: {pkey['corr_rho']}")
    if pkey["set_size"] <= 0:
        raise ValueError(f"Invalid set size: {pkey['set_size']}")
    if skey["iterations"] <= 0:
        raise ValueError(f"Invalid number of iterations: {skey['iterations']}")
    return None


def empirical_central_moments(
    data: np.ndarray,
    orders: list[int] = [1, 2, 3, 4, 5]
) -> dict:
    """compute empirical central moments"""
    require(min(orders) > 0, "Orders must be greater than 0")
    return {
        f"CM{order}": np.mean((data - np.mean(data)) ** order)
        for order in orders
    }


def plot_density(
    exact_statistics: np.ndarray,
    gamma_statistics: np.ndarray,
    plot_dir: str | Path,
    width: int = 6,
    height: int = 4,
    dpi: int = 300,
    verbose: bool = False
) -> None:
    """
    density plots of sampled exact data and data
    sampled from the approximating Gamma distribution
    """
    def ecdf(x):
        return [np.mean(x <= i).item() for i in x]
    
    exact_statistics.sort()
    gamma_statistics.sort()

    df = pd.DataFrame({
        "x": np.concatenate([exact_statistics, gamma_statistics]),
        "p": np.concatenate([ecdf(exact_statistics), ecdf(gamma_statistics)]),
        "type": ["exact"] * len(exact_statistics) + ["gamma"] * len(gamma_statistics)
    })

    # empirical pdf
    p1 = (
        ggplot(df, aes(x="x", color="type"))
        + geom_density(fill=None, size=1/2)
        + labs(x="Empirical statistic")
        + scale_color_manual(
            values={
                "exact": "red",
                "gamma": "blue"
            },
            labels=["Exact", "Gamma-approximated"],
            name=None
        )
        + theme_bw()
        + theme(panel_grid=element_blank())
    )

    path_out = Path(plot_dir) / "empirical_pdf.png"
    p1.save(
        filename=path_out,
        width=width,
        height=height,
        dpi=dpi,
        verbose=verbose
    )
    print(f"(plot) Saved: {path_out}")

    # empirical cdf
    p2 = (
        ggplot(df, aes(x="x", y="p", color="type"))
        + geom_line(size=1/2)
        + labs(x="Empirical statistic", y="Empirical CDF")
        + scale_color_manual(
            values={
                "exact": "red",
                "gamma": "blue"
            },
            labels=["Exact", "Gamma-approximated"],
            name=None
        )
        + theme_bw()
        + theme(panel_grid=element_blank())
    )

    path_out = Path(plot_dir) / "empirical_cdf.png"
    p2.save(
        filename=path_out,
        width=width,
        height=height,
        dpi=dpi,
        verbose=verbose
    )
    print(f"(plot) Saved: {path_out}")
    
    return None


def main(config: dict) -> None:
    verify_config(config)
    Path(config["output"]["file"]).parent.mkdir(parents=True, exist_ok=True)

    skey = config["simulation"]
    pkey = config["parameters"]

    if pkey["corr_type"] == "AR1":
        R = AR1(rho=pkey["corr_rho"], n=pkey["set_size"])
    elif pkey["corr_type"] == "CS":
        R = CS(rho=pkey["corr_rho"], n=pkey["set_size"])
    else:
        raise ValueError(f"Invalid correlation type: {pkey['corr_type']}")

    # simulated correlated Z-statistics
    rng = np.random.default_rng(skey["iterations"])
    exact_data = rng.multivariate_normal(
        mean=np.ones(pkey["set_size"]) * pkey["statistic_mean"],
        cov=R,
        size=skey["iterations"]
    )
    exact_statistics = (exact_data ** 2).sum(axis=1)
    
    # exact moments (empirical)
    exact_moments = empirical_central_moments(data=exact_statistics)

    # gamma moments (theoretical, empirical)
    null_mean = pkey["set_size"]
    null_variance = 2 * np.sum(R ** 2)
    gamma_statistics = rng.gamma(
        shape=null_mean ** 2 / null_variance,
        scale=null_variance / null_mean,
        size=skey["iterations"]
    )
    gamma_moments = empirical_central_moments(data=gamma_statistics)
    
    # plot kernel densities of sampled data
    plot_dir = Path(config["output"]["file"]).parent
    plot_density(
        exact_statistics=exact_statistics,
        gamma_statistics=gamma_statistics,
        plot_dir=plot_dir
    )

    # df of moment results
    moment_df = pd.DataFrame({
        "moment": range(1, len(exact_moments) + 1),
        "exact_value": [v for _, v in exact_moments.items()],
        "gamma_value": [v for _, v in gamma_moments.items()]
    })

    # save simulated data and correlation matrix
    path_out_z = f"{config['output']['file']}_Z"
    np.save(path_out_z, exact_data)
    print(f"(data) Z-statistics: {path_out_z}.npy")
    
    path_out_r = f"{config['output']['file']}_R"
    np.save(path_out_r, R)
    print(f"(data) Correlation matrix: {path_out_r}.npy")

    path_out_m = f"{config['output']['file']}_moments.csv"
    moment_df.to_csv(path_out_m, index=False)
    print(f"(data) Empirical moments: {path_out_m}")
    return None


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--config",
        type=str,
        required=True,
        help="Path to the YAML configuration file"
    )
    args = p.parse_args()
    config = load_config(args.config)
    print(f"Using config: {args.config}")
    main(config)
