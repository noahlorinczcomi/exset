import yaml
import argparse
import numpy as np
from pathlib import Path

from exset.utils.stats_utils import AR1, CS


def load_config(path: str) -> dict:    
    with open(path, "r") as f:
        data = yaml.safe_load(f)
    return data


def verify_config(config: dict) -> None:
    pkey = config["parameters"]
    if pkey["corr_type"] not in ["AR1", "CS"]:
        raise ValueError(f"Invalid correlation type: {pkey['corr_type']}")
    if not (0 <= pkey["corr_rho"] <= 1):
        raise ValueError(f"Invalid correlation parameter: {pkey['corr_rho']}")
    if pkey["set_size"] <= 0:
        raise ValueError(f"Invalid set size: {pkey['set_size']}")
    if pkey["iterations"] <= 0:
        raise ValueError(f"Invalid number of iterations: {pkey['iterations']}")
    return None


def main(config: dict) -> None:
    verify_config(config)
    
    pkey = config["parameters"]
    if pkey["corr_type"] == "AR1":
        R = AR1(rho=pkey["corr_rho"], n=pkey["set_size"])
    elif pkey["corr_type"] == "CS":
        R = CS(rho=pkey["corr_rho"], n=pkey["set_size"])
    else:
        raise ValueError(f"Invalid correlation type: {pkey['corr_type']}")

    data = np.random.multivariate_normal(
        mean=np.ones(pkey["set_size"]) * pkey["statistic_mean"],
        cov=R,
        size=pkey["iterations"]
    )
    
    # save simulated data and correlation matrix
    Path(config["output"]["file"]).parent.mkdir(parents=True, exist_ok=True)
    
    path_out_z = f"{config['output']['file']}_Z"
    np.save(path_out_z, data)
    print(f"Simulated Z-statistics saved to {path_out_z}.npy")
    
    path_out_r = f"{config['output']['file']}_R"
    np.save(path_out_r, R)
    print(f"Correlation matrix saved to {path_out_r}.npy")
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
