[![Typing SVG](https://readme-typing-svg.demolab.com?font=Fira+Code&size=17&pause=1000&color=0BB600&background=FF520000&width=700&lines=exset%3A+exact+set-based+testing+of+correlated+statistics)](https://git.io/typing-svg)

# Overview

The sum of correlated chi-squares has a probability density functions with no closed form. But, we can still exactly test the null hypothesis to which the set corresponds using `exset`.

> [!NOTE]
> [`docs/theory.pdf`](docs/theory.pdf) lays out the theory which supports the claim of exact hypothesis testing.

## Running

### Simulate data

To simulate data, create a config file such as [`simulations/type1/template.yaml`](simulations/type1/template.yaml) and run:

```bash
pixi run simulate --config simulations/type1/template.yaml
```

### Input

Input data is handled by the [`ExsetInput`](src/exset/data/contract.py) data contract and requires: 
- `z`: 1D array (vector) of possibly correlated statistics which follow a standard normal distribution under a null hypothesis
- `R`: 2D array (correlation matrix) of correlations between elements in `z` under the null hypothesis

### Output

Output is handled by the [`ExsetOutput`](src/exset/data/contract.py) data contract and returns:
- `reject_H0`: boolean (required)
- `R`: 2D array (correlation matrix) of correlations between elements in `z` under the null hypothesis

class ExsetOutput:
    reject_H0: bool
    pvalue: Optional[float] = None
