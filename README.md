# MiKa — Neural Bivariate Causal Inference

**Discover cause and effect from observational data.**

Official implementation of *Identifiable Neural Bivariate Causal Inference via Continuous BIC Optimization* by Osman Mian and Michael Kamp (**AAAI 2027**).

[![Paper](https://img.shields.io/badge/Paper-AAAI%202027-blue)](./MiKa.pdf)

**[Download the full paper (PDF), including the technical appendix.](./paper/MiKa_Networks_full.pdf)**

Given observations of two continuous variables, MiKa discovers their causal direction by jointly learning a nonlinear regression function and its complexity.

- **Adaptive neural regression:** automatically selects the width of the regression network.
- **Principled model selection:** balances goodness of fit and model complexity using a BIC-based score.
- **Theoretical guarantees:** consistent model-order selection and causal-direction recovery under the assumptions established in the paper.
- **Confidence scores:** rank causal predictions by the separation of their directional scores.

## Quick start

```bash
git clone https://github.com/kamp-lab-mlai/MiKa.git
cd MiKa
pip install numpy torch
```

Infer the causal direction between two variables in just a few lines of Python:

```python
import numpy as np
from mika2 import MiKa

# Example: X causes Y
rng = np.random.default_rng(42)
x = rng.uniform(-1, 1, 1000)
y = x**2 + 0.1 * rng.normal(size=len(x))

# Standardize both variables
x = (x - x.mean()) / x.std()
y = (y - y.mean()) / y.std()

mika = MiKa(epochs=200, batch_size=256, n_restarts=3)
score_xy, *_ = mika.predict_proba(x, y)
score_yx, *_ = mika.predict_proba(y, x)

print("X -> Y" if score_xy < score_yx else
      "Y -> X" if score_yx < score_xy else "Tie")
print("Confidence:", 1 - np.exp(-abs(score_xy - score_yx) / len(x)))
```

Replace `x` and `y` with your own paired observations. MiKa scores both candidate directions; the lower score wins. Confidence measures score separation on a scale from 0 to 1, not a calibrated probability. CUDA is used automatically when available.

## Citation

If you use MiKa in your research, please cite our paper:

```bibtex
@inproceedings{mian2027mika,
  author    = {Mian, Osman and Kamp, Michael},
  title     = {Identifiable Neural Bivariate Causal Inference via Continuous {BIC} Optimization},
  booktitle = {Proceedings of the AAAI Conference on Artificial Intelligence},
  year      = {2027}
}
```

## Reproducing the experiments

The experimental suite covers synthetic cause–effect pairs, the SIM and QCCD benchmarks, the Tübingen cause–effect pairs, and the DREAM4, Sachs, and Reged datasets. It also includes block-size, model-order search, restart, and confidence analyses.

Use the corresponding experiment scripts and their configurations. The baseline wrappers are in `methods.py`. Dataset preparation, complete hyperparameter settings, and additional experimental results are provided in the appendix of the [full paper](./MiKa.pdf). The reported experiments use an NVIDIA A100 GPU.

## Contact

[Osman Mian](mailto:osman.mian@tu-dortmund.de) · [Michael Kamp](mailto:michael.kamp@tu-dortmund.de)
