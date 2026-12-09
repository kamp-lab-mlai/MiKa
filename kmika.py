import math
import random
import gc

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import TensorDataset, DataLoader


# -------------------------
# Reproducibility
# -------------------------

def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)


# -------------------------
# Width-gated ReLU
# -------------------------

class WidthGatedReLU(nn.Module):
    """
    Block-gated ReLU.

    Hidden neurons are grouped into blocks of size ceil(log(n)).
    Block j is active roughly if j <= k.

    Thus k is the relaxed number of active blocks and the active neuron
    width is approximately

        active_width = k * ceil(log(n)).

    During training, the gate is piecewise-linear around the boundary so that
    k can be trained by gradient descent. During evaluation, hard_eval=True
    uses the exact hard block gate.
    """

    def __init__(self, hidden_dim, dataset_size, init_fraction=0.3,
                 tau=10.0, hard_eval=True, b_size=None,k_fix=None):
        super().__init__()

        if hidden_dim < 1:
            raise ValueError("hidden_dim must be positive.")
        if dataset_size <= 1:
            raise ValueError("dataset_size must be larger than 1.")

        self.hidden_dim = int(hidden_dim)
        self.tau = float(tau)
        self.hard_eval = bool(hard_eval)

        log_n = math.log(dataset_size)
        block_size = max(1, int(math.ceil(log_n))) if b_size is None else b_size
        num_blocks = int(math.ceil(hidden_dim / block_size))

        # Neuron-level block index: [1, ..., 1, 2, ..., 2, ...]
        j = torch.arange(1, num_blocks + 1, dtype=torch.float32)
        j = j.repeat_interleave(block_size)[:hidden_dim]

        self.block_size = block_size
        self.num_blocks = num_blocks
        self.register_buffer("j", j)
        self.register_buffer("log_n", torch.tensor(log_n, dtype=torch.float32))
        self.register_buffer("k_max", torch.tensor(float(num_blocks), dtype=torch.float32))
        #import ipdb;ipdb.set_trace()
        self.train_k=True
        if k_fix is not None:
            self.register_buffer("kfix", torch.tensor(k_fix, dtype=torch.float32))
            self.train_k=False
            


        init_fraction = min(max(float(init_fraction), 1e-4), 1.0 - 1e-4)
        self.theta = nn.Parameter(torch.logit(torch.tensor(init_fraction, dtype=torch.float32)))

    @property
    def k(self):
        if self.train_k:
            # Relaxed number of active blocks.
            return self.k_max * torch.sigmoid(self.theta)
        return self.kfix

    @property
    def active_width(self):
        # Approximate number of active neurons.
        return self.k * float(self.block_size)

    def gate(self):
        threshold = self.k

        if self.hard_eval and not self.training:
            return (self.j <= threshold).float()

        # Linear transition in block-index space.
        gate = (threshold - self.j + 1.0) / self.tau + 0.5
        return torch.clamp(gate, min=0.0, max=1.0)

    def forward(self, x):
        return F.relu(x) * self.gate()


# -------------------------
# Network
# -------------------------

class LargeWidthRegressionNet(nn.Module):
    def __init__(self, hidden_dim, dataset_size, init_fraction=0.3,
                 tau=10.0, hard_eval=True,b_size=None,k_fix=None):
        super().__init__()
        self.fc1 = nn.Linear(1, hidden_dim)
        self.act = WidthGatedReLU(
            hidden_dim=hidden_dim,
            dataset_size=dataset_size,
            init_fraction=init_fraction,
            tau=tau,
            hard_eval=hard_eval,b_size=b_size,k_fix=k_fix,
        )
        self.fc2 = nn.Linear(hidden_dim, 1)

    def forward(self, x):
        return self.fc2(self.act(self.fc1(x)))


# -------------------------
# Training
# -------------------------

class KMiKa:
    """
    Mini-batch version of the original MiKa training code, with multiple
    independent restarts and best-of-restarts selection.

    loss_mode:
        "bic_loglik": Gaussian/Laplace scale-profiled BIC-style objective.
                      For squared error this uses

                          n * log(batch_SSE / B) + complexity.

                      This is the stochastic analogue of 

                          n * log(full_SSE / n) + complexity.

        "sse":        Scaled mini-batch SSE/SAE objective.
                      For squared error this uses

                          (n / B) * batch_SSE + complexity,

                      which is an unbiased estimate of full_SSE + complexity.

    parameter_penalty:
        "blocks":    k active blocks cost k * log(n). This matches the idea
                      that k is the number of selected log(n)-sized blocks.

        "neurons":   active_width active neurons cost active_width * log(n).
                      This is closer to BIC if each active neuron is counted
                      as one effective degree of freedom.
    """

    def __init__(self, hidden_dim=100_000, batch_size=512, epochs=100,
                 plr=1e-3, tlr=1e-1, bic_weight=1.0, mae_error=False,
                 verbose=False, init_fraction=0.3, tau=10.0,
                 warmup_epochs=10, ramp_epochs=10,
                 loss_mode="bic_loglik", parameter_penalty="blocks",
                 n_restarts=3, base_seed=42,
                 eval_every=2, num_workers=0, hard_eval=True,
                 standardize_x=False, b_size=None,k_fix=None):
        self.hidden_dim = int(hidden_dim)
        self.batch_size = int(batch_size)
        self.epochs = int(epochs)
        self.plr = float(plr)
        self.tlr = float(tlr)
        self.bic_weight = float(bic_weight)
        self.verbose = bool(verbose)
        self.mae_error = bool(mae_error)
        self.init_fraction = float(init_fraction)
        self.tau = float(tau)
        self.warmup_epochs = int(warmup_epochs)
        self.ramp_epochs = int(ramp_epochs)
        self.loss_mode = loss_mode
        self.parameter_penalty = parameter_penalty
        self.n_restarts = int(n_restarts)
        self.base_seed = int(base_seed)
        self.eval_every = eval_every
        self.num_workers = int(num_workers)
        self.hard_eval = bool(hard_eval)
        self.standardize_x = bool(standardize_x)
        self.b_size = b_size
        self.k_fix = k_fix

        if self.loss_mode not in ("bic_loglik", "sse"):
            raise ValueError("loss_mode must be 'bic_loglik' or 'sse'.")
        if self.parameter_penalty not in ("blocks", "neurons"):
            raise ValueError("parameter_penalty must be 'blocks' or 'neurons'.")
        if self.n_restarts < 1:
            raise ValueError("n_restarts must be at least 1.")

        self.best_info_ = None

    def _alpha(self, epoch):
        # alpha is a training schedule only. Model selection always uses
        # full alpha=1 complexity.
        if epoch < self.warmup_epochs:
            return 0.0
        if self.ramp_epochs <= 0:
            return 1.0
        if epoch < self.warmup_epochs + self.ramp_epochs:
            return float(epoch - self.warmup_epochs) / float(self.ramp_epochs)
        return 1.0

    def _complexity_penalty(self, model, log_n, alpha):
        if self.parameter_penalty == "blocks":
            # k blocks, BIC penalty k log(n).
            complexity = model.act.k * log_n
        elif self.parameter_penalty == "neurons":
            # active_width neurons, BIC penalty active_width log(n).
            complexity = model.act.active_width * log_n
        else:
            raise ValueError("parameter_penalty must be 'blocks' or 'neurons'.")

        return float(alpha) * self.bic_weight * complexity

    def _batch_fit_term(self, pred, yb, n):
        B = yb.shape[0]

        if not self.mae_error:
            batch_error_sum = F.mse_loss(pred, yb, reduction="sum")
        else:
            batch_error_sum = torch.sum(torch.abs(pred - yb))

        if self.loss_mode == "bic_loglik":
            # Stochastic version of n * log(full_SSE / n).
            # Using batch_SSE / B estimates full_SSE / n.
            batch_mean_error = batch_error_sum / float(B)
            return float(n) * torch.log(batch_mean_error + 1e-8)

        if self.loss_mode == "sse":
            # Unbiased estimate of full-data SSE/SAE.
            return (float(n) / float(B)) * batch_error_sum

        raise ValueError("loss_mode must be 'bic_loglik' or 'sse'.")

    def _evaluate(self, model, eval_loader, n, device):
        model.eval()
        log_n = math.log(n)
        total_sse = 0.0
        total_sae = 0.0
        preds = []

        with torch.no_grad():
            for xb, yb in eval_loader:
                xb = xb.to(device, non_blocking=True)
                yb = yb.to(device, non_blocking=True)

                pred = model(xb)
                preds.append(pred.cpu())

                if not self.mae_error:
                    total_sse += F.mse_loss(pred, yb, reduction="sum").item()
                else:
                    total_sae += torch.sum(torch.abs(pred - yb)).item()

            pred_all = torch.cat(preds, dim=0)

            if not self.mae_error:
                mean_error = total_sse / float(n)
                full_error = total_sse
            else:
                mean_error = total_sae / float(n)
                full_error = total_sae

            if self.loss_mode == "bic_loglik":
                # Full-dataset BIC fit term. This is equivalent to
                # n*log(full_SSE) up to the dataset-dependent constant -n*log(n).
                fit = float(n) * math.log(mean_error + 1e-8)
            else:
                fit = float(full_error)

            # Selection uses the full BIC penalty, not the warmup/ramp alpha.
            complexity = self._complexity_penalty(model, log_n, alpha=1.0).item()
            criterion = fit + complexity

            gate = model.act.gate()
            active = int((gate > 0).sum().item())
            fully_active = int((gate == 1).sum().item())
            inactive = int((gate == 0).sum().item())
            k = float(model.act.k.item())
            width = float(model.act.active_width.item())

        return {
            "criterion": float(criterion),
            "fit": float(fit),
            "complexity": float(complexity),
            "mean_error": float(mean_error),
            "pred_all": pred_all,
            "k": k,
            "width": width,
            "active": active,
            "fully_active": fully_active,
            "inactive": inactive,
        }

    def _fit_once(self, x_tensor, y_tensor, restart_idx, device):
        restart_seed = self.base_seed + restart_idx
        set_seed(restart_seed)
        best_k=1

        use_cuda = device == "cuda"
        n = len(x_tensor)
        log_n = math.log(n)

        train_dataset = TensorDataset(x_tensor, y_tensor)
        train_loader = DataLoader(
            train_dataset,
            batch_size=self.batch_size,
            shuffle=True,
            drop_last=False,
            pin_memory=use_cuda,
            num_workers=self.num_workers,
        )
        eval_loader = DataLoader(
            train_dataset,
            batch_size=self.batch_size,
            shuffle=False,
            drop_last=False,
            pin_memory=use_cuda,
            num_workers=self.num_workers,
        )

        model = LargeWidthRegressionNet(
            hidden_dim=self.hidden_dim,
            dataset_size=n,
            init_fraction=self.init_fraction,
            tau=self.tau,
            hard_eval=self.hard_eval,
            b_size=self.b_size,
            k_fix = self.k_fix
        ).to(device)

        optimizer = torch.optim.Adam([
            {
                "params": list(model.fc1.parameters()) + list(model.fc2.parameters()),
                "lr": self.plr,
            },
            {
                "params": [model.act.theta],
                "lr": self.tlr,
            },
        ])

        best_criterion = float("inf")
        best_pred = None
        best_info = None

        for epoch in range(self.epochs):
            model.train()
            alpha = self._alpha(epoch)

            for xb, yb in train_loader:
                xb = xb.to(device, non_blocking=True)
                yb = yb.to(device, non_blocking=True)

                optimizer.zero_grad()
                pred = model(xb)

                fit_term = self._batch_fit_term(pred, yb, n)
                complexity = self._complexity_penalty(model, log_n, alpha=alpha)
                loss = fit_term + complexity

                loss.backward()
                optimizer.step()

            should_eval = (
                self.eval_every is not None
                and self.eval_every > 0
                and ((epoch + 1) % self.eval_every == 0 or epoch + 1 == self.epochs)
            )

            if should_eval:
                ev = self._evaluate(model, eval_loader, n, device)

                if ev["criterion"] < best_criterion:
                    best_criterion = ev["criterion"]
                    best_pred = ev["pred_all"].clone()
                    best_info = {
                        "restart": restart_idx,
                        "seed": restart_seed,
                        "epoch": epoch + 1,
                        "criterion": ev["criterion"],
                        "fit": ev["fit"],
                        "complexity": ev["complexity"],
                        "mean_error": ev["mean_error"],
                        "k": ev["k"],
                        "width": ev["width"],
                        "active": ev["active"],
                        "fully_active": ev["fully_active"],
                        "inactive": ev["inactive"],
                    }

                if self.verbose and (epoch + 1) % 100 == 0:
                    print(
                        f"restart {restart_idx+1:2d}/{self.n_restarts:2d} | "
                        f"rows {n:4d} | epoch {epoch+1:4d} | "
                        f"err {ev['mean_error']:.6f} | "
                        f"criterion {ev['criterion']:.6f} | "
                        f"fit {ev['fit']:.6f} | "
                        f"complexity {ev['complexity']:.6f} | "
                        f"k {ev['k']:.4f} | width {ev['width']:.1f} | "
                        f"active {ev['active']} | full {ev['fully_active']} | zero {ev['inactive']}"
                    )

        if best_pred is None:
            ev = self._evaluate(model, eval_loader, n, device)
            best_criterion = ev["criterion"]
            best_pred = ev["pred_all"].clone()
            best_info = {
                "restart": restart_idx,
                "seed": restart_seed,
                "epoch": self.epochs,
                "criterion": ev["criterion"],
                "fit": ev["fit"],
                "complexity": ev["complexity"],
                "mean_error": ev["mean_error"],
                "k": ev["k"],
                "width": ev["width"],
                "active": ev["active"],
                "fully_active": ev["fully_active"],
                "inactive": ev["inactive"],
            }

        del optimizer
        del model
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        return float(best_criterion), best_pred.cpu().clone(), best_info

    def predict_proba(self, x, y, threshold=-float("inf")):
        # threshold is kept for backwards compatibility but is not used.
        del threshold

        device = "cuda" if torch.cuda.is_available() else "cpu"

        x_tensor = torch.tensor(x, dtype=torch.float32).view(-1, 1)
        y_tensor = torch.tensor(y, dtype=torch.float32).view(-1, 1)

        if self.standardize_x:
            x_mean = x_tensor.mean()
            x_std = x_tensor.std() + 1e-8
            x_tensor = (x_tensor - x_mean) / x_std

        best_criterion = float("inf")
        best_pred = None
        best_info = None

        for restart_idx in range(self.n_restarts):
            criterion, pred, info = self._fit_once(
                x_tensor=x_tensor,
                y_tensor=y_tensor,
                restart_idx=restart_idx,
                device=device,
            )

            if criterion < best_criterion:
                best_criterion = criterion
                best_pred = pred.clone()
                best_info = info

        self.best_info_ = best_info

        if self.verbose and best_info is not None:
            print(
                f"selected restart {best_info['restart']+1}/{self.n_restarts} | "
                f"seed {best_info['seed']} | epoch {best_info['epoch']} | "
                f"criterion {best_info['criterion']:.6f} | "
                f"fit {best_info['fit']:.6f} | "
                f"complexity {best_info['complexity']:.6f} | "
                f"err {best_info['mean_error']:.6f} | "
                f"k {best_info['k']:.4f} | width {best_info['width']:.1f}"
            )

        del x_tensor
        del y_tensor
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        return np.round(float(best_criterion), 4), best_pred.cpu().clone(),self.best_info_["k"]
                                                                                        
