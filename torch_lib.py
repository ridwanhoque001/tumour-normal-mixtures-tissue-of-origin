"""PyTorch models and training loops for run 4 (CPU).

All models take raw within-sample ranks (samples x genes, values in (0, 1]) and standardise
internally with training statistics, so attacks and augmentations act on the rank scale.
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as Fn
from scipy.stats import rankdata

torch.set_num_threads(2)


def rank_rows(A):
    return (rankdata(A, axis=1) / A.shape[1]).astype(np.float32)


class MLP(nn.Module):
    def __init__(self, d, K, mu, sd, h=(512, 128), drop=0.2):
        super().__init__()
        self.register_buffer("mu", torch.tensor(mu)); self.register_buffer("sd", torch.tensor(sd))
        self.f = nn.Sequential(nn.Linear(d, h[0]), nn.ReLU(), nn.Dropout(drop),
                               nn.Linear(h[0], h[1]), nn.ReLU(), nn.Dropout(drop), nn.Linear(h[1], K))

    def forward(self, x):
        return self.f((x - self.mu) / self.sd)


class Fusion(nn.Module):
    """Three branches on the same rank input: genes, pathway scores (mean rank of member genes,
    as in singscore) and graph-smoothed ranks (two steps of normalised STRING adjacency, as in SGC)."""

    def __init__(self, d, K, mu, sd, Mpath, Sgraph, stats):
        super().__init__()
        self.register_buffer("mu", torch.tensor(mu)); self.register_buffer("sd", torch.tensor(sd))
        self.register_buffer("Mp", torch.tensor(Mpath)); self.register_buffer("Sg", torch.tensor(Sgraph))
        (pm, ps, gm, gs) = stats
        self.register_buffer("pm", torch.tensor(pm)); self.register_buffer("ps", torch.tensor(ps))
        self.register_buffer("gm", torch.tensor(gm)); self.register_buffer("gs", torch.tensor(gs))
        P = Mpath.shape[1]
        self.bg = nn.Sequential(nn.Linear(d, 256), nn.ReLU(), nn.Dropout(0.2))
        self.bp = nn.Sequential(nn.Linear(P, 128), nn.ReLU(), nn.Dropout(0.2))
        self.bs = nn.Sequential(nn.Linear(d, 256), nn.ReLU(), nn.Dropout(0.2))
        self.head = nn.Sequential(nn.Linear(640, 128), nn.ReLU(), nn.Dropout(0.2), nn.Linear(128, K))

    def forward(self, x):
        zg = (x - self.mu) / self.sd
        zp = (x @ self.Mp - self.pm) / self.ps
        zs = (x @ self.Sg - self.gm) / self.gs
        return self.head(torch.cat([self.bg(zg), self.bp(zp), self.bs(zs)], 1))


def pgd(model, x, y, eps, steps=5):
    xa = x.clone().detach()
    for _ in range(steps):
        xa.requires_grad_(True)
        loss = Fn.cross_entropy(model(xa), y)
        g, = torch.autograd.grad(loss, xa)
        xa = xa.detach() + (2.5 * eps / steps) * g.sign()
        xa = torch.min(torch.max(xa, x - eps), x + eps).clamp(0, 1)
    return xa.detach()


def train(model, Ftr, ytr, Fva, yva, K, seed, mode="plain", eps=0.02, sigma=0.02, mix_alpha=0.4,
          drop_max=0.3, mu=None, admix=None, epochs=60, patience=6, bs=128, lr=1e-3, wd=1e-4, log=None,
          label_smoothing=0.0, mixup_hard=False, lin=None):
    """mode: plain | adv | noise | mixup | robust (gene dropout + PGD) | admix.
    admix = dict(lin=linear tumour profiles aligned with Ftr, pool=linear normal profiles,
                 p=share of each epoch's samples replaced by a mixture, lo/hi = tumour fraction range)."""
    g = torch.Generator().manual_seed(seed); rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=wd)
    Xv = torch.tensor(Fva); Yv = torch.tensor(yva)
    best, bad, state = 1e9, 0, None
    mu_t = torch.tensor(mu) if mu is not None else None
    for ep in range(epochs):
        Fep = Ftr
        if mode == "admix":
            Fep = Ftr.copy()
            pick = np.where(rng.random(len(Ftr)) < admix["p"])[0]
            a = rng.uniform(admix["lo"], admix["hi"], size=len(pick)).astype(np.float32)[:, None]
            nn_ = admix["pool"][rng.integers(0, len(admix["pool"]), size=len(pick))]
            Fep[pick] = rank_rows(a * admix["lin"][pick] + (1 - a) * nn_)
        if mode == "mixup_lin":          # mixup in linear expression space, then re-rank (soft labels)
            partner = rng.permutation(len(Ftr)); lam_all = rng.beta(mix_alpha, mix_alpha, size=len(Ftr)).astype(np.float32)
            Fep = rank_rows(lam_all[:, None] * lin + (1 - lam_all[:, None]) * lin[partner])
            Pt = torch.tensor(partner); Lt = torch.tensor(lam_all)
        X = torch.tensor(Fep); Y = torch.tensor(ytr)
        model.train()
        perm = torch.randperm(len(Y), generator=g)
        for s in range(0, len(Y), bs):
            bi = perm[s:s + bs]; xb, yb = X[bi], Y[bi]
            if mode == "noise":
                xb = (xb + sigma * torch.randn(xb.shape, generator=g)).clamp(0, 1)
            if mode == "robust":
                p = torch.rand(len(xb), 1, generator=g) * drop_max
                m = torch.rand(xb.shape, generator=g) < p
                xb = torch.where(m, mu_t.expand_as(xb), xb)
            if mode in ("adv", "robust"):
                model.eval(); xa = pgd(model, xb, yb, eps); model.train()
                xb = torch.cat([xb, xa]); yb = torch.cat([yb, yb])
            if mode == "mixup" or (mode == "admix" and admix.get("mixup")):
                lam = float(rng.beta(mix_alpha, mix_alpha)); j = torch.randperm(len(xb), generator=g)
                xb2 = lam * xb + (1 - lam) * xb[j]
                out = model(xb2)
                if mixup_hard:
                    loss = Fn.cross_entropy(out, yb if lam >= 0.5 else yb[j])
                else:
                    loss = lam * Fn.cross_entropy(out, yb) + (1 - lam) * Fn.cross_entropy(out, yb[j])
            elif mode == "mixup_lin":
                out = model(xb); lb = Lt[bi]; y2 = Y[Pt[bi]]
                loss = (lb * Fn.cross_entropy(out, yb, reduction="none") + (1 - lb) * Fn.cross_entropy(out, y2, reduction="none")).mean()
            else:
                loss = Fn.cross_entropy(model(xb), yb, label_smoothing=label_smoothing)
            opt.zero_grad(); loss.backward(); opt.step()
        model.eval()
        with torch.no_grad():
            vl = float(Fn.cross_entropy(model(Xv), Yv))
        if vl < best - 1e-4:
            best, bad = vl, 0; state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    model.load_state_dict(state); model.eval()
    if log:
        log(f"   trained {mode} in {ep + 1} epochs, val loss {best:.3f}")
    return model


@torch.no_grad()
def logits(model, F, bs=2048):
    model.eval()
    return np.vstack([model(torch.tensor(F[s:s + bs])).numpy() for s in range(0, len(F), bs)])


def softmax(L, T=1.0):
    Z = L / T; Z = Z - Z.max(1, keepdims=True); P = np.exp(Z); return P / P.sum(1, keepdims=True)


def fit_temperature(L, y):
    Lt = torch.tensor(L); yt = torch.tensor(y); logT = torch.zeros(1, requires_grad=True)
    opt = torch.optim.LBFGS([logT], lr=0.1, max_iter=100)

    def closure():
        opt.zero_grad(); loss = Fn.cross_entropy(Lt / logT.exp(), yt); loss.backward(); return loss
    opt.step(closure)
    return float(logT.detach().exp())
