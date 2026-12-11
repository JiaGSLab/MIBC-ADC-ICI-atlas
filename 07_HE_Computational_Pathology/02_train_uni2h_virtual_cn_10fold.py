#!/usr/bin/env python3
# ==============================================================================
# 02_train_uni2h_virtual_cn_10fold.py
# Routine H&E 20x virtual cellular-neighbourhood branch (UNI2-h ViT-H/14,
# embed_dim=1536, depth=24, num_heads=24, SwiGLUPacked, reg_tokens=8):
#   1) Patient-level 10-fold CV inside the 39-patient discovery cohort with
#      zero clinical outcome supervision (only registered serial 18-plex labels)
#   2) Fine-tunes final 2 Transformer blocks + LayerNorm with L2-SP (lambda=0.05)
#   3) Detrusor-downweighted slide pooling: w_i = (1 - p_CN4_SMA)^2 (Methods Eq. 5)
#   4) Complete-case unit-normalised cross-covariance projection onto the 12
#      prespecified discovery-cohort spatial targets (FIG6_TOP12; zero bulk-
#      abundance controls, zero temporal validation exposure, no NaN imputation)
#   5) Loads each fold checkpoint once for blind inference on temporal validation
#      (n = 13), post-treatment (n = 34), and external TCGA-BLCA (n = 79) slides
# Manuscript mapping: Fig. 7a-b,g-i
# ==============================================================================

import os
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from torchvision import transforms
from PIL import Image
import timm
from sklearn.model_selection import KFold

# ==============================================================================
# 1. Paths and hyperparameters
# ==============================================================================
TILE_ROOT      = "data/HE_WSI/tiles_20x_macenko"
TILE_LABEL_CSV = "data/HE_WSI/discovery39_serial_mIHC_tile_labels.csv"
SLIDE_META_CSV = "data/HE_WSI/all_slides_manifest.csv"
SLIDE_GT_CSV   = "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
UNI2H_CKPT     = "pretrained/UNI2-h/pytorch_model.bin"
OUT_DIR        = "results/07_HE_Pathology/02_uni2h_virtual_cn"

# 12 prespecified discovery-cohort spatial targets (FIG6_TOP12; derived solely
# from Module 06 discovery spatial proteomics, excluding all bulk-abundance
# controls and with zero exposure to temporal validation slides or outcomes).
PRESPECIFIED_DISCOVERY_TOP12 = [
    ("Vasc_CD20TLS_vs_M1_log2",            +1.0),
    ("CN7_PanCK_Near100um_CN1_HER2_Frac",  +1.0),
    ("Tile_HER2_Vasc_CoLoc_frac",          +1.0),
    ("CN_VascImm_vs_M1_log2",              +1.0),
    ("CN_VascImm_vs_M1CAF_log2",           +1.0),
    ("CN5_Vasc_vs_CN4_SMA_log2",           +1.0),
    ("Vasc_Near50um_M1_Frac",              -1.0),
    ("CN1_HER2_Near100um_CN3_M1_Frac",     -1.0),
    ("CN9_Bcell_vs_CN3_M1_log2",           +1.0),
    ("CN1_HER2_Near100um_CN5_Vasc_Frac",   +1.0),
    ("CD8_Near50um_Vasc_Frac",             +1.0),
    ("Tile_CN5_Vasc_rich_frac",            +1.0),
]

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(os.path.join(OUT_DIR, "checkpoints"), exist_ok=True)

SEED        = 42
N_FOLDS     = 10
EPOCHS      = 6
BATCH_SIZE  = 64
LR          = 1e-4
L2SP_LAMBDA = 0.05
EMBED_DIM   = 1536
DEVICE      = torch.device("cuda" if torch.cuda.is_available() else "cpu")

CN_COLS   = [f"CN{k}" for k in range(1, 11)]
LIN_COLS  = [f"lin_{i}" for i in range(1, 13)]
GRAD_COLS = ["tile_HER2_grad", "tile_perivasc_B_Mac_grad"]
TARGET_24 = CN_COLS + LIN_COLS + GRAD_COLS

torch.manual_seed(SEED)
np.random.seed(SEED)

# ==============================================================================
# 2. Dataset & exact UNI2-h ViT-H/14 architecture (unfreezing last 2 blocks)
# ==============================================================================
img_tf = transforms.Compose([
    transforms.Resize((224, 224)),
    transforms.ToTensor(),
    transforms.Normalize(mean=(0.485, 0.456, 0.406), std=(0.229, 0.224, 0.225)),
])


class TileDataset(Dataset):
    def __init__(self, df: pd.DataFrame, has_labels: bool = True):
        self.paths = df["tile_path"].to_numpy()
        self.has_labels = has_labels
        self.y = df[TARGET_24].to_numpy(dtype=np.float32) if has_labels else None

    def __len__(self):
        return len(self.paths)

    def __getitem__(self, idx):
        img = Image.open(os.path.join(TILE_ROOT, self.paths[idx])).convert("RGB")
        x = img_tf(img)
        if self.has_labels:
            return x, torch.from_numpy(self.y[idx])
        return x


class UNI2hSpatialDistiller(nn.Module):
    """Exact MahmoodLab UNI2-h backbone (ViT-H/14, 1536-dim, SwiGLU, 8 reg tokens)."""
    def __init__(self, ckpt_path: str):
        super().__init__()
        timm_kwargs = {
            "img_size": 224,
            "patch_size": 14,
            "depth": 24,
            "num_heads": 24,
            "init_values": 1e-5,
            "embed_dim": EMBED_DIM,
            "mlp_ratio": 2.66667 * 2,
            "num_classes": 0,
            "no_embed_class": True,
            "mlp_layer": timm.layers.SwiGLUPacked,
            "act_layer": torch.nn.SiLU,
            "reg_tokens": 8,
            "dynamic_img_size": True,
        }
        self.backbone = timm.create_model("vit_giant_patch14_224", pretrained=False, **timm_kwargs)
        if os.path.exists(ckpt_path):
            state = torch.load(ckpt_path, map_location="cpu", weights_only=True)
            self.backbone.load_state_dict(state, strict=True)

        # Freeze entire backbone except the last 2 Transformer blocks and final LayerNorm
        for p in self.backbone.parameters():
            p.requires_grad = False
        for blk in self.backbone.blocks[-2:]:
            for p in blk.parameters():
                p.requires_grad = True
        for p in self.backbone.norm.parameters():
            p.requires_grad = True

        self.head_cn = nn.Linear(EMBED_DIM, 10)
        self.head_lin = nn.Linear(EMBED_DIM, 12)
        self.head_grad = nn.Linear(EMBED_DIM, 2)

    def forward(self, x):
        emb = self.backbone(x)
        cn_prob = torch.softmax(self.head_cn(emb), dim=-1)
        lin_prob = torch.softmax(self.head_lin(emb), dim=-1)
        grad_val = self.head_grad(emb)
        return emb, cn_prob, lin_prob, grad_val


def l2sp_penalty(model: nn.Module, init_params: dict):
    """L2-SP regularisation anchoring fine-tuned blocks to pretrained UNI2-h weights."""
    reg = torch.tensor(0.0, device=DEVICE)
    for name, p in model.backbone.named_parameters():
        if p.requires_grad and name in init_params:
            reg = reg + torch.sum((p - init_params[name]) ** 2)
    return 0.5 * L2SP_LAMBDA * reg


# ==============================================================================
# 3. Detrusor-downweighted slide pooling: w_i = (1 - p_CN4_SMA)^2 (Methods Eq. 5)
# ==============================================================================
@torch.no_grad()
def extract_slide_embedding(model: nn.Module, tile_df: pd.DataFrame):
    """Run forward inference on all 20x tiles of a slide and pool via (1 - p_CN4)^2."""
    model.eval()
    loader = DataLoader(TileDataset(tile_df, has_labels=False),
                        batch_size=BATCH_SIZE, shuffle=False, num_workers=4)
    embs, cns = [], []
    for xb in loader:
        eb, cp, _, _ = model(xb.to(DEVICE))
        embs.append(eb.cpu().numpy())
        cns.append(cp.cpu().numpy())

    E = np.vstack(embs)
    P_cn = np.vstack(cns)
    p_sma = P_cn[:, 3]  # CN4 = aSMA+ stromal/detrusor neighbourhood
    w = np.square(1.0 - np.clip(p_sma, 0.0, 1.0))
    w_norm = w / (np.sum(w) + 1e-8)

    slide_emb = np.sum(E * w_norm[:, None], axis=0)
    slide_vcn = np.mean(P_cn, axis=0)
    return slide_emb, slide_vcn, p_sma


def save_tile_psma(slide_id: str, tile_df: pd.DataFrame, p_sma: np.ndarray) -> None:
    """Export tile_id-indexed p_SMA table cleanly matching Module 07 script 03."""
    tid = tile_df["tile_id"].to_numpy() if "tile_id" in tile_df.columns else np.arange(len(p_sma))
    pd.DataFrame({"tile_id": tid, "p_SMA": p_sma.astype(np.float32)}).to_csv(
        os.path.join(OUT_DIR, f"{slide_id}_tile_pSMA.csv"), index=False
    )


# ==============================================================================
# 4. Patient-level 10-fold CV training (n = 39 discovery) & blind ensemble inference
#    Wrapped inside main() + __main__ guard for safe DataLoader multiprocessing
#    under Windows/macOS spawn contexts.
# ==============================================================================
def main():
    tiles_disc = pd.read_csv(TILE_LABEL_CSV)
    manifest = pd.read_csv(SLIDE_META_CSV)
    gt_df = pd.read_csv(SLIDE_GT_CSV).set_index("slide_id")
    top12_cols = [col for col, _ in PRESPECIFIED_DISCOVERY_TOP12]
    top12_dirs = np.array([sgn for _, sgn in PRESPECIFIED_DISCOVERY_TOP12], dtype=np.float64)

    disc_pts = sorted(tiles_disc["patient_id"].unique())
    kf = KFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)

    oof_scores = {}
    fold_models_info = []

    for fold, (tr_i, va_i) in enumerate(kf.split(disc_pts)):
        tr_pts = {disc_pts[k] for k in tr_i}
        va_pts = {disc_pts[k] for k in va_i}
        print(f"\n========== Fold {fold + 1}/{N_FOLDS} (train={len(tr_pts)}, val={len(va_pts)} patients) ==========")

        tr_tiles = tiles_disc[tiles_disc["patient_id"].isin(tr_pts)].reset_index(drop=True)
        tr_loader = DataLoader(TileDataset(tr_tiles, has_labels=True),
                               batch_size=BATCH_SIZE, shuffle=True, num_workers=4, drop_last=True)

        model = UNI2hSpatialDistiller(UNI2H_CKPT).to(DEVICE)
        init_backbone = {n: p.detach().clone() for n, p in model.backbone.named_parameters() if p.requires_grad}
        opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=LR, weight_decay=0.0)
        mse = nn.MSELoss()

        for ep in range(EPOCHS):
            model.train()
            ep_loss = 0.0
            for xb, yb in tr_loader:
                xb, yb = xb.to(DEVICE), yb.to(DEVICE)
                _, cn_p, lin_p, gr_p = model(xb)
                loss_cn = -torch.mean(torch.sum(yb[:, :10] * torch.log(cn_p + 1e-7), dim=-1))
                loss_lin = -torch.mean(torch.sum(yb[:, 10:22] * torch.log(lin_p + 1e-7), dim=-1))
                loss_grad = mse(gr_p, yb[:, 22:24])
                loss = loss_cn + loss_lin + loss_grad + l2sp_penalty(model, init_backbone)

                opt.zero_grad()
                loss.backward()
                opt.step()
                ep_loss += loss.item()
            print(f"  Epoch {ep + 1}/{EPOCHS} | loss = {ep_loss / len(tr_loader):.4f}")

        ckpt_fp = os.path.join(OUT_DIR, "checkpoints", f"uni2h_ft2_fold{fold}.pt")
        torch.save(model.state_dict(), ckpt_fp)

        # Complete-case unit-normalised cross-covariance projection (no NaN mean-imputation)
        tr_sids = sorted(tiles_disc.loc[tiles_disc["patient_id"].isin(tr_pts), "slide_id"].unique())
        X_tr, Y_tr = [], []
        for sid in tr_sids:
            if sid not in gt_df.index:
                continue
            emb, _, _ = extract_slide_embedding(model, tiles_disc[tiles_disc["slide_id"] == sid])
            X_tr.append(emb)
            Y_tr.append(gt_df.loc[sid, top12_cols].to_numpy(dtype=np.float64))

        X_tr = np.vstack(X_tr)
        Y_tr = np.vstack(Y_tr)
        x_mu, x_sd = X_tr.mean(axis=0), X_tr.std(axis=0, ddof=1) + 1e-6
        Xz_tr = (X_tr - x_mu) / x_sd

        W_proj = np.zeros((EMBED_DIM, len(top12_cols)), dtype=np.float64)
        for j in range(len(top12_cols)):
            ok = ~np.isnan(Y_tr[:, j])
            if ok.sum() < 5:
                continue
            yj = Y_tr[ok, j]
            yz = (yj - yj.mean()) / (yj.std(ddof=1) + 1e-6)
            cov_j = (Xz_tr[ok].T @ yz) / float(ok.sum())
            W_proj[:, j] = cov_j / (np.linalg.norm(cov_j) + 1e-8)

        pred_tr_12 = Xz_tr @ W_proj
        tr_score = np.mean(pred_tr_12 * top12_dirs[None, :], axis=1)
        sc_mu, sc_sd = float(tr_score.mean()), float(tr_score.std(ddof=1)) + 1e-6

        fold_models_info.append({
            "fold": fold, "ckpt": ckpt_fp, "x_mu": x_mu, "x_sd": x_sd,
            "W_proj": W_proj, "sc_mu": sc_mu, "sc_sd": sc_sd,
        })

        # Out-of-fold predictions for held-out discovery patients
        va_sids = sorted(tiles_disc.loc[tiles_disc["patient_id"].isin(va_pts), "slide_id"].unique())
        for sid in va_sids:
            sub_t = tiles_disc[tiles_disc["slide_id"] == sid]
            emb, vcn, p_sma = extract_slide_embedding(model, sub_t)
            p12 = ((emb - x_mu) / x_sd) @ W_proj
            raw_s = float(np.mean(p12 * top12_dirs))
            oof_scores[sid] = {
                "slide_id": sid, "cv10_fold": fold,
                "virtual_cn_score": (raw_s - sc_mu) / sc_sd,
                **{f"vCN{k + 1}": float(vcn[k]) for k in range(10)},
            }
            save_tile_psma(sid, sub_t, p_sma)

    # 5. Blind 10-fold ensemble inference (loads each fold checkpoint ONCE)
    holdout_manifest = manifest[manifest["split"].isin(["Validation", "PostTx", "TCGA_BLCA"])].reset_index(drop=True)
    slide_ids = holdout_manifest["slide_id"].tolist()
    slide_splits = holdout_manifest["split"].tolist()
    slide_tile_dfs = {row["slide_id"]: pd.read_csv(row["tile_index_csv"]) for _, row in holdout_manifest.iterrows()}

    accum_scores = {sid: [] for sid in slide_ids}
    accum_vcns = {sid: [] for sid in slide_ids}
    accum_psmas = {sid: [] for sid in slide_ids}

    model_inf = UNI2hSpatialDistiller(UNI2H_CKPT).to(DEVICE)
    for fm in fold_models_info:
        print(f"Running blind holdout inference with fold {fm['fold'] + 1}/{N_FOLDS} checkpoint...")
        model_inf.load_state_dict(torch.load(fm["ckpt"], map_location=DEVICE, weights_only=True))
        model_inf.eval()
        for sid in slide_ids:
            emb, vcn, p_sma = extract_slide_embedding(model_inf, slide_tile_dfs[sid])
            p12 = ((emb - fm["x_mu"]) / fm["x_sd"]) @ fm["W_proj"]
            raw_s = float(np.mean(p12 * top12_dirs))
            accum_scores[sid].append((raw_s - fm["sc_mu"]) / fm["sc_sd"])
            accum_vcns[sid].append(vcn)
            accum_psmas[sid].append(p_sma)

    holdout_rows = []
    for sid, sp in zip(slide_ids, slide_splits):
        mean_vcn = np.mean(accum_vcns[sid], axis=0)
        mean_psma = np.mean(accum_psmas[sid], axis=0)
        save_tile_psma(sid, slide_tile_dfs[sid], mean_psma)
        holdout_rows.append({
            "slide_id": sid, "split": sp, "cv10_fold": -1,
            "virtual_cn_score": float(np.mean(accum_scores[sid])),
            **{f"vCN{k + 1}": float(mean_vcn[k]) for k in range(10)},
        })

    df_oof = pd.DataFrame(list(oof_scores.values()))
    df_oof["split"] = "Discovery_OOF"
    df_all_vcn = pd.concat([df_oof, pd.DataFrame(holdout_rows)], ignore_index=True)
    df_all_vcn.to_csv(os.path.join(OUT_DIR, "all_slides_virtual_cn_scores.csv"), index=False)
    print(f"Completed 10-fold UNI2-h virtual-CN distillation and blind inference across {len(df_all_vcn)} slides.")


if __name__ == "__main__":
    main()
