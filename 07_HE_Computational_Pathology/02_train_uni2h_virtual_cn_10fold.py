#!/usr/bin/env python3
# ============================================================
# 02_train_uni2h_virtual_cn_10fold.py
# 常规 H&E 20x 虚拟细胞邻域分支 (UNI2-h 后两层 Transformer 微调 + L2-SP 权重衰减 0.05)
# 1) 患者级 10 折交叉验证 (嵌套于 39 例发现队列内，完全不使用任何临床疗效/生存标签)
# 2) 13 例独立时间验证队列与 79 例外部 TCGA-BLCA 切片全程盲测保留 (零训练暴露)
# 3) Macenko 染色归一化 (20x, 112.7-µm 视野, 0.503 µm/px) -> 预测 10 CN + 12 谱系 + HER2/血管旁梯度
# 4) 平滑肌降权聚合 (1 - p_CN4_SMA)^2 -> 折内标准化 + 单位归一化互协方差线性投影至 12 个空间靶点
# 对应论文: Results 7, Fig. 7a–b,g–i
# Author: Wenhui Chen
# ============================================================

import os
import copy
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from torchvision import transforms
from PIL import Image
import timm
from sklearn.model_selection import KFold

# ==========================================
# 1. 配置路径与核心超参数
# ==========================================
TILE_ROOT      = "data/HE_WSI/tiles_20x_macenko"          # 预先按 20x (112.7 µm, 0.503 µm/px) 切块并做 Macenko 归一化
TILE_LABEL_CSV = "data/HE_WSI/discovery39_serial_mIHC_tile_labels.csv"  # 共配准的连续切片 18-plex 块级标签
SLIDE_META_CSV = "data/HE_WSI/all_slides_manifest.csv"    # 含 Discovery (39), Validation (13), PostTx (34), TCGA (79)
SHAPLEY_TOP12  = "results/07_HE_Pathology/01_shapley_ranking/exact_shapley_14features_2to14.csv"
SLIDE_GT_CSV   = "results/06_mIHC/05_topology_and_prognosis/all50_qc_18plex_14features.csv"
UNI2H_CKPT     = "pretrained/UNI2-h/pytorch_model.bin"
OUT_DIR        = "results/07_HE_Pathology/02_uni2h_virtual_cn"

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(os.path.join(OUT_DIR, "checkpoints"), exist_ok=True)

SEED           = 42
N_FOLDS        = 10       # 患者级 10 折交叉验证
EPOCHS         = 6
BATCH_SIZE     = 64
LR             = 1e-4
L2SP_LAMBDA    = 0.05     # L2-SP 权重衰减: 锚定至 UNI2-h 预训练权重防止小队列过拟合
EMBED_DIM      = 1536     # UNI2-h 输出特征维度
DEVICE         = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# 监督学习的配准 18-plex 块级多任务目标: 10 CN + 12 谱系比例 + HER2 强度 + 血管旁 B/Mac 梯度 (共 24 维，零结局标签)
CN_COLS   = [f"CN{k}" for k in range(1, 11)]
LIN_COLS  = [f"lin_{i}" for i in range(1, 13)]
GRAD_COLS = ["tile_HER2_grad", "tile_perivasc_B_Mac_grad"]
TARGET_24 = CN_COLS + LIN_COLS + GRAD_COLS

torch.manual_seed(SEED)
np.random.seed(SEED)


# ==========================================
# 2. 数据集与 UNI2-h 模型定义 (仅解冻最后 2 个 Transformer Block + LayerNorm)
# ==========================================
img_tf = transforms.Compose([
    transforms.Resize((224, 224)),
    transforms.ToTensor(),
    transforms.Normalize(mean=(0.485, 0.456, 0.406), std=(0.229, 0.224, 0.225)),
])


class TileDataset(Dataset):
    def __init__(self, df, has_labels=True):
        self.paths = df["tile_path"].values
        self.has_labels = has_labels
        self.y = df[TARGET_24].values.astype(np.float32) if has_labels else None

    def __len__(self):
        return len(self.paths)

    def __getitem__(self, idx):
        img = Image.open(os.path.join(TILE_ROOT, self.paths[idx])).convert("RGB")
        x = img_tf(img)
        if self.has_labels:
            return x, torch.from_numpy(self.y[idx])
        return x


class UNI2hSpatialDistiller(nn.Module):
    """基于预训练 UNI2-h (ViT-H/14, 1,536 维)，仅微调末尾 2 个 Transformer 块及最终归一化层。"""
    def __init__(self, ckpt_path):
        super().__init__()
        self.backbone = timm.create_model(
            "vit_giant_patch14_224", img_size=224, patch_size=14,
            init_values=1e-5, num_classes=0, dynamic_img_size=True
        )
        if os.path.exists(ckpt_path):
            state = torch.load(ckpt_path, map_location="cpu")
            self.backbone.load_state_dict(state, strict=False)

        # 冻结全部骨干参数，仅解冻最后 2 个 Transformer 块和最终 LayerNorm
        for p in self.backbone.parameters():
            p.requires_grad = False
        for blk in self.backbone.blocks[-2:]:
            for p in blk.parameters():
                p.requires_grad = True
        for p in self.backbone.norm.parameters():
            p.requires_grad = True

        # 多任务线性预测头 (CN1–CN10 + 12 谱系 + 2 连续空间梯度)
        self.head_cn   = nn.Linear(EMBED_DIM, 10)
        self.head_lin  = nn.Linear(EMBED_DIM, 12)
        self.head_grad = nn.Linear(EMBED_DIM, 2)

    def forward(self, x):
        emb = self.backbone(x)
        cn_prob  = torch.softmax(self.head_cn(emb), dim=-1)
        lin_prob = torch.softmax(self.head_lin(emb), dim=-1)
        grad_val = self.head_grad(emb)
        return emb, cn_prob, lin_prob, grad_val


def l2sp_penalty(model, init_params):
    """计算解冻 Transformer 块参数相对 UNI2-h 原始权重的 L2-SP 偏离惩罚。"""
    reg = 0.0
    for name, p in model.backbone.named_parameters():
        if p.requires_grad and name in init_params:
            reg = reg + torch.sum((p - init_params[name]) ** 2)
    return 0.5 * L2SP_LAMBDA * reg


# ==========================================
# 3. 切片级平滑肌降权聚合: 权重 w_i = (1 - p_CN4_SMA)^2
# ==========================================
@torch.no_grad()
def extract_slide_embedding(model, tile_df):
    """对单张切片所有 20x 图像块前向推理，并按 (1 - p_CN4_SMA)^2 加权汇聚 1,536 维表征与虚拟 CN 份额。"""
    model.eval()
    loader = DataLoader(TileDataset(tile_df, has_labels=False),
                        batch_size=BATCH_SIZE, shuffle=False, num_workers=4)
    embs, cns = [], []
    for xb in loader:
        eb, cp, _, _ = model(xb.to(DEVICE))
        embs.append(eb.cpu().numpy())
        cns.append(cp.cpu().numpy())

    E = np.vstack(embs)          # [N_tiles, 1536]
    P_cn = np.vstack(cns)        # [N_tiles, 10]
    p_sma = P_cn[:, 3]           # CN4 对应 aSMA+ 肌层/平滑肌邻域
    w = np.square(1.0 - np.clip(p_sma, 0.0, 1.0))
    w_norm = w / (np.sum(w) + 1e-8)

    slide_emb = np.sum(E * w_norm[:, None], axis=0)
    slide_vcn = np.mean(P_cn, axis=0)  # 切片级虚拟 CN1–CN10 份额 (供治疗前后监测使用)
    return slide_emb, slide_vcn, p_sma


# ==========================================
# 4. 患者级 10 折训练 (39 例发现队列) + 单位归一化互协方差投影至 12 个空间靶点
# ==========================================
tiles_disc = pd.read_csv(TILE_LABEL_CSV)
manifest   = pd.read_csv(SLIDE_META_CSV)
gt_df      = pd.read_csv(SLIDE_GT_CSV).set_index("slide_id")
top12_df   = pd.read_csv(SHAPLEY_TOP12)
top12_cols = top12_df.loc[top12_df["selected_top12_for_HE"], "feature"].tolist()
top12_dirs = top12_df.loc[top12_df["selected_top12_for_HE"], "direction"].values

disc_pts = sorted(tiles_disc["patient_id"].unique())
kf = KFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)

oof_scores = {}
fold_models_info = []

for fold, (tr_i, va_i) in enumerate(kf.split(disc_pts)):
    tr_pts = set(disc_pts[k] for k in tr_i)
    va_pts = set(disc_pts[k] for k in va_i)
    print(f"\n========== Fold {fold + 1}/{N_FOLDS} (训练患者={len(tr_pts)}, 验证患者={len(va_pts)}) ==========")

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
            # 多任务损失: 10 CN 分布 + 12 谱系分布 + 2 空间连续梯度 + L2-SP 正则化
            loss_cn   = -torch.mean(torch.sum(yb[:, :10] * torch.log(cn_p + 1e-7), dim=-1))
            loss_lin  = -torch.mean(torch.sum(yb[:, 10:22] * torch.log(lin_p + 1e-7), dim=-1))
            loss_grad = mse(gr_p, yb[:, 22:24])
            loss = loss_cn + loss_lin + loss_grad + l2sp_penalty(model, init_backbone)

            opt.zero_grad()
            loss.backward()
            opt.step()
            ep_loss += loss.item()
        print(f"  Epoch {ep + 1}/{EPOCHS} | loss = {ep_loss / len(tr_loader):.4f}")

    # 保存本折权重
    ckpt_fp = os.path.join(OUT_DIR, "checkpoints", f"uni2h_ft2_fold{fold}.pt")
    torch.save(model.state_dict(), ckpt_fp)

    # 提取训练集切片嵌入，计算折内标准化 + 单位归一化互协方差线性投影 (无矩阵求逆、无结局超参)
    tr_sids = sorted(tiles_disc.loc[tiles_disc["patient_id"].isin(tr_pts), "slide_id"].unique())
    X_tr, Y_tr = [], []
    for sid in tr_sids:
        if sid not in gt_df.index:
            continue
        emb, _, _ = extract_slide_embedding(model, tiles_disc[tiles_disc["slide_id"] == sid])
        X_tr.append(emb)
        Y_tr.append(gt_df.loc[sid, top12_cols].values.astype(np.float64))

    X_tr = np.vstack(X_tr)
    Y_tr = np.vstack(Y_tr)
    x_mu, x_sd = X_tr.mean(axis=0), X_tr.std(axis=0) + 1e-6
    y_mu, y_sd = np.nanmean(Y_tr, axis=0), np.nanstd(Y_tr, axis=0) + 1e-6
    Xz_tr = (X_tr - x_mu) / x_sd
    Yz_tr = np.nan_to_num((Y_tr - y_mu) / y_sd, nan=0.0)

    # 单位归一化互协方差投影矩阵 W_proj: [1536, 12]
    cov_xy = (Xz_tr.T @ Yz_tr) / float(len(Xz_tr))
    W_proj = cov_xy / (np.linalg.norm(cov_xy, axis=0, keepdims=True) + 1e-8)

    # 训练集折内 12 靶点综合预测得分的标准化基准
    pred_tr_12 = Xz_tr @ W_proj
    tr_score   = np.mean(pred_tr_12 * top12_dirs[None, :], axis=1)
    sc_mu, sc_sd = tr_score.mean(), tr_score.std() + 1e-6

    fold_models_info.append({
        "ckpt": ckpt_fp, "x_mu": x_mu, "x_sd": x_sd,
        "W_proj": W_proj, "sc_mu": sc_mu, "sc_sd": sc_sd
    })

    # 对本折留出发现患者做 OOF 预测 (零泄漏)
    va_sids = sorted(tiles_disc.loc[tiles_disc["patient_id"].isin(va_pts), "slide_id"].unique())
    for sid in va_sids:
        sub_t = tiles_disc[tiles_disc["slide_id"] == sid]
        emb, vcn, p_sma = extract_slide_embedding(model, sub_t)
        p12 = ((emb - x_mu) / x_sd) @ W_proj
        raw_s = float(np.mean(p12 * top12_dirs))
        oof_scores[sid] = {
            "slide_id": sid, "virtual_cn_score": (raw_s - sc_mu) / sc_sd,
            **{f"vCN{k+1}": float(vcn[k]) for k in range(10)}
        }
        # 同步保存每张切片块级 p_SMA，供下一步 CellViT 屏蔽平滑肌块 (p_SMA >= 0.35) 使用
        np.save(os.path.join(OUT_DIR, f"{sid}_tile_pSMA.npy"), p_sma.astype(np.float32))


# ==========================================
# 5. 冻结 10 折集成，零微调前推至独立验证 (13)、治疗后 (34) 及外部 TCGA-BLCA (79)
# ==========================================
holdout_manifest = manifest[manifest["split"].isin(["Validation", "PostTx", "TCGA_BLCA"])]
holdout_rows = []

for _, row in holdout_manifest.iterrows():
    sid = row["slide_id"]
    tile_index_csv = row["tile_index_csv"]
    tdf = pd.read_csv(tile_index_csv)

    fold_scores, fold_vcns, fold_psmas = [], [], []
    for fm in fold_models_info:
        model = UNI2hSpatialDistiller(UNI2H_CKPT).to(DEVICE)
        model.load_state_dict(torch.load(fm["ckpt"], map_location=DEVICE))
        emb, vcn, p_sma = extract_slide_embedding(model, tdf)
        p12 = ((emb - fm["x_mu"]) / fm["x_sd"]) @ fm["W_proj"]
        raw_s = float(np.mean(p12 * top12_dirs))
        fold_scores.append((raw_s - fm["sc_mu"]) / fm["sc_sd"])
        fold_vcns.append(vcn)
        fold_psmas.append(p_sma)

    mean_vcn  = np.mean(fold_vcns, axis=0)
    mean_psma = np.mean(fold_psmas, axis=0)
    np.save(os.path.join(OUT_DIR, f"{sid}_tile_pSMA.npy"), mean_psma.astype(np.float32))

    holdout_rows.append({
        "slide_id": sid, "split": row["split"],
        "virtual_cn_score": float(np.mean(fold_scores)),
        **{f"vCN{k+1}": float(mean_vcn[k]) for k in range(10)}
    })

df_oof = pd.DataFrame(list(oof_scores.values()))
df_oof["split"] = "Discovery_OOF"
df_all_vcn = pd.concat([df_oof, pd.DataFrame(holdout_rows)], ignore_index=True)
df_all_vcn.to_csv(os.path.join(OUT_DIR, "all_slides_virtual_cn_scores.csv"), index=False)
print(f"UNI2-h 20x 虚拟邻域分支 10 折交叉验证与盲测推理全部完成! 总切片数 = {len(df_all_vcn)}")
