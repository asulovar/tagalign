#!/usr/bin/env python3
"""
TagAlign v3.2 (Wave 6A) — Targeted Read-Set Specialist (`TagReadSetNet` + `TagPolisher2D`).

Operates on zero-copy memory-mapped `(N, 40, 65, 12)` `int8` read-stack tensors produced by
`tagalign pileup2d` ONLY on the ~8% hard candidate sites (indels, homopolymers >= 6 bp,
segmental duplications, and ambiguous 1D calls) routed from fast `TagPolisher1D v3.2`.

Addresses DeepVariant's 2D Inception-v3 weakness from first principles via `--arch readset`
(`TagReadSetNet`):
  1. Native 1D dilated convolutions strictly along each read's 65-bp genomic axis (never
     blurring unrelated adjacent read rows with 2D spatial filters).
  2. Exact hard masking of empty padding rows (`|strand| > 0.5`) with GroupNorm/LayerNorm
     (zero BatchNorm padding drift, zero wasted signal whether depth is 12x, 30x, 50x, or 100x).
  3. Permutation-invariant cross-read axial context sharing & masked attention pooling
     separately over HP1, HP2, and ALL reads, followed by a 65-bp dilated 1D SE-ResNet + BiGRU.

Also retains `--arch conv2d` (`TagPolisher2D`) for controlled H100 autoresearch head-to-head
comparison on `HG002 chr20` dev. Both share the exact 10-class genotype taxonomy of
`TagPolisher1D` so 1D+specialist fusion works seamlessly via `Polisher2DSession`.
"""

from __future__ import annotations

import argparse
import copy
import json
import time
from pathlib import Path

import numpy as np

from train_wave3b_polisher import CLASS_NAMES, compute_metrics


def load_pileup2d_prefix(prefix: str):
    """Memory-map `<prefix>.x2d.i8` and optional `<prefix>.y2d.u8` via `<prefix>.meta.json`."""
    meta = json.loads(Path(f"{prefix}.meta.json").read_text())
    n, max_r, win, ch = meta["shape"]
    scale = float(meta.get("scale", 100.0))
    x = np.memmap(f"{prefix}.x2d.i8", dtype=np.int8, mode="r", shape=(n, max_r, win, ch))
    y = None
    if meta.get("has_labels") and Path(f"{prefix}.y2d.u8").exists():
        y = np.memmap(f"{prefix}.y2d.u8", dtype=np.uint8, mode="r", shape=(n, 4))
    return x, y, meta, scale


def build_2d_model_classes():
    import torch
    import torch.nn as nn
    import torch.nn.functional as F

    class SEBlock2D(nn.Module):
        def __init__(self, channels: int, reduction: int = 8):
            super().__init__()
            hid = max(channels // reduction, 16)
            self.fc = nn.Sequential(
                nn.Linear(channels, hid),
                nn.SiLU(inplace=True),
                nn.Linear(hid, channels),
                nn.Sigmoid(),
            )

        def forward(self, x):
            w = x.mean(dim=(2, 3))
            w = self.fc(w).unsqueeze(-1).unsqueeze(-1)
            return x * w

    class SEResBlock2D(nn.Module):
        def __init__(self, in_ch: int, out_ch: int, stride: tuple[int, int] = (1, 1), dropout: float = 0.06):
            super().__init__()
            self.conv1 = nn.Conv2d(in_ch, out_ch, kernel_size=3, stride=stride, padding=1, bias=False)
            self.bn1 = nn.BatchNorm2d(out_ch)
            self.conv2 = nn.Conv2d(out_ch, out_ch, kernel_size=3, stride=1, padding=1, bias=False)
            self.bn2 = nn.BatchNorm2d(out_ch)
            self.se = SEBlock2D(out_ch)
            self.drop = nn.Dropout2d(dropout)
            self.shortcut = (
                nn.Sequential(
                    nn.Conv2d(in_ch, out_ch, kernel_size=1, stride=stride, bias=False),
                    nn.BatchNorm2d(out_ch),
                )
                if (stride != (1, 1) or in_ch != out_ch)
                else nn.Identity()
            )

        def forward(self, x):
            h = F.gelu(self.bn1(self.conv1(x)))
            h = self.drop(h)
            h = self.bn2(self.conv2(h))
            h = self.se(h)
            return F.gelu(self.shortcut(x) + h)

    class TagPolisher2D(nn.Module):
        """Baseline ~2.9M-parameter 2D SE-ResNet for hard-site read stacks (conv2d ablation)."""

        def __init__(self, in_ch: int = 12, base_w: int = 64, n_classes: int = 10, dropout: float = 0.10):
            super().__init__()
            w1, w2, w3, w4 = base_w, base_w * 2, base_w * 3, base_w * 4
            self.stem = nn.Sequential(
                nn.Conv2d(in_ch, w1, kernel_size=3, padding=1, bias=False),
                nn.BatchNorm2d(w1),
                nn.GELU(),
            )
            self.stage1 = nn.Sequential(
                SEResBlock2D(w1, w1, stride=(1, 1), dropout=dropout * 0.5),
                SEResBlock2D(w1, w1, stride=(1, 1), dropout=dropout * 0.5),
            )
            self.stage2 = nn.Sequential(
                SEResBlock2D(w1, w2, stride=(2, 2), dropout=dropout * 0.6),
                SEResBlock2D(w2, w2, stride=(1, 1), dropout=dropout * 0.6),
            )
            self.stage3 = nn.Sequential(
                SEResBlock2D(w2, w3, stride=(2, 2), dropout=dropout * 0.8),
                SEResBlock2D(w3, w3, stride=(1, 1), dropout=dropout * 0.8),
            )
            self.stage4 = nn.Sequential(
                SEResBlock2D(w3, w4, stride=(2, 2), dropout=dropout),
                SEResBlock2D(w4, w4, stride=(1, 1), dropout=dropout),
            )
            self.attn = nn.Conv2d(w4, 1, kernel_size=1)
            self.head = nn.Sequential(
                nn.Linear(w4 * 3, w4 * 2),
                nn.LayerNorm(w4 * 2),
                nn.GELU(),
                nn.Dropout(dropout),
                nn.Linear(w4 * 2, n_classes),
            )

        def forward(self, x):
            h = x.permute(0, 3, 1, 2).contiguous()
            h = self.stem(h)
            h = self.stage1(h)
            h = self.stage2(h)
            h = self.stage3(h)
            h = self.stage4(h)
            b, c, hr, wc = h.shape
            w_attn = torch.softmax(self.attn(h).reshape(b, -1), dim=-1).reshape(b, 1, hr, wc)
            glob_attn = (h * w_attn).sum(dim=(2, 3))
            mid_c = wc // 2
            center_col = h[:, :, :, max(0, mid_c - 1) : mid_c + 2].mean(dim=(2, 3))
            glob_max = h.amax(dim=(2, 3))
            feat = torch.cat([glob_attn, center_col, glob_max], dim=-1)
            return self.head(feat)

    def masked_mean(h, mask_f):
        # h: (B, R, D, W), mask_f: (B, R, 1, 1) -> (B, 1, D, W)
        denom = mask_f.sum(dim=1, keepdim=True).clamp(min=1.0)
        return (h * mask_f).sum(dim=1, keepdim=True) / denom

    def masked_max(h, mask_b):
        # h: (B, R, D, W), mask_b: (B, R, 1, 1) bool -> (B, 1, D, W)
        has_any = mask_b.any(dim=1, keepdim=True)
        neg_inf = torch.tensor(-1e4, dtype=h.dtype, device=h.device)
        m = torch.where(mask_b, h, neg_inf).amax(dim=1, keepdim=True)
        return torch.where(has_any, m, torch.zeros_like(m))

    class MaskedPerReadConv1D(nn.Module):
        """Native 1D dilated genomic residual block applied per read (never mixes read rows)."""

        def __init__(self, dim: int, dilation: int = 1, dropout: float = 0.06):
            super().__init__()
            self.conv1 = nn.Conv1d(dim, dim, kernel_size=3, padding=dilation, dilation=dilation, bias=False)
            self.gn1 = nn.GroupNorm(8, dim)
            self.conv2 = nn.Conv1d(dim, dim, kernel_size=3, padding=dilation, dilation=dilation, bias=False)
            self.gn2 = nn.GroupNorm(8, dim)
            self.drop = nn.Dropout(dropout)

        def forward(self, h, valid_f):
            # h: (B, R, D, W), valid_f: (B, R, 1, 1)
            b, r, d, w = h.shape
            z = h.reshape(b * r, d, w)
            z = F.gelu(self.gn1(self.conv1(z)))
            z = self.drop(z)
            z = self.gn2(self.conv2(z))
            out = F.gelu(h + z.reshape(b, r, d, w))
            return out * valid_f

    class AxialReadSetBlock(nn.Module):
        """
        Permutation-invariant & HP1<->HP2-equivariant cross-read context sharing + native 1D genomic conv.
        Every read sees [mean_all, max_all, my_hap_mean, other_hap_mean, my_hap - other_hap],
        and empty padding rows are strictly zeroed at every step (zero padding bias at any depth).
        """

        def __init__(self, dim: int, dilation: int = 1, dropout: float = 0.06):
            super().__init__()
            self.ctx_proj = nn.Sequential(
                nn.Conv1d(dim * 5, dim, kernel_size=1, bias=False),
                nn.GroupNorm(8, dim),
                nn.GELU(),
            )
            self.gate = nn.Conv1d(dim * 2, dim, kernel_size=1)
            self.read_conv = MaskedPerReadConv1D(dim, dilation=dilation, dropout=dropout)

        def forward(self, h, valid_f, valid_b, hp1_f, hp2_f):
            # h: (B, R, D, W)
            b, r, d, w = h.shape
            m_all = masked_mean(h, valid_f).expand(-1, r, -1, -1)
            x_all = masked_max(h, valid_b).expand(-1, r, -1, -1)
            m_h1 = masked_mean(h, hp1_f)
            m_h2 = masked_mean(h, hp2_f)
            m_sym = 0.5 * (m_h1 + m_h2)
            hp0_f = (valid_f - hp1_f - hp2_f).clamp(min=0.0)
            # Diploid-equivariant self/other haplotype context per read
            my_hap = hp1_f * m_h1 + hp2_f * m_h2 + hp0_f * m_sym
            other_hap = hp1_f * m_h2 + hp2_f * m_h1 + hp0_f * m_sym
            hap_delta = my_hap - other_hap
            ctx_cat = torch.cat([m_all, x_all, my_hap, other_hap, hap_delta], dim=2).reshape(b * r, 5 * d, w)
            ctx = self.ctx_proj(ctx_cat).reshape(b, r, d, w)
            g_in = torch.cat([h, ctx], dim=2).reshape(b * r, 2 * d, w)
            g = torch.sigmoid(self.gate(g_in)).reshape(b, r, d, w)
            h = (h + g * ctx) * valid_f
            return self.read_conv(h, valid_f)

    class SETrackBlock1D(nn.Module):
        def __init__(self, ch: int, dilation: int = 1, dropout: float = 0.08):
            super().__init__()
            self.conv1 = nn.Conv1d(ch, ch, kernel_size=3, padding=dilation, dilation=dilation, bias=False)
            self.gn1 = nn.GroupNorm(8, ch)
            self.conv2 = nn.Conv1d(ch, ch, kernel_size=3, padding=dilation, dilation=dilation, bias=False)
            self.gn2 = nn.GroupNorm(8, ch)
            hid = max(ch // 8, 16)
            self.se = nn.Sequential(
                nn.Linear(ch, hid),
                nn.SiLU(inplace=True),
                nn.Linear(hid, ch),
                nn.Sigmoid(),
            )
            self.drop = nn.Dropout(dropout)

        def forward(self, x):
            h = F.gelu(self.gn1(self.conv1(x)))
            h = self.drop(h)
            h = self.gn2(self.conv2(h))
            w = self.se(h.mean(dim=-1)).unsqueeze(-1)
            return F.gelu(x + h * w)

    class TagReadSetNet(nn.Module):
        """
        Masked Axial 1D-Per-Read + Diploid-Equivariant Haplotype-Set Attention Specialist (~2.2M params).
        - Preserves native 1D genomic structure along every individual read (65 bp).
        - Hard-masks empty padding rows to exact 0.0 (zero depth/padding artifacts).
        - Exactly invariant to read permutation within HP1/HP2/HP0 AND swapping HP1 <-> HP2!
        """

        def __init__(self, in_ch: int = 12, base_w: int = 64, n_classes: int = 10, dropout: float = 0.10):
            super().__init__()
            read_dim = max(48, ((base_w * 5) // 4 + 7) // 8 * 8)
            track_dim = max(128, ((base_w * 7) // 2 + 7) // 8 * 8)
            self.read_dim = read_dim
            self.track_dim = track_dim

            self.read_stem = nn.Sequential(
                nn.Conv1d(in_ch, read_dim, kernel_size=3, padding=1, bias=False),
                nn.GroupNorm(8, read_dim),
                nn.GELU(),
            )
            self.read_init = MaskedPerReadConv1D(read_dim, dilation=1, dropout=dropout * 0.5)
            self.axial1 = AxialReadSetBlock(read_dim, dilation=1, dropout=dropout * 0.6)
            self.axial2 = AxialReadSetBlock(read_dim, dilation=2, dropout=dropout * 0.7)
            self.axial3 = AxialReadSetBlock(read_dim, dilation=4, dropout=dropout * 0.8)

            self.attn_all = nn.Conv1d(read_dim, 1, kernel_size=1)
            self.attn_hap = nn.Conv1d(read_dim, 1, kernel_size=1)

            self.track_in = nn.Sequential(
                nn.Conv1d(read_dim * 4, track_dim, kernel_size=1, bias=False),
                nn.GroupNorm(8, track_dim),
                nn.GELU(),
            )
            self.track_blocks = nn.Sequential(
                SETrackBlock1D(track_dim, dilation=1, dropout=dropout),
                SETrackBlock1D(track_dim, dilation=2, dropout=dropout),
                SETrackBlock1D(track_dim, dilation=4, dropout=dropout),
            )
            gru_hid = track_dim // 2
            self.bigru = nn.GRU(
                input_size=track_dim,
                hidden_size=gru_hid,
                num_layers=1,
                batch_first=True,
                bidirectional=True,
            )
            self.gru_norm = nn.LayerNorm(track_dim)
            self.col_attn = nn.Conv1d(track_dim, 1, kernel_size=1)
            self.head = nn.Sequential(
                nn.Linear(track_dim * 3, track_dim * 2),
                nn.LayerNorm(track_dim * 2),
                nn.GELU(),
                nn.Dropout(dropout),
                nn.Linear(track_dim * 2, n_classes),
            )

        @staticmethod
        def _masked_col_attn_pool(h, scores, mask_b):
            has_any = mask_b.any(dim=1)
            masked_scores = scores.masked_fill(~mask_b, -1e4)
            w_attn = torch.softmax(masked_scores, dim=1)
            w_attn = w_attn * mask_b.to(w_attn.dtype)
            pooled = (h * w_attn).sum(dim=1)
            return torch.where(has_any, pooled, torch.zeros_like(pooled))

        def forward(self, x):
            # x: (B, R=40, W=65, C=12)
            b, r, w, c = x.shape
            mid = w // 2
            # Exact hard read-presence & haplotype masks from pileup2d Ch5 (strand = +/-1.0) & Ch8 (HP = +1/-1/0)
            valid_b = (x[:, :, mid, 5].abs() > 0.5).unsqueeze(-1).unsqueeze(-1)
            hp1_b = valid_b & (x[:, :, mid, 8] > 0.5).unsqueeze(-1).unsqueeze(-1)
            hp2_b = valid_b & (x[:, :, mid, 8] < -0.5).unsqueeze(-1).unsqueeze(-1)
            valid_f = valid_b.to(x.dtype)
            hp1_f = hp1_b.to(x.dtype)
            hp2_f = hp2_b.to(x.dtype)

            # Replace arbitrary HP label sign (+1/-1) with phased-indicator |Ch8| in per-read input
            # so HP1<->HP2 swap equivariance is mathematically exact while masks carry exact haplotype grouping!
            x_eq = x.clone()
            x_eq[:, :, :, 8] = x_eq[:, :, :, 8].abs()

            h = x_eq.permute(0, 1, 3, 2).contiguous().reshape(b * r, c, w)
            h = self.read_stem(h).reshape(b, r, self.read_dim, w) * valid_f
            h = self.read_init(h, valid_f)

            h = self.axial1(h, valid_f, valid_b, hp1_f, hp2_f)
            h = self.axial2(h, valid_f, valid_b, hp1_f, hp2_f)
            h = self.axial3(h, valid_f, valid_b, hp1_f, hp2_f)

            h_flat = h.reshape(b * r, self.read_dim, w)
            s_all = self.attn_all(h_flat).reshape(b, r, 1, w)
            s_hap = self.attn_hap(h_flat).reshape(b, r, 1, w)
            p_all = self._masked_col_attn_pool(h, s_all, valid_b)
            p_max = masked_max(h, valid_b).squeeze(1)
            p_hp1 = self._masked_col_attn_pool(h, s_hap, hp1_b)
            p_hp2 = self._masked_col_attn_pool(h, s_hap, hp2_b)
            p_sym = 0.5 * (p_hp1 + p_hp2)
            p_diff = (p_hp1 - p_hp2).abs()

            track = self.track_in(torch.cat([p_all, p_max, p_sym, p_diff], dim=1))
            track = self.track_blocks(track)
            seq = track.transpose(1, 2)
            gru_out, _ = self.bigru(seq)
            track = self.gru_norm(seq + gru_out).transpose(1, 2)

            w_col = torch.softmax(self.col_attn(track), dim=-1)
            glob_attn = (track * w_col).sum(dim=-1)
            center_3 = track[:, :, max(0, mid - 1) : mid + 2].mean(dim=-1)
            glob_max = track.amax(dim=-1)
            return self.head(torch.cat([center_3, glob_attn, glob_max], dim=-1))

    return {"readset": TagReadSetNet, "conv2d": TagPolisher2D}


def swap_hp_blocks_2d(arr: np.ndarray) -> np.ndarray:
    """Symmetry augmentation: swap HP1 (+1.0) and HP2 (-1.0) read blocks and negate Ch8 (`read_hp`)."""
    hp_col = arr[:, arr.shape[1] // 2, 8]
    r_hp1 = np.where(hp_col > 0.5)[0]
    r_hp2 = np.where(hp_col < -0.5)[0]
    if len(r_hp1) == 0 and len(r_hp2) == 0:
        return arr
    r_other = np.where(np.abs(hp_col) <= 0.5)[0]
    order = np.concatenate([r_hp2, r_hp1, r_other])
    out = arr[order].copy()
    out[:, :, 8] = -out[:, :, 8]
    return out


def cmd_train(args):
    import torch
    import torch.nn as nn
    from torch.utils.data import ConcatDataset, DataLoader, Dataset

    model_cls_map = build_2d_model_classes()
    arch_key = args.arch.lower()
    if arch_key not in model_cls_map:
        raise ValueError(f"Unknown --arch {args.arch!r}; choose from {sorted(model_cls_map)}")
    ModelCls = model_cls_map[arch_key]
    arch_tag = "TagReadSetNet_v1" if arch_key == "readset" else "TagPolisher2D_v1"

    class Pileup2DDataset(Dataset):
        def __init__(self, prefix: str, augment: bool = False):
            self.x, self.y, self.meta, self.scale = load_pileup2d_prefix(prefix)
            assert self.y is not None, f"Missing labels (.y2d.u8) for {prefix}"
            self.indices = np.nonzero((self.y[:, 1] == 1) & (self.y[:, 0] < 10))[0]
            self.augment = augment

        def __len__(self):
            return len(self.indices)

        def __getitem__(self, i):
            idx = int(self.indices[i])
            arr = np.array(self.x[idx], dtype=np.float32) / self.scale
            if self.augment and np.random.random() < 0.5:
                arr = swap_hp_blocks_2d(arr)
            lbl = int(self.y[idx, 0])
            return torch.from_numpy(arr), lbl

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    use_bf16 = device.type == "cuda" and torch.cuda.is_bf16_supported()
    amp_dtype = torch.bfloat16 if use_bf16 else torch.float16

    train_parts = [Pileup2DDataset(p, augment=True) for p in args.train_prefixes]
    val_parts = [Pileup2DDataset(p, augment=False) for p in args.val_prefixes]
    _, max_r, win, in_ch = train_parts[0].meta["shape"]
    train_ds = ConcatDataset(train_parts)
    val_ds = ConcatDataset(val_parts)
    print(
        f"[Wave 6A-{arch_key}] Device={device} (amp={amp_dtype}) | arch={arch_tag} | "
        f"shape=({max_r}, {win}, {in_ch}) | Train={len(train_ds):,} | Val={len(val_ds):,} | indel_w={args.indel_weight}"
    )

    dl_kw = {"persistent_workers": True, "prefetch_factor": 4} if args.workers > 0 else {}
    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.workers,
        pin_memory=(device.type == "cuda"),
        **dl_kw,
    )
    val_loader = DataLoader(
        val_ds,
        batch_size=args.batch_size * 2,
        shuffle=False,
        num_workers=args.workers,
        pin_memory=(device.type == "cuda"),
        **dl_kw,
    )

    model = ModelCls(in_ch=in_ch, base_w=args.base_width, n_classes=10, dropout=args.dropout).to(device)
    if args.resume:
        ckpt = torch.load(args.resume, map_location=device, weights_only=True)
        model.load_state_dict(ckpt["model_state"], strict=True)
        print(f"[Wave 6A-{arch_key}] Starting from the weights in {args.resume}")
    ema_model = copy.deepcopy(model)
    for p in ema_model.parameters():
        p.requires_grad_(False)
    n_params = sum(p.numel() for p in model.parameters())
    print(f"[Wave 6A-{arch_key}] {arch_tag} parameters: {n_params:,}")

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=args.lr * 0.02)
    cls_weight = None
    if args.indel_weight != 1.0:
        w = [1.0] * 10
        for ci in range(3, 10):
            w[ci] = float(args.indel_weight)
        cls_weight = torch.tensor(w, dtype=torch.float32, device=device)
    criterion = nn.CrossEntropyLoss(weight=cls_weight, label_smoothing=0.01)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda" and not use_bf16))

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    best_score = -1.0
    best_metrics = None
    history = []
    ema_decay = 0.998

    # Epoch 0 scores the starting weights, so a fine-tuned model is kept only if it beats them.
    for epoch in range(0 if args.resume else 1, args.epochs + 1):
        t0 = time.time()
        tr_loss = 0.0
        tr_n = 0
        if epoch > 0:
            model.train()
            for xb, yb in train_loader:
                xb = xb.to(device, non_blocking=True)
                yb = yb.to(device, non_blocking=True)
                opt.zero_grad(set_to_none=True)
                with torch.amp.autocast(device_type=device.type, dtype=amp_dtype, enabled=(device.type == "cuda")):
                    logits = model(xb)
                    loss = criterion(logits, yb)
                if scaler.is_enabled():
                    scaler.scale(loss).backward()
                    scaler.step(opt)
                    scaler.update()
                else:
                    loss.backward()
                    opt.step()
                with torch.no_grad():
                    for p_ema, p in zip(ema_model.parameters(), model.parameters()):
                        p_ema.mul_(ema_decay).add_(p, alpha=1.0 - ema_decay)
                    for b_ema, b in zip(ema_model.buffers(), model.buffers()):
                        b_ema.copy_(b)
                tr_loss += float(loss.item()) * len(yb)
                tr_n += len(yb)
            sched.step()

        eval_net = ema_model if epoch >= 3 or args.resume else model
        eval_net.eval()
        all_p, all_y = [], []
        with torch.no_grad():
            for xb, yb in val_loader:
                xb = xb.to(device, non_blocking=True)
                with torch.amp.autocast(device_type=device.type, dtype=amp_dtype, enabled=(device.type == "cuda")):
                    logits = eval_net(xb)
                all_p.append(logits.argmax(dim=-1).cpu().numpy())
                all_y.append(yb.numpy())
        preds = np.concatenate(all_p)
        targets = np.concatenate(all_y)
        metrics = compute_metrics(preds, targets)
        dt = time.time() - t0
        comb = 0.30 * metrics["SNP"]["f1"] + 0.55 * metrics["INDEL"]["f1"] + 0.15 * metrics["ALL_VAR"]["f1"]
        print(
            f"Epoch {epoch:02d}/{args.epochs} ({dt:.1f}s) | loss={tr_loss/max(1,tr_n):.4f} | "
            f"Hard-SNP F1={metrics['SNP']['f1']*100:.3f}% | "
            f"Hard-INDEL F1={metrics['INDEL']['f1']*100:.3f}% (GT {metrics['INDEL']['gt_conc']*100:.2f}%) | "
            f"ALT2/M F1={metrics['ALT2_MULTI']['f1']*100:.2f}% | comb={comb*100:.3f}%",
            flush=True,
        )
        history.append(
            {"epoch": epoch, "loss": tr_loss / max(1, tr_n), "comb": comb, "metrics": metrics, "secs": round(dt, 2)}
        )
        if comb > best_score:
            best_score = comb
            best_metrics = metrics
            torch.save(
                {
                    "model_state": eval_net.state_dict(),
                    "arch": arch_tag,
                    "arch_key": arch_key,
                    "in_ch": in_ch,
                    "max_reads": max_r,
                    "window": win,
                    "base_width": args.base_width,
                    "n_classes": 10,
                    "n_params": n_params,
                    "epoch": epoch,
                    "best_comb": best_score,
                    "val_metrics": metrics,
                },
                out_dir / "best_2d.pt",
            )

    summary = {
        "arch": arch_tag,
        "arch_key": arch_key,
        "n_params": n_params,
        "best_comb": best_score,
        "best_metrics": best_metrics,
        "epochs": args.epochs,
        "history": history,
    }
    (out_dir / "train_2d_history.json").write_text(json.dumps(summary, indent=2))
    print(f"[Wave 6A-{arch_key}] Best hard-site combined F1 = {best_score*100:.3f}% -> saved {out_dir / 'best_2d.pt'}")


class Polisher2DSession:
    """Persistent GPU/CPU read-stack specialist inference session (auto-loads TagReadSetNet or TagPolisher2D)."""

    def __init__(self, checkpoint: str, batch_size: int = 512):
        import torch

        self.torch = torch
        model_cls_map = build_2d_model_classes()
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.use_bf16 = self.device.type == "cuda" and torch.cuda.is_bf16_supported()
        self.amp_dtype = torch.bfloat16 if self.use_bf16 else torch.float16
        ckpt = torch.load(checkpoint, map_location=self.device, weights_only=True)
        self.in_ch = int(ckpt.get("in_ch", 12))
        self.max_reads = int(ckpt.get("max_reads", 40))
        self.window = int(ckpt.get("window", 65))
        self.n_classes = int(ckpt.get("n_classes", 10))
        arch_tag = str(ckpt.get("arch", "TagPolisher2D_v1"))
        arch_key = str(ckpt.get("arch_key", "readset" if "ReadSet" in arch_tag else "conv2d"))
        self.arch = arch_tag
        ModelCls = model_cls_map[arch_key]
        self.model = ModelCls(
            in_ch=self.in_ch,
            base_w=int(ckpt.get("base_width", 64)),
            n_classes=self.n_classes,
        ).to(self.device)
        self.model.load_state_dict(ckpt["model_state"])
        self.model.eval()
        self.batch_size = int(batch_size)

    def predict_probs(self, prefix_2d: str) -> tuple[np.ndarray, list[str], float]:
        """Return `(probs[N, 10], raw_site_lines, infer_secs)` for a `tagalign pileup2d` prefix."""
        from train_wave3b_polisher import iter_device_batches

        torch = self.torch
        x, _, _, scale = load_pileup2d_prefix(prefix_2d)
        t0 = time.time()
        probs_list = []
        with torch.no_grad():
            for xb in iter_device_batches(x, self.batch_size, self.device, scale):
                with torch.amp.autocast(
                    device_type=self.device.type,
                    dtype=self.amp_dtype,
                    enabled=(self.device.type == "cuda"),
                ):
                    logits = self.model(xb)
                probs_list.append(torch.softmax(logits.float(), dim=-1).cpu().numpy())
        all_probs = (
            np.concatenate(probs_list, axis=0)
            if probs_list
            else np.zeros((0, self.n_classes), dtype=np.float32)
        )
        infer_secs = time.time() - t0
        lines = []
        with Path(f"{prefix_2d}.sites.tsv").open() as fin:
            _hdr = fin.readline()
            for ln in fin:
                lines.append(ln.rstrip("\n"))
        return all_probs, lines, infer_secs


def cmd_selftest(_args):
    """Verify TagReadSetNet exact zero-padding, read-permutation, and HP1<->HP2 swap invariance."""
    import torch

    cls_map = build_2d_model_classes()
    torch.manual_seed(7)
    net = cls_map["readset"](in_ch=12, base_w=64, n_classes=10, dropout=0.0).eval()
    conv = cls_map["conv2d"](in_ch=12, base_w=64, n_classes=10, dropout=0.0).eval()
    b, r, w, c = 2, 40, 65, 12
    x = torch.zeros((b, r, w, c), dtype=torch.float32)
    # Fill 7 HP1 reads, 6 HP2 reads, 3 HP0 reads; leave rows 16..40 as empty padding
    x[:, 0:16, :, :] = torch.randn((b, 16, w, c)) * 0.3
    x[:, 0:16, :, 5] = torch.where(torch.arange(16)[None, :, None] % 2 == 0, 1.0, -1.0)
    x[:, 0:7, :, 8] = 1.0
    x[:, 7:13, :, 8] = -1.0
    x[:, 13:16, :, 8] = 0.0

    with torch.no_grad():
        y_base = net(x)
        # 1. Corrupt empty padded rows (leaving Ch5=0 so mask identifies them as padding)
        x_pad = x.clone()
        x_pad[:, 16:, :, :] = 9.0
        x_pad[:, 16:, :, 5] = 0.0
        pad_diff = float((net(x_pad) - y_base).abs().max().item())

        # 2. Randomly permute all 40 read rows (interleaving HP1, HP2, HP0, and empty padding rows)
        perm = torch.randperm(r)
        perm_diff = float((net(x[:, perm]) - y_base).abs().max().item())

        # 3. Swap HP1 <-> HP2 labels
        x_swap = x.clone()
        x_swap[:, :, :, 8] = -x_swap[:, :, :, 8]
        swap_diff = float((net(x_swap) - y_base).abs().max().item())

        y_conv = conv(x)
        assert y_base.shape == (b, 10) and y_conv.shape == (b, 10)
        assert torch.isfinite(y_base).all() and torch.isfinite(y_conv).all()
        assert pad_diff < 1e-5, f"Padding invariance violated: {pad_diff}"
        assert perm_diff < 1e-4, f"Read permutation invariance violated: {perm_diff}"
        assert swap_diff < 1e-4, f"HP1<->HP2 equivariance violated: {swap_diff}"

    n_rs = sum(p.numel() for p in net.parameters())
    n_c2 = sum(p.numel() for p in conv.parameters())
    print(
        f"[Wave 6A selftest PASS] TagReadSetNet ({n_rs:,} params) vs TagPolisher2D ({n_c2:,} params) | "
        f"pad_diff={pad_diff:.2e} perm_diff={perm_diff:.2e} hp_swap_diff={swap_diff:.2e}"
    )


def cmd_calibrate_alpha(args):
    """Fast dev calibration sweep of fusion weight alpha_2d on labeled chr20 1D + specialist tensors."""
    from train_wave3b_polisher import PolisherSession, fuse_1d_2d_probs, load_pileup_prefix

    _, y1d, _, _ = load_pileup_prefix(args.prefix_1d)
    assert y1d is not None, f"Missing labels for {args.prefix_1d}"
    sess1d = PolisherSession(checkpoint=args.checkpoint_1d, ref_fai=args.ref_fai)
    probs1d, cand_lines, _, _, _ = sess1d.predict_probs(args.prefix_1d)

    sess2d = Polisher2DSession(checkpoint=args.checkpoint_2d)
    probs2d, lines2d, _ = sess2d.predict_probs(args.prefix_2d)

    key_to_2d = {}
    for idx, ln in enumerate(lines2d):
        cols = ln.split("\t")
        if len(cols) >= 4:
            key_to_2d[(cols[0], cols[1], cols[2], cols[3])] = idx
    match_idx = []
    p2_matched = []
    for idx, ln in enumerate(cand_lines):
        cols = ln.split("\t")
        j = key_to_2d.get((cols[0], cols[1], cols[2], cols[3])) if len(cols) >= 4 else None
        if j is not None:
            match_idx.append(idx)
            p2_matched.append(probs2d[j])
    match_arr = np.array(match_idx, dtype=np.int64)
    p2_arr = np.asarray(p2_matched, dtype=np.float32) if p2_matched else np.zeros((0, 10), dtype=np.float32)

    valid = (y1d[:, 1] == 1) & (y1d[:, 0] < 10)
    targets = y1d[valid, 0]

    results = []
    best_alpha = float(args.alphas[0])
    best_comb = -1.0
    for alpha in [0.0] + [float(a) for a in args.alphas]:
        if alpha > 0.0 and len(match_arr) > 0:
            fused = fuse_1d_2d_probs(probs1d, p2_arr, match_arr, alpha_2d=alpha)
        else:
            fused = probs1d
        preds = fused[valid].argmax(axis=-1)
        m = compute_metrics(preds, targets)
        comb = 0.35 * m["SNP"]["f1"] + 0.55 * m["INDEL"]["f1"] + 0.10 * m["ALL_VAR"]["f1"]
        results.append(
            {
                "alpha_2d": alpha,
                "comb": round(comb, 6),
                "snp_f1": round(m["SNP"]["f1"], 6),
                "indel_f1": round(m["INDEL"]["f1"], 6),
                "indel_gt": round(m["INDEL"]["gt_conc"], 6),
                "matched_hard_sites": int(len(match_arr)),
            }
        )
        print(
            f"[Wave 6A alpha={alpha:.2f}] validation | SNP F1={m['SNP']['f1']*100:.3f}% | "
            f"INDEL F1={m['INDEL']['f1']*100:.3f}% (GT {m['INDEL']['gt_conc']*100:.2f}%) | comb={comb*100:.3f}%",
            flush=True,
        )
        if alpha > 0.0 and comb > best_comb:
            best_comb = comb
            best_alpha = alpha

    out = {"best_alpha": best_alpha, "best_comb": best_comb, "arch": sess2d.arch, "sweep": results}
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2))
    print(f"BEST_ALPHA={best_alpha:.2f}", flush=True)


def main():
    ap = argparse.ArgumentParser(description="TagAlign v3.2 Targeted Read-Set Specialist (TagReadSetNet / TagPolisher2D)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    tr = sub.add_parser("train", help="Train TagReadSetNet or TagPolisher2D on labeled `tagalign pileup2d` tensors")
    tr.add_argument("--arch", choices=["readset", "conv2d"], default="readset")
    tr.add_argument("--train-prefixes", nargs="+", required=True)
    tr.add_argument("--val-prefixes", nargs="+", required=True)
    tr.add_argument("--out-dir", required=True)
    tr.add_argument("--epochs", type=int, default=14)
    tr.add_argument("--batch-size", type=int, default=512)
    tr.add_argument("--lr", type=float, default=1.5e-3)
    tr.add_argument("--base-width", type=int, default=64)
    tr.add_argument("--dropout", type=float, default=0.10)
    tr.add_argument("--indel-weight", type=float, default=1.15)
    tr.add_argument("--workers", type=int, default=4)
    tr.add_argument("--resume", default=None, help="Start from the weights of this checkpoint (.pt)")

    sub.add_parser("selftest", help="Verify exact padding, permutation, and HP1<->HP2 equivariance invariants")

    cal = sub.add_parser("calibrate-alpha", help="Sweep 1D+specialist fusion alpha_2d on dev chr20")
    cal.add_argument("--checkpoint-1d", required=True)
    cal.add_argument("--prefix-1d", required=True)
    cal.add_argument("--checkpoint-2d", required=True)
    cal.add_argument("--prefix-2d", required=True)
    cal.add_argument("--ref-fai", required=True)
    cal.add_argument("--alphas", nargs="+", type=float, default=[0.40, 0.55, 0.70, 0.85])
    cal.add_argument("--out-json", default=None)

    args = ap.parse_args()
    if args.cmd == "train":
        cmd_train(args)
    elif args.cmd == "selftest":
        cmd_selftest(args)
    elif args.cmd == "calibrate-alpha":
        cmd_calibrate_alpha(args)


if __name__ == "__main__":
    main()
