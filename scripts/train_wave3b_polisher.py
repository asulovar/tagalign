#!/usr/bin/env python3
"""
TagAlign 1D Pileup + Haplotype Neural SNP/Indel Polisher.

Reads zero-copy memory-mapped `(N, 33, 28)` int16 tensors produced by `tagalign pileup`,
trains a compact (~2.4M param) multi-scale dilated SE-ResNet1D with mixed precision (BF16/FP16)
on 1x NVIDIA L4 / H100, and exports Phred-GQ calibrated VCFs ready for `hap.py` evaluation.

Go/No-Go Bar (Wave 3B):
  >= 99.90% SNP F1 & >= 99.0% INDEL F1 on held-out chr20 + held-out samples HG005 / NA19240
  at >= 5x the speed/cost efficiency of GPU DeepVariant.

Examples:
  # Train on 1x L4 GPU across multiple genomes (holding out chr20 and the sample HG005):
  python3 scripts/train_wave3b_polisher.py train \
    --train-prefixes data/hg002_train data/hg001_train \
    --val-prefixes data/hg002_chr20 data/hg005_chr20 \
    --out-dir runs/polisher_hifi_v1 --epochs 12 --batch-size 1024

  # Predict VCF from `tagalign pileup` output:
  python3 scripts/train_wave3b_polisher.py predict \
    --checkpoint runs/polisher_hifi_v1/best.pt \
    --prefix data/hg005_chr20 --sample HG005 --out hg005_tagpolisher.vcf
"""

import argparse
import json
import math
import os
import time
from pathlib import Path

import numpy as np

CLASS_NAMES = [
    "0/0_REF",
    "0/1_SNP",
    "1/1_SNP",
    "0/1_INS",
    "1/1_INS",
    "0/1_DEL",
    "1/1_DEL",
    "1/2_MULTI",
    "0/1_ALT2",
    "1/1_ALT2",
]
# TagAlign-native pangenome channels in the tensor:
#   22: alt_ref_mapq_diff, 23: alt_hap_frac, 24: alt_hn_per_kb, 25: alt_hap_adv_per_kb
TAGALIGN_NATIVE_CHANNELS = (22, 23, 24, 25)


def trim_vcf_allele(ref_a: str, alt_a: str) -> tuple[str, str]:
    """Strip shared multi-allelic trailing padding bases when emitting a biallelic allele."""
    while len(ref_a) > 1 and len(alt_a) > 1 and ref_a[-1] == alt_a[-1]:
        ref_a = ref_a[:-1]
        alt_a = alt_a[:-1]
    return ref_a, alt_a


def allele_kind(ref_a: str, alt_a: str) -> str:
    r, a = trim_vcf_allele(ref_a, alt_a)
    if len(r) == len(a):
        return "SNP"
    return "INS" if len(a) > len(r) else "DEL"


def load_pileup_prefix(prefix: str):
    """Memory-map `<prefix>.x.i16` and optional `<prefix>.y.u8` via `<prefix>.meta.json`."""
    meta_path = Path(f"{prefix}.meta.json")
    meta = json.loads(meta_path.read_text())
    n, win, ch = meta["shape"]
    scale = float(meta["scale"])
    x = np.memmap(f"{prefix}.x.i16", dtype=np.int16, mode="r", shape=(n, win, ch))
    y = None
    if meta.get("has_labels") and Path(f"{prefix}.y.u8").exists():
        y = np.memmap(f"{prefix}.y.u8", dtype=np.uint8, mode="r", shape=(n, 4))
    return x, y, meta, scale


def iter_device_batches(x: np.ndarray, batch_size: int, device, scale: float, prefetch: bool | None = None):
    """Yield `x[start:end] / scale` as float32 tensors on `device`, in order.

    The integers travel to the GPU as they are, from page-locked buffers filled by a reader
    thread, and are converted there. The divisor is a tensor on the device: dividing by a Python
    number can multiply by its reciprocal on CUDA, which changes the last bit.
    """
    import queue
    import threading

    import torch

    n = x.shape[0]
    divisor = torch.tensor(scale, dtype=torch.float32, device=device)
    on_gpu = device.type == "cuda"
    if not (on_gpu if prefetch is None else prefetch):
        for start in range(0, n, batch_size):
            yield torch.from_numpy(np.array(x[start : start + batch_size])).to(device).float() / divisor
        return

    free: queue.Queue = queue.Queue()
    ready: queue.Queue = queue.Queue()
    host_dtype = torch.from_numpy(np.empty(0, dtype=x.dtype)).dtype
    for _ in range(3):
        free.put(torch.empty((min(batch_size, max(n, 1)), *x.shape[1:]), dtype=host_dtype, pin_memory=on_gpu))
    stop = threading.Event()

    def fill():
        try:
            for start in range(0, n, batch_size):
                buf = free.get()
                if stop.is_set():
                    return
                k = min(batch_size, n - start)
                np.copyto(buf[:k].numpy(), x[start : start + k])
                ready.put((buf, k))
            ready.put(None)
        except BaseException as exc:  # handed to the consumer, which raises it
            ready.put(exc)

    reader = threading.Thread(target=fill, daemon=True)
    reader.start()
    try:
        while (item := ready.get()) is not None:
            if isinstance(item, BaseException):
                raise item
            buf, k = item
            xb = buf[:k].to(device).float() / divisor  # blocking copy, so `buf` can be refilled
            free.put(buf)
            yield xb
    finally:
        stop.set()
        free.put(None)
        reader.join()


def build_model_classes():
    import torch
    import torch.nn as nn
    import torch.nn.functional as F

    class SEBlock1D(nn.Module):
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
            w = x.mean(dim=-1)
            w = self.fc(w).unsqueeze(-1)
            return x * w

    class DilatedSEResBlock(nn.Module):
        def __init__(self, channels: int, kernel_size: int = 5, dilation: int = 1, dropout: float = 0.05):
            super().__init__()
            pad = (kernel_size - 1) * dilation // 2
            self.conv1 = nn.Conv1d(channels, channels, kernel_size, padding=pad, dilation=dilation, bias=False)
            self.bn1 = nn.BatchNorm1d(channels)
            self.conv2 = nn.Conv1d(channels, channels, 3, padding=1, bias=False)
            self.bn2 = nn.BatchNorm1d(channels)
            self.se = SEBlock1D(channels)
            self.drop = nn.Dropout(dropout)

        def forward(self, x):
            h = F.gelu(self.bn1(self.conv1(x)))
            h = self.drop(h)
            h = self.bn2(self.conv2(h))
            h = self.se(h)
            return F.gelu(x + h)

    class TagPolisher1D(nn.Module):
        """Multi-scale dilated SE-ResNet1D (+ BiGRU in v3.2) for SNP/Indel genotyping."""

        def __init__(
            self,
            in_ch: int = 56,
            width: int = 256,
            n_classes: int = 10,
            dropout: float = 0.08,
            arch: str = "v32",
        ):
            super().__init__()
            self.arch = arch
            self.stem = nn.Sequential(
                nn.Conv1d(in_ch, width, kernel_size=3, padding=1, bias=False),
                nn.BatchNorm1d(width),
                nn.GELU(),
            )
            last_dil = 8 if arch == "v32" else 1
            last_k = 5 if arch == "v32" else 3
            self.blocks = nn.Sequential(
                DilatedSEResBlock(width, kernel_size=5, dilation=1, dropout=dropout),
                DilatedSEResBlock(width, kernel_size=5, dilation=1, dropout=dropout),
                DilatedSEResBlock(width, kernel_size=5, dilation=2, dropout=dropout),
                DilatedSEResBlock(width, kernel_size=5, dilation=2, dropout=dropout),
                DilatedSEResBlock(width, kernel_size=5, dilation=4, dropout=dropout),
                DilatedSEResBlock(width, kernel_size=last_k, dilation=last_dil, dropout=dropout),
            )
            if arch == "v32":
                self.seq_norm = nn.LayerNorm(width)
                self.bigru = nn.GRU(
                    input_size=width,
                    hidden_size=width // 2,
                    num_layers=1,
                    batch_first=True,
                    bidirectional=True,
                )
                self.gru_drop = nn.Dropout(dropout)
            else:
                self.seq_norm = None
                self.bigru = None
                self.gru_drop = None

            self.attn_pool = nn.Conv1d(width, 1, kernel_size=1)
            self.head = nn.Sequential(
                nn.Linear(width * 3, width * 2),
                nn.LayerNorm(width * 2),
                nn.GELU(),
                nn.Dropout(dropout),
                nn.Linear(width * 2, n_classes),
            )

        def forward(self, x):
            # x: (B, W, C) -> (B, C, W)
            h = self.stem(x.transpose(1, 2))
            h = self.blocks(h)
            if self.bigru is not None:
                ht = h.transpose(1, 2)  # (B, W, width)
                g_out, _ = self.bigru(self.seq_norm(ht))
                h = (ht + self.gru_drop(g_out)).transpose(1, 2)
            mid = h.shape[-1] // 2
            center = h[:, :, mid]
            local = h[:, :, max(0, mid - 2) : mid + 3].mean(dim=-1)
            w = torch.softmax(self.attn_pool(h), dim=-1)
            glob = (h * w).sum(dim=-1)
            feat = torch.cat([center, local, glob], dim=-1)
            return self.head(feat)

    return TagPolisher1D


def compute_metrics(preds: np.ndarray, targets: np.ndarray):
    """Compute SNP and INDEL precision/recall/F1 + genotype concordance on labeled candidates."""
    out = {}
    for name, cls_set in [
        ("SNP", (1, 2)),
        ("INDEL", (3, 4, 5, 6)),
        ("ALT2_MULTI", (7, 8, 9)),
        ("ALL_VAR", (1, 2, 3, 4, 5, 6, 7, 8, 9)),
    ]:
        t_pos = np.isin(targets, cls_set)
        p_pos = np.isin(preds, cls_set)
        tp = int(np.sum(t_pos & p_pos))
        fp = int(np.sum((~t_pos) & p_pos))
        fn = int(np.sum(t_pos & (~p_pos)))
        gt_ok = int(np.sum(t_pos & (preds == targets)))
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0.0
        gt_acc = gt_ok / tp if tp > 0 else 0.0
        out[name] = {
            "tp": tp,
            "fp": fp,
            "fn": fn,
            "prec": round(prec, 6),
            "rec": round(rec, 6),
            "f1": round(f1, 6),
            "gt_conc": round(gt_acc, 6),
        }
    return out


def select_hard_site_mask(
    all_probs: np.ndarray,
    cand_lines: list[str],
    center_hp_len: np.ndarray | None = None,
    prob_conf_thresh: float = 0.97,
) -> np.ndarray:
    """Identify the ~8% hard sites routed to TagPolisher2D:
    - Any plausible INDEL or MULTI candidate (`1 - p[0] >= 0.03`),
    - Any homopolymer (`hp_len >= 6` bp) candidate with `1 - p[0] >= 0.02`,
    - Any SegDup / low-MAPQ (`mean_mapq < 45`) candidate with `1 - p[0] >= 0.03`,
    - Any uncertain 1D prediction (`max(p) < prob_conf_thresh` or `0.04 < 1 - p[0] < 0.96`).
    """
    n = min(len(all_probs), len(cand_lines))
    mask = np.zeros(n, dtype=bool)
    if n == 0:
        return mask
    p_var = 1.0 - all_probs[:n, 0]
    p_max = all_probs[:n].max(axis=1)
    mask |= (p_max < prob_conf_thresh) | ((p_var > 0.04) & (p_var < 0.96))
    for i in range(n):
        if mask[i]:
            continue
        pv = float(p_var[i])
        if pv < 0.02:
            continue
        cols = cand_lines[i].split("\t")
        kind = cols[8] if len(cols) > 8 else "SNP"
        if kind != "SNP" and pv >= 0.03:
            mask[i] = True
            continue
        if len(cols) > 9:
            try:
                if float(cols[9]) < 45.0 and pv >= 0.03:
                    mask[i] = True
                    continue
            except ValueError:
                pass
        if center_hp_len is not None and center_hp_len[i] >= 0.50:
            mask[i] = True
    return mask


def fuse_1d_2d_probs(
    probs_1d: np.ndarray,
    probs_2d: np.ndarray,
    hard_indices: np.ndarray,
    alpha_2d: float = 0.65,
) -> np.ndarray:
    """Calibrated log-probability fusion of TagPolisher1D and targeted TagPolisher2D on hard sites."""
    fused = probs_1d.copy()
    if len(hard_indices) == 0 or len(probs_2d) == 0:
        return fused
    k = min(len(hard_indices), len(probs_2d))
    idx = hard_indices[:k]
    p1 = np.clip(probs_1d[idx], 1e-6, 1.0)
    p2 = np.clip(probs_2d[:k], 1e-6, 1.0)
    log_p = (1.0 - alpha_2d) * np.log(p1) + alpha_2d * np.log(p2)
    log_p -= log_p.max(axis=1, keepdims=True)
    e = np.exp(log_p)
    fused[idx] = e / e.sum(axis=1, keepdims=True)
    return fused


def cmd_train(args):
    import copy
    import torch
    import torch.nn as nn
    from torch.utils.data import ConcatDataset, DataLoader, Dataset

    TagPolisher1D = build_model_classes()

    class PileupDataset(Dataset):
        def __init__(self, prefix: str, drop_native: bool = False, augment_hp_swap: bool = False):
            self.x, self.y, self.meta, self.scale = load_pileup_prefix(prefix)
            assert self.y is not None, f"Missing labels (.y.u8) for {prefix}"
            self.indices = np.nonzero(self.y[:, 1] == 1)[0]  # strictly inside GIAB confident BED
            self.drop_native = drop_native
            self.augment_hp_swap = augment_hp_swap and (self.x.shape[2] >= 36)

        def __len__(self):
            return len(self.indices)

        def __getitem__(self, i):
            idx = int(self.indices[i])
            arr = np.array(self.x[idx], dtype=np.float32) / self.scale
            if self.drop_native:
                arr[:, TAGALIGN_NATIVE_CHANNELS] = 0.0
            if self.augment_hp_swap and np.random.random() < 0.5:
                # Phase labels HP1/HP2 are symmetric across chunks: swap column, exact-allele, and delta-moment HP pairs!
                if arr.shape[1] >= 53:
                    arr[:, [28, 29, 30, 31, 32, 33, 40, 41, 42, 43, 48, 49, 51, 52]] = arr[
                        :, [29, 28, 31, 30, 33, 32, 41, 40, 43, 42, 49, 48, 52, 51]
                    ]
                elif arr.shape[1] >= 44:
                    arr[:, [28, 29, 30, 31, 32, 33, 40, 41, 42, 43]] = arr[
                        :, [29, 28, 31, 30, 33, 32, 41, 40, 43, 42]
                    ]
                else:
                    arr[:, [28, 29, 30, 31, 32, 33]] = arr[:, [29, 28, 31, 30, 33, 32]]
            lbl = int(self.y[idx, 0])
            return torch.from_numpy(arr), lbl

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    use_bf16 = device.type == "cuda" and torch.cuda.is_bf16_supported()
    amp_dtype = torch.bfloat16 if use_bf16 else torch.float16

    train_parts = [PileupDataset(p, args.drop_tagalign_channels, augment_hp_swap=True) for p in args.train_prefixes]
    val_parts = [PileupDataset(p, args.drop_tagalign_channels, augment_hp_swap=False) for p in args.val_prefixes]
    win = int(train_parts[0].meta["shape"][1])
    in_ch = int(train_parts[0].meta["shape"][2])
    n_classes = int(train_parts[0].meta.get("n_classes", 10))
    depth_enc = str(train_parts[0].meta.get("depth_encoding", "saturating_exp12"))
    train_ds = ConcatDataset(train_parts)
    val_ds = ConcatDataset(val_parts)
    print(
        f"[TagPolisher1D {args.arch}] Device={device} (amp={amp_dtype}) | win={win} in_ch={in_ch} | "
        f"depth={depth_enc} | n_classes={n_classes} | Train={len(train_ds):,} | Val={len(val_ds):,} | "
        f"drop_native={args.drop_tagalign_channels} | indel_w={args.indel_weight}"
    )

    dl_kw = {"persistent_workers": True, "prefetch_factor": 4} if args.workers > 0 else {}
    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.workers,
        pin_memory=(device.type == "cuda"),
        drop_last=False,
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

    model = TagPolisher1D(
        in_ch=in_ch, width=args.width, n_classes=n_classes, dropout=args.dropout, arch=args.arch
    ).to(device)
    if getattr(args, "resume", None):
        prev_ckpt = torch.load(args.resume, map_location=device, weights_only=True)
        model.load_state_dict(prev_ckpt["model_state"], strict=True)
        print(f"[TagPolisher1D] Warm-started weights from {args.resume} (prev epoch={prev_ckpt.get('epoch', '?')})")
    ema_model = copy.deepcopy(model)
    for p in ema_model.parameters():
        p.requires_grad_(False)
    n_params = sum(p.numel() for p in model.parameters())
    print(f"[TagPolisher1D {args.arch}] Parameters: {n_params:,} (EMA decay=0.999)")

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=args.lr * 0.02)
    cls_weight = None
    if args.indel_weight != 1.0 and n_classes >= 7:
        w = [1.0] * n_classes
        for ci in range(3, n_classes):
            w[ci] = float(args.indel_weight)
        cls_weight = torch.tensor(w, dtype=torch.float32, device=device)
    criterion = nn.CrossEntropyLoss(weight=cls_weight, label_smoothing=0.01)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda" and not use_bf16))

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    best_score = -1.0
    history = []
    ema_decay = 0.999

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
        comb = 0.45 * metrics["SNP"]["f1"] + 0.45 * metrics["INDEL"]["f1"] + 0.10 * metrics["ALL_VAR"]["f1"]
        print(
            f"Epoch {epoch:02d}/{args.epochs} ({dt:.1f}s) | loss={tr_loss/max(1,tr_n):.4f} | "
            f"SNP F1={metrics['SNP']['f1']*100:.3f}% (GT {metrics['SNP']['gt_conc']*100:.2f}%) | "
            f"INDEL F1={metrics['INDEL']['f1']*100:.3f}% (GT {metrics['INDEL']['gt_conc']*100:.2f}%) | "
            f"ALT2/M F1={metrics['ALT2_MULTI']['f1']*100:.2f}%"
        )
        history.append({"epoch": epoch, "loss": tr_loss / max(1, tr_n), "metrics": metrics, "secs": round(dt, 2)})
        if comb > best_score:
            best_score = comb
            torch.save(
                {
                    "model_state": eval_net.state_dict(),
                    "arch": args.arch,
                    "window": win,
                    "depth_encoding": depth_enc,
                    "in_ch": in_ch,
                    "n_classes": n_classes,
                    "width": args.width,
                    "drop_tagalign_channels": args.drop_tagalign_channels,
                    "epoch": epoch,
                    "val_metrics": metrics,
                },
                out_dir / "best.pt",
            )

    (out_dir / "train_history.json").write_text(json.dumps(history, indent=2))
    print(f"[TagPolisher1D {args.arch}] Best combined SNP/INDEL F1 = {best_score*100:.3f}% -> saved {out_dir / 'best.pt'}")


class PolisherSession:
    """Persistent GPU/CPU TagPolisher1D inference session (zero inference-time depth scaling hacks)."""

    def __init__(
        self,
        checkpoint: str,
        ref_fai: str | None = None,
        batch_size: int = 4096,
        min_qual: float = 3.0,
    ):
        import torch

        self.torch = torch
        TagPolisher1D = build_model_classes()
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.use_bf16 = self.device.type == "cuda" and torch.cuda.is_bf16_supported()
        self.amp_dtype = torch.bfloat16 if self.use_bf16 else torch.float16
        ckpt = torch.load(checkpoint, map_location=self.device, weights_only=True)
        self.arch = str(ckpt.get("arch", "v31"))
        self.window = int(ckpt.get("window", 33 if self.arch == "v31" else 65))
        self.depth_encoding = str(
            ckpt.get("depth_encoding", "legacy_log" if self.arch == "v31" else "saturating_exp12")
        )
        self.in_ch = int(ckpt.get("in_ch", 56))
        self.n_classes = int(ckpt.get("n_classes", 10))
        self.model = TagPolisher1D(
            in_ch=self.in_ch,
            width=int(ckpt.get("width", 256)),
            n_classes=self.n_classes,
            arch=self.arch,
        ).to(self.device)
        self.model.load_state_dict(ckpt["model_state"])
        self.model.eval()
        self.drop_native = bool(ckpt.get("drop_tagalign_channels", False))
        self.batch_size = int(batch_size)
        self.min_qual = float(min_qual)

        self.contig_rank: dict[str, int] = {}
        self.contig_lines: list[str] = []
        if ref_fai and Path(ref_fai).exists():
            for ci, fline in enumerate(Path(ref_fai).read_text().splitlines()):
                parts = fline.split("\t")
                if len(parts) >= 2:
                    self.contig_rank[parts[0]] = ci
                    self.contig_lines.append(f"##contig=<ID={parts[0]},length={parts[1]}>\n")

    def predict_probs(self, prefix: str) -> tuple[np.ndarray, list[str], str, np.ndarray, float]:
        """Score `<prefix>.x.i16` and return `(probs[N, C], cand_lines, header, center_hp_len, infer_secs)`."""
        torch = self.torch
        x, _, meta, scale = load_pileup_prefix(prefix)
        n = int(meta["shape"][0])
        mid = int(meta["shape"][1]) // 2
        t0 = time.time()
        probs_list = []
        with torch.no_grad():
            for xb in iter_device_batches(x, self.batch_size, self.device, scale):
                if self.drop_native:
                    xb[:, :, TAGALIGN_NATIVE_CHANNELS] = 0.0
                with torch.amp.autocast(
                    device_type=self.device.type,
                    dtype=self.amp_dtype,
                    enabled=(self.device.type == "cuda"),
                ):
                    logits = self.model(xb)
                probs = torch.softmax(logits.float(), dim=-1).cpu().numpy()
                probs_list.append(probs)
        all_probs = (
            np.concatenate(probs_list, axis=0)
            if probs_list
            else np.zeros((0, self.n_classes), dtype=np.float32)
        )
        if n > 0 and x.shape[2] > 26:
            center_hp = x[:, mid, 26].astype(np.float32) / np.float32(scale)
        else:
            center_hp = np.zeros((n,), dtype=np.float32)
        infer_secs = time.time() - t0

        tsv_path = Path(f"{prefix}.cand.tsv")
        cand_lines: list[str] = []
        header = ""
        with tsv_path.open() as fin:
            header = fin.readline().rstrip("\n")
            for ln in fin:
                cand_lines.append(ln.rstrip("\n"))
        return all_probs, cand_lines, header, center_hp, infer_secs

    def probs_to_vcf_records(self, all_probs: np.ndarray, cand_lines: list[str]) -> list[str]:
        """Convert class probabilities + candidate TSV lines into sorted VCF v4.2 records."""
        valid_dna = set("ACGTNacgtn")
        records = {}
        n = min(len(all_probs), len(cand_lines))
        for idx in range(n):
            p = all_probs[idx]
            cls = int(np.argmax(p))
            if cls == 0:
                continue
            cols = cand_lines[idx].split("\t")
            chrom, pos_str, ref_a, alt1, alt2 = cols[0], cols[1], cols[2], cols[3], cols[4]
            if not ref_a or not alt1 or alt1 == "." or alt1 == ref_a:
                continue
            if not (set(ref_a) <= valid_dna and set(alt1) <= valid_dna):
                continue
            pos1 = int(pos_str)
            dp, a1c, a2c = int(cols[5]), int(cols[6]), int(cols[7])
            p_var = float(1.0 - p[0])
            qual = min(60.0, -10.0 * math.log10(max(1e-6, 1.0 - p_var)))
            gq = int(min(60, round(-10.0 * math.log10(max(1e-6, 1.0 - float(p[cls]))))))
            has_alt2 = alt2 not in ("", ".", alt1, ref_a) and (set(alt2) <= valid_dna)

            emit_ref = ref_a
            if cls == 7 and has_alt2:
                ref_c = max(0, dp - a1c - a2c)
                gt = "1/2"
                alt_field = f"{alt1},{alt2}"
                ad_field = f"{ref_c},{a1c},{a2c}"
            elif cls in (8, 9) and has_alt2:
                emit_ref, emit_alt = trim_vcf_allele(ref_a, alt2)
                if emit_alt == emit_ref:
                    continue
                ref_c = max(0, dp - a2c)
                gt = "1/1" if cls == 9 else "0/1"
                alt_field = emit_alt
                ad_field = f"{ref_c},{a2c}"
            else:
                want_kind = (
                    "SNP"
                    if cls in (1, 2)
                    else ("INS" if cls in (3, 4) else ("DEL" if cls in (5, 6) else None))
                )
                use_a2 = (
                    want_kind is not None
                    and has_alt2
                    and allele_kind(ref_a, alt1) != want_kind
                    and allele_kind(ref_a, alt2) == want_kind
                )
                chosen_alt, chosen_cnt = (alt2, a2c) if use_a2 else (alt1, a1c)
                emit_ref, emit_alt = trim_vcf_allele(ref_a, chosen_alt)
                if emit_alt == emit_ref:
                    continue
                ref_c = max(0, dp - chosen_cnt)
                gt = "1/1" if cls in (2, 4, 6, 9) else "0/1"
                alt_field = emit_alt
                ad_field = f"{ref_c},{chosen_cnt}"

            flt = "PASS" if qual >= self.min_qual else "LowQual"
            rec_line = f"{chrom}\t{pos1}\t.\t{emit_ref}\t{alt_field}\t{qual:.1f}\t{flt}\t.\tGT:GQ:DP:AD\t{gt}:{gq}:{dp}:{ad_field}\n"
            key = (self.contig_rank.get(chrom, 999999), chrom, pos1, emit_ref, alt_field)
            prev = records.get(key)
            if prev is None or qual > prev[0]:
                records[key] = (qual, rec_line)

        return [records[k][1] for k in sorted(records.keys())]

    def predict_records(self, prefix: str) -> tuple[list[str], int, float]:
        """Score `<prefix>.x.i16` + `<prefix>.cand.tsv` and return sorted VCF record lines, n_cands, infer_secs."""
        all_probs, cand_lines, _, _, infer_secs = self.predict_probs(prefix)
        return self.probs_to_vcf_records(all_probs, cand_lines), len(all_probs), infer_secs

    def write_vcf_header(self, fout, sample: str, provenance: dict[str, str] | None = None):
        fout.write("##fileformat=VCFv4.2\n")
        fout.write(f"##source=TagAlign_Polisher1D_{self.arch}\n")
        for key, value in (provenance or {}).items():
            fout.write(f"##{key}={value}\n")
        fout.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        fout.write('##FILTER=<ID=LowQual,Description="Low variant quality">\n')
        for cl in self.contig_lines:
            fout.write(cl)
        fout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fout.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n')
        fout.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">\n')
        fout.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths">\n')
        fout.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")


def cmd_predict(args):
    session = PolisherSession(
        checkpoint=args.checkpoint,
        ref_fai=args.ref_fai,
        batch_size=args.batch_size,
        min_qual=args.min_qual,
    )
    all_probs, cand_lines, header, center_hp, infer_secs = session.predict_probs(args.prefix)
    n = len(all_probs)
    if getattr(args, "hard_sites_out", None):
        hard_mask = select_hard_site_mask(all_probs, cand_lines, center_hp)
        hard_idx = np.nonzero(hard_mask)[0]
        out_tsv = Path(args.hard_sites_out)
        with out_tsv.open("w") as f_hard:
            f_hard.write(header + "\n")
            for i in hard_idx:
                f_hard.write(cand_lines[int(i)] + "\n")
        print(
            f"[TagPolisher1D] Routed {len(hard_idx):,}/{n:,} ({100.0*len(hard_idx)/max(1,n):.1f}%) hard sites -> {out_tsv}"
        )

    if getattr(args, "prefix_2d", None) and getattr(args, "checkpoint_2d", None):
        from train_wave6a_polisher2d import Polisher2DSession

        sess2d = Polisher2DSession(args.checkpoint_2d)
        probs2d, lines2d, dt2d = sess2d.predict_probs(args.prefix_2d)
        pos_map = {}
        for idx_c, ln in enumerate(cand_lines):
            p = ln.split("\t", 5)
            pos_map[(p[0], p[1], p[2], p[3])] = idx_c
        matched_idx = []
        matched_p2 = []
        for j, ln2 in enumerate(lines2d):
            p = ln2.split("\t", 5)
            key = (p[0], p[1], p[2], p[3])
            if key in pos_map and j < len(probs2d):
                matched_idx.append(pos_map[key])
                matched_p2.append(probs2d[j])
        if matched_idx:
            all_probs = fuse_1d_2d_probs(
                all_probs,
                np.asarray(matched_p2, dtype=np.float32),
                np.asarray(matched_idx, dtype=np.int64),
                alpha_2d=float(args.alpha_2d),
            )
            print(f"[TagPolisher2D] Fused {len(matched_idx):,} hard sites in {dt2d:.2f}s (alpha={args.alpha_2d})")

    sorted_lines = session.probs_to_vcf_records(all_probs, cand_lines)
    out_vcf = Path(args.out)
    with out_vcf.open("w") as fout:
        session.write_vcf_header(fout, args.sample)
        fout.writelines(sorted_lines)

    print(
        f"[TagPolisher1D {session.arch}] Scored {n:,} candidates in {infer_secs:.2f}s ({n/max(infer_secs,1e-6):,.0f} cand/s) -> emitted {len(sorted_lines):,} variants to {out_vcf}"
    )


def main():
    ap = argparse.ArgumentParser(description="TagAlign v3.2 1D Pileup Neural Polisher (+ 2D hard-site routing)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    tr = sub.add_parser("train", help="Train TagPolisher1D on memmap .x.i16/.y.u8 tensors")
    tr.add_argument("--train-prefixes", nargs="+", required=True)
    tr.add_argument("--val-prefixes", nargs="+", required=True)
    tr.add_argument("--out-dir", required=True)
    tr.add_argument("--arch", default="v32", choices=["v31", "v32"], help="Model architecture (v32 = 65-bp dilated SE-ResNet + BiGRU + EMA)")
    tr.add_argument("--epochs", type=int, default=14)
    tr.add_argument("--batch-size", type=int, default=2048)
    tr.add_argument("--lr", type=float, default=2.0e-3)
    tr.add_argument("--width", type=int, default=256)
    tr.add_argument("--dropout", type=float, default=0.08)
    tr.add_argument("--workers", type=int, default=4)
    tr.add_argument("--indel-weight", type=float, default=1.0, help="Optional class weight multiplier for indel/multi classes (3..9)")
    tr.add_argument("--resume", default=None, help="Optional checkpoint .pt to warm-start weights")
    tr.add_argument("--drop-tagalign-channels", action="store_true", help="Ablation: zero out TagAlign native haplotype channels (22..25)")

    pr = sub.add_parser("predict", help="Score candidates and emit calibrated VCF (optionally fusing TagPolisher2D)")
    pr.add_argument("--checkpoint", required=True)
    pr.add_argument("--prefix", required=True)
    pr.add_argument("--out", required=True)
    pr.add_argument("--sample", default="SAMPLE")
    pr.add_argument("--ref-fai", default=None, help="Optional reference .fai to emit ##contig headers for hap.py/vcfeval")
    pr.add_argument("--batch-size", type=int, default=4096)
    pr.add_argument("--min-qual", type=float, default=3.0)
    pr.add_argument("--hard-sites-out", default=None, help="Optional TSV path to dump ~8%% hard sites for `tagalign pileup2d`")
    pr.add_argument("--checkpoint-2d", default=None, help="Optional TagPolisher2D checkpoint (.pt) for hard-site fusion")
    pr.add_argument("--prefix-2d", default=None, help="Optional `tagalign pileup2d` prefix matching --checkpoint-2d")
    pr.add_argument("--alpha-2d", type=float, default=0.65, help="Log-probability fusion weight for TagPolisher2D [0.65]")

    args = ap.parse_args()
    if args.cmd == "train":
        cmd_train(args)
    else:
        cmd_predict(args)


if __name__ == "__main__":
    main()
