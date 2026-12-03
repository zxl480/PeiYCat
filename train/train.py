# -*- coding: utf-8 -*-
import json
import math
import os
import sys
import random
import warnings
from contextlib import contextmanager
from types import SimpleNamespace
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from torch.utils.data import DataLoader
from torch_geometric.data import Data, Batch

from model import ReactionModel

warnings.filterwarnings("ignore", category=UserWarning, module="torch_geometric")

# ==========================================
# CONFIG
# ==========================================
config = SimpleNamespace(
    lr=1e-4,  ## 原来是0.0001
    batch_size=64,
    epochs=200,
    pocket_hidden=256,  # 原来是256
    pocket_depth=3,

    # 10 种消融模式
    # all           : esm + reaction + diff + pocket (全模块基线)
    # no_esm        : reaction + diff + pocket     (ESM 贡献)
    # no_reaction   : esm + diff + pocket          (reaction 贡献)
    # no_diff       : esm + reaction + pocket      (diff 贡献)
    # no_pocket     : esm + reaction + diff        (口袋贡献)
    # esm_only      : esm                          (单模块上界)
    # reaction_only : reaction                     (单模块上界)
    # pocket_only   : pocket                       (单模块上界)
    # esm_pocket    : esm + pocket                 (完全去掉反应信息)
    # esm_pocket_reaction : esm + reaction + pocket (最小完整版，去 diff)
    fusion_modes_to_run=[
        "all",
        # "no_esm",
        # "no_pocket",
        # "esm_pocket",     #  no_reaction
        # "esm_only",
        # "pocket_only",
        # "reaction_diff",   # reaction_only

        # "no_reaction",
        # "no_diff",
        # "reaction_only",
        # "diff_only",
        # "esm_pocket",
    ],

    # 多 seed 求平均
    seeds=[ 456],

    data_fraction=1.0,
)

# JSON_PATH = "../260509_prepare_Data/5_prepared_input_ESM2_amber_260630.json"
# PT_PATH = "../260509_prepare_Data/prepared_with_pocket_alignment_edge_260630_updated.pt"
# FILTER_CSV_PATH = "260716_manual+diffdock_hit_count_5_matched_json_keys.csv"

JSON_PATH = "../../../pythonProject/DataCleaning/DataProcess/2_Training/new/260509_prepare_Data/5_prepared_input_ESM2_amber_260520.json"
PT_PATH = "../../../pythonProject/DataCleaning/DataProcess/2_Training/new/260509_prepare_Data/prepared_with_pocket_alignment_edge_260525_updated.pt"
FILTER_CSV_PATH = "../../../pythonProject/DataCleaning/DataProcess/2_Training/new/260602_train5_final/260716_manual+diffdock_hit_count_5_matched_json_keys.csv"


LOG_DIR = "./logs_0719_ablation_3"
MODEL_DIR = "./logs_0719_ablation_3/models_0719_ablation"


# ================= 工具函数 =================
def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False


@contextmanager
def teeing_stdout(log_path):
    original = sys.stdout
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "w", encoding="utf-8", buffering=1) as log_f:
        sys.stdout = _TeeWriter(original, log_f)
        try:
            yield
        finally:
            sys.stdout = original


class _TeeWriter:
    def __init__(self, a, b):
        self.a = a
        self.b = b

    def write(self, msg):
        self.a.write(msg)
        self.b.write(msg)

    def flush(self):
        self.a.flush()
        self.b.flush()


def _to_device(batch, device):
    return SimpleNamespace(**{k: v.to(device) for k, v in vars(batch).items()})


# ==========================================
# 1. Dataset 修改：从 json 中直接提取向量
# ==========================================
class EnzymeDataset(torch.utils.data.Dataset):
    def __init__(self, rids, json_data, pocket_data, blacklist=None):
        self.rids = rids
        self.json_data = json_data
        self.pocket_data = pocket_data
        self.blacklist = blacklist or set()

    def __len__(self):
        return len(self.rids)

    def __getitem__(self, idx):
        rid = self.rids[idx]
        j = self.json_data[rid]
        p = self.pocket_data[rid]
        use_pocket = rid not in self.blacklist  # 贴上“通行证”标签

        return (
            torch.tensor(j['reactant_features'], dtype=torch.float),
            torch.tensor(j['reactant_edge'], dtype=torch.long),
            torch.tensor(j['product_features'], dtype=torch.float),
            torch.tensor(j['product_edge'], dtype=torch.long),
            p['pocket_embeddings'].float(),
            p['pocket_coords'].float(),
            p['pocket_edge_index'],
            torch.tensor(j['enzyme_sequence'], dtype=torch.float),
            torch.tensor(j.get("pH", 7.5), dtype=torch.float),
            torch.tensor(j.get("temperature", 25.0), dtype=torch.float),
            torch.tensor([math.log10(j['kcat'])], dtype=torch.float),
            torch.tensor(use_pocket, dtype=torch.bool),
        )


# ==========================================
# 2. Collate 保持不变（恢复原来的 stack 逻辑）
# ==========================================
def collate_fn(batch):
    (re_x_l, re_edge_l, pr_x_l, pr_edge_l,
     px_l, pp_l, pe_l, eseqs, phs, temps, kcats, use_pocket_l) = zip(*batch)

    re_b = Batch.from_data_list([Data(x=x, edge_index=e) for x, e in zip(re_x_l, re_edge_l)])
    pr_b = Batch.from_data_list([Data(x=x, edge_index=e) for x, e in zip(pr_x_l, pr_edge_l)])
    p_b = Batch.from_data_list([Data(x=x, pos=p, edge_index=e) for x, p, e in zip(px_l, pp_l, pe_l)])

    return SimpleNamespace(
        re_x=re_b.x, re_edge=re_b.edge_index, mol_batch=re_b.batch,
        pr_x=pr_b.x, pr_edge=pr_b.edge_index,
        p_x=p_b.x, p_pos=p_b.pos, p_edge=p_b.edge_index, p_batch=p_b.batch,
        esm=torch.stack(eseqs),
        ph=torch.stack(phs),
        temp=torch.stack(temps),
        kcat=torch.stack(kcats),
        use_pocket=torch.stack(use_pocket_l),  #假设当前 batch_size = 64，那么 b.use_pocket 就会变成一个形状为 [64] 的一维布尔张量（例如：[True, True, False, ..., True]），它随 Batch 一同被送入 GPU。
    )


# ================= Evaluate =================
def evaluate(model, loader, device, criterion):
    model.eval()
    ys, preds = [], []
    total_loss = 0.0

    with torch.no_grad():
        for batch in loader:
            b = _to_device(batch, device)
            pred = model(b.re_x, b.re_edge, b.mol_batch,
                         b.pr_x, b.pr_edge,
                         b.p_x, b.p_pos, b.p_edge, b.p_batch,
                         b.esm, b.ph, b.temp, b.use_pocket)
            loss = criterion(pred, b.kcat)
            total_loss += loss.item()
            ys.extend(b.kcat.cpu().numpy())
            preds.extend(pred.cpu().numpy())

    return total_loss / len(loader), r2_score(ys, preds)


# ================= 单次实验 =================
def run_single_experiment(mode, seed, json_dict, pocket_dict,
                          train_ids, val_ids, test_ids, device, blacklist):
    config.fusion_mode = mode

    train_loader = DataLoader(
        EnzymeDataset(train_ids, json_dict, pocket_dict, blacklist),
        batch_size=config.batch_size, shuffle=True, collate_fn=collate_fn,
    )
    val_loader = DataLoader(
        EnzymeDataset(val_ids, json_dict, pocket_dict, blacklist),
        batch_size=config.batch_size, collate_fn=collate_fn,
    )
    test_loader = DataLoader(
        EnzymeDataset(test_ids, json_dict, pocket_dict, blacklist),
        batch_size=config.batch_size, collate_fn=collate_fn,
    )

    model = ReactionModel(config).to(device)
    optimizer = optim.Adam(model.parameters(), lr=config.lr, weight_decay=1e-5)
    criterion = nn.MSELoss()

    best_val = -1e9
    best_test = None
    best_epoch = 0

    for epoch in range(config.epochs):
        model.train()
        losses = []
        y_true, y_pred = [], []

        for batch in train_loader:
            b = _to_device(batch, device)
            optimizer.zero_grad()

            pred = model(b.re_x, b.re_edge, b.mol_batch,
                         b.pr_x, b.pr_edge,
                         b.p_x, b.p_pos, b.p_edge, b.p_batch,
                         b.esm, b.ph, b.temp, b.use_pocket)
            loss = criterion(pred, b.kcat)
            loss.backward()

            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()

            losses.append(loss.item())
            y_true.extend(b.kcat.detach().cpu().numpy())
            y_pred.extend(pred.detach().cpu().numpy())

        train_r2 = r2_score(y_true, y_pred)
        val_loss, val_r2 = evaluate(model, val_loader, device, criterion)
        test_loss, test_r2 = evaluate(model, test_loader, device, criterion)

        print(
            f"Epoch {epoch + 1}/{config.epochs} | "
            f"Train loss {np.mean(losses):.4f} R2 {train_r2:.4f} | "
            f"Val R2 {val_r2:.4f} | Test R2 {test_r2:.4f}"
        )

        if val_r2 > best_val:
            best_val = val_r2
            best_test = test_r2
            best_epoch = epoch + 1
            torch.save(model.state_dict(),
                       os.path.join(MODEL_DIR, f"best_model_{mode}_seed{seed}.pth"))
            print(f"  saved best model ({mode}, seed={seed})")

    print(f"  mode [{mode}] seed={seed}  done | "
          f"best_epoch={best_epoch}  val R2={best_val:.4f}  test R2={best_test:.4f}")

    del model, optimizer, train_loader, val_loader, test_loader
    torch.cuda.empty_cache()

    return best_val, best_test, best_epoch


# ================= Main =================
def main():
    os.makedirs(LOG_DIR, exist_ok=True)
    os.makedirs(MODEL_DIR, exist_ok=True)
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

    print("Loading data...")
    with open(JSON_PATH, "r") as f:
        json_load = json.load(f)
    json_dict = {str(i['reaction_id']): i for i in json_load} if isinstance(json_load, list) else json_load
    pocket_dict = torch.load(PT_PATH, weights_only=False)

    df = pd.read_csv(FILTER_CSV_PATH)
    blacklist = set(df['subfolder'].astype(str).unique())

    valid_ids = [
        rid for rid in json_dict
        if rid in pocket_dict
    ]

    random.seed(42)
    random.shuffle(valid_ids)
    valid_ids = valid_ids[:int(len(valid_ids) * config.data_fraction)]
    n_blacklist = sum(1 for rid in valid_ids if rid in blacklist)
    print(f"[INFO] dataset size = {len(valid_ids)} ({config.data_fraction * 100:.1f}%), "
          f"no_pocket (blacklist) = {n_blacklist}")

    # 固定 train/val/test 划分（所有模式共用，避免划分差异干扰消融对比）
    train_ids, tmp_ids = train_test_split(valid_ids, test_size=0.2, random_state=42)
    val_ids, test_ids = train_test_split(tmp_ids, test_size=0.5, random_state=42)
    print(f"Train {len(train_ids)} | Val {len(val_ids)} | Test {len(test_ids)}")

    modes = config.fusion_modes_to_run
    seeds = config.seeds
    total_runs = len(modes) * len(seeds)
    print(f"\n  消融模式: {len(modes)}  种子数: {len(seeds)}  总实验数: {total_runs}")
    print(f"  Modes: {modes}")
    print(f"  Seeds: {seeds}\n")

    # 收集结果
    all_results = []  # [(mode, seed, best_epoch, val_r2, test_r2), ...]

    run_idx = 0
    for seed in seeds:
        for mode in modes:
            run_idx += 1
            set_seed(seed)

            log_path = os.path.join(LOG_DIR, f"train_{mode}_seed{seed}.log")
            with teeing_stdout(log_path):
                print(f"\n{'=' * 80}")
                print(f"  [{run_idx}/{total_runs}] mode={mode}  seed={seed}")
                print(f"{'=' * 80}")
                best_val, best_test, best_epoch = run_single_experiment(
                    mode, seed, json_dict, pocket_dict,
                    train_ids, val_ids, test_ids, device, blacklist,
                )

            all_results.append((mode, seed, best_epoch, best_val, best_test))
            print(f"  [{run_idx}/{total_runs}] mode={mode} seed={seed}  done "
                  f"(val={best_val:.4f} test={best_test:.4f})\n")

    # ===== 汇总 CSV =====
    import csv
    summary_path = os.path.join(LOG_DIR, "ablation_summary_2.csv")
    with open(summary_path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["mode", "seed", "best_epoch", "val_R2", "test_R2"])
        for r in all_results:
            w.writerow(r)

    # ===== 按 mode 聚合 mean ± std =====
    from collections import defaultdict
    agg = defaultdict(list)
    for mode, seed, ep, val, test in all_results:
        agg[mode].append((val, test))

    agg_path = os.path.join(LOG_DIR, "ablation_aggregated_2.csv")
    with open(agg_path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["mode", "val_R2_mean", "val_R2_std", "test_R2_mean", "test_R2_std"])
        for mode in modes:
            vals = agg[mode]
            val_mean = np.mean([v[0] for v in vals])
            val_std = np.std([v[0] for v in vals])
            test_mean = np.mean([v[1] for v in vals])
            test_std = np.std([v[1] for v in vals])
            w.writerow([mode, f"{val_mean:.4f}", f"{val_std:.4f}",
                        f"{test_mean:.4f}", f"{test_std:.4f}"])

    print(f"\n  汇总 CSV 已保存:")
    print(f"    逐条: {summary_path}")
    print(f"    聚合: {agg_path}")
    print("\n  所有消融实验完成。")


if __name__ == "__main__":
    main()
