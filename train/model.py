import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GCNConv, global_mean_pool, global_max_pool
from torch_geometric.nn import MessagePassing
from torch_geometric.utils import add_self_loops, degree


# ---------------- EGNN (口袋3D空间拓扑提取器) ----------------
class EGNNLayer(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.e = nn.Sequential(nn.Linear(d * 2 + 1, d), nn.SiLU(), nn.Linear(d, d))
        self.n = nn.Sequential(nn.Linear(d * 2, d), nn.SiLU(), nn.Linear(d, d))
        self.c = nn.Sequential(nn.Linear(d, 1), nn.Sigmoid())

    def forward(self, h, x, e):
        i, j = e
        dist = torch.norm(x[i] - x[j], dim=-1, keepdim=True) + 1e-8
        m = self.e(torch.cat([h[i], h[j], dist], -1))
        mi = torch.zeros_like(h)
        mi.index_add_(0, i, m)
        h = h + self.n(torch.cat([h, mi], -1))
        dx = (x[i] - x[j]) * self.c(m)
        dxi = torch.zeros_like(x)
        dxi.index_add_(0, i, dx)
        return h, x + dxi


class PocketEGNN(nn.Module):
    def __init__(self, node_dim, hid, depth):
        super().__init__()
        self.inp = nn.Linear(node_dim, hid)
        self.layers = nn.ModuleList([EGNNLayer(hid) for _ in range(depth)])
        self.att = nn.Sequential(nn.Linear(hid, hid // 2), nn.SiLU(), nn.Linear(hid // 2, 1))
        self.out = nn.Sequential(nn.Linear(hid, hid), nn.SiLU(), nn.Linear(hid, hid))

    def forward(self, h, pos, e, b):
        h = self.inp(h)
        for l in self.layers:
            h, pos = l(h, pos, e)

        a = torch.exp(self.att(h))
        d = torch.zeros(b.max() + 1, 1, device=h.device)
        d.index_add_(0, b, a)
        a = a / (d[b] + 1e-8)

        out = torch.zeros(b.max() + 1, h.size(1), device=h.device)
        out.index_add_(0, b, a * h)
        return self.out(out)


# ---------------- 反应双端演变特征提取模块 ----------------
class ReactionEvolutionExtractor(nn.Module):
    def __init__(self, node_in_dim, reaction_hidden):
        super().__init__()
        self.conv1 = GCNConv(node_in_dim, reaction_hidden)
        self.conv2 = GCNConv(reaction_hidden, reaction_hidden)

    def _focused_pool(self, target_feat, mask, batch, num_graphs):
        """中心原子聚焦池化"""
        if mask.sum() > 0:
            feat_focused = target_feat[mask]
            batch_focused = batch[mask]
            mean_pool = global_mean_pool(feat_focused, batch_focused, size=num_graphs)
            max_pool = global_max_pool(feat_focused, batch_focused, size=num_graphs)
        else:
            mean_pool = global_mean_pool(target_feat, batch, size=num_graphs)
            max_pool = global_max_pool(target_feat, batch, size=num_graphs)
        return torch.cat([mean_pool, max_pool], dim=1)

    def _global_pool(self, target_feat, batch, num_graphs):
        """全原子池化"""
        mean_pool = global_mean_pool(target_feat, batch, size=num_graphs)
        max_pool = global_max_pool(target_feat, batch, size=num_graphs)
        return torch.cat([mean_pool, max_pool], dim=1)

    def forward(self, re_x, re_edge, re_batch, pr_x, pr_edge, active_modules, num_graphs):
        pool = {}
        num_nodes_total = re_x.size(0)

        # 1. 计算反应中心掩码 (特征变化 或 拓扑/度数变化)
        feat_changed = ~torch.isclose(re_x, pr_x, atol=1e-5).all(dim=-1)
        deg_reac = degree(re_edge[0], num_nodes=num_nodes_total, dtype=torch.float32)
        deg_prod = degree(pr_edge[0], num_nodes=num_nodes_total, dtype=torch.float32)
        topology_changed = ~torch.isclose(deg_reac, deg_prod, atol=1e-1)
        center_mask = feat_changed | topology_changed

        # 2. 演变图卷积特征提取
        h_reac = torch.relu(self.conv1(re_x, re_edge))
        h_reac = torch.relu(self.conv2(h_reac, re_edge))

        h_prod = torch.relu(self.conv1(pr_x, pr_edge))
        h_prod = torch.relu(self.conv2(h_prod, pr_edge))

        # 3. 按需进行双流池化拼接
        if "reaction" in active_modules:
            pool["reaction"] = torch.cat([
                self._focused_pool(h_reac, center_mask, re_batch, num_graphs),
                self._global_pool(h_reac, re_batch, num_graphs),
            ], dim=1)

        if "diff" in active_modules:
            h_diff = h_prod - h_reac
            h_diff_abs = torch.abs(h_diff)
            pool["diff"] = torch.cat([
                self._focused_pool(h_diff_abs, center_mask, re_batch, num_graphs),
                self._global_pool(h_diff_abs, re_batch, num_graphs),
            ], dim=1)

        return pool


# ---------------- 多模态融合网络 (Reaction Model) ----------------
class ReactionModel(nn.Module):
    def __init__(self, cfg):
        super().__init__()
        self.cfg = cfg

        self.node_in_dim = 32
        self.reaction_hidden = 64

        # 1. 反应双端演变特征网络 (已抽离为独立类)
        self.reaction_extractor = ReactionEvolutionExtractor(self.node_in_dim, self.reaction_hidden)

        # 2. 空间三维晶体口袋网络
        self.pocket = PocketEGNN(1280, cfg.pocket_hidden, cfg.pocket_depth)

        # 3. 环境因数感应器
        self.ph = nn.Sequential(nn.Linear(1, 8), nn.LayerNorm(8), nn.ReLU())
        self.temp = nn.Sequential(nn.Linear(1, 8), nn.LayerNorm(8), nn.ReLU())

        # 双流池化: focused(中心原子) + global(全原子), 各 128 维 → 256 维
        self.rdim = self.reaction_hidden * 4

        self.dim = {
            "esm": 1280,
            "reaction": self.rdim,
            "diff": self.rdim,
            "pocket": cfg.pocket_hidden
        }

        self.map = {
            "all": ["esm", "reaction", "diff", "pocket"],
            "esm_only": ["esm"],
            "pocket_only": ["pocket"],
            "reaction_only": ["reaction"],
            "diff_only": ["diff"],
            "reaction_diff": ["reaction", "diff"],
            "no_reaction": ["esm", "diff", "pocket"],
            "no_pocket": ["esm", "reaction", "diff"],
            "no_diff": ["esm", "reaction", "pocket"],
            "no_esm": ["reaction", "diff", "pocket"],
            "esm_pocket": ["esm", "pocket"],
            "esm_pocket_reaction": ["esm", "reaction", "pocket"],
            "esm_pocket_diff": ["esm", "reaction", "diff"],
        }

        self._build()

    def _dim(self):
        return sum(self.dim[k] for k in self.map[self.cfg.fusion_mode]) + 16

    def _build(self):
        d = self._dim()
        self.fnn = nn.Sequential(
            nn.Linear(d, 2048), nn.ReLU(), nn.Dropout(0.2),
            nn.Linear(2048, 1024), nn.ReLU(), nn.Dropout(0.2),
            nn.Linear(1024, 512), nn.ReLU(), nn.Dropout(0.2),
            nn.Linear(512, 128), nn.ReLU(),
            nn.Linear(128, 1)
        )




    def forward(self, re_x, re_edge, re_batch, pr_x, pr_edge, px, pp, pe, pi, esm, ph, temp, pocket_mask=None):
        active_modules = self.map[self.cfg.fusion_mode]
        pool = {}
        num_graphs = int(re_batch.max() + 1)

        # 调用抽离出的反应物/产物特征演变网络
        if "reaction" in active_modules or "diff" in active_modules:
            reaction_pools = self.reaction_extractor(
                re_x, re_edge, re_batch, pr_x, pr_edge, active_modules, num_graphs
            )
            pool.update(reaction_pools)

        if "pocket" in active_modules:
            pool["pocket"] = self.pocket(px, pp, pe, pi)
            if pocket_mask is not None:
                # 注释解答: pocket_mask 为 [64] 维布尔或整型张量，.float() 转为浮点数，
                # .unsqueeze(1) 将形状扩充为 [64, 1]，通过广播机制与 [64, pocket_hidden] 逐元素相乘完成掩码过滤。
                pool["pocket"] = pool["pocket"] * pocket_mask.float().unsqueeze(1)

        if "esm" in active_modules:
            pool["esm"] = esm

        ph_feat = self.ph(ph.view(-1, 1))
        temp_feat = self.temp(temp.view(-1, 1))

        x = torch.cat([pool[k] for k in active_modules] + [ph_feat, temp_feat], dim=1)
        return self.fnn(x)