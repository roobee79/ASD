#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
AutismGAT: repeated family-level cross-validation (40 models)
-------------------------------------------------------------
Trains the GAT of the manuscript on the Korean discovery cohort with the
evaluation scheme reported in the Methods:

  * a held-out test set (20% of individuals, split by family) that is never
    used for training or model selection;
  * four family-level training/validation folds of the remaining individuals;
  * each fold repeated with 10 random seeds  ->  4 x 10 = 40 models.

The folds are fixed files; the seed sets the weight initialization and the
batch order only. Hyperparameters are fixed (no search is run here):
learning rate 6e-5, batch size 64, 12 hidden dimensions per head, 4 attention
heads in the input layer, 3 further single-head GAT layers, Adam, binary
cross-entropy, up to 1,000 epochs, early stopping on validation loss
(patience 200). The model with the lowest validation loss is evaluated on the
held-out test set.

Input files (under <root>/raw/):
  orih_v3_bi_fam_{train,val,test}sp{0,1,2,3}_sc_nca_ct_ent.csv   fold files
  st12_gene_ns.csv, Korean_ASD_WGS_v4_2186.ped, ko_info_ac2.csv  (see README)

Usage:
  python models/AutismGAT_family_cv.py                      # all 40 models
  python models/AutismGAT_family_cv.py --folds 0 --seeds 1  # one model

Output (under --out):
  models/fam_cv_bestmodel_fold{f}_seed{s}.pt     best state dict of each model
  family_cv_results_seed{s}_fold{f}.csv          one row per model
  A (fold, seed) pair that already has a result row is skipped, so the script
  can be run in parallel (one fold per GPU) or resumed.

Author: ERCSB
"""

import argparse
import copy
import glob
import os
import random
import time

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from torch import nn
from torch_geometric.data import Data, InMemoryDataset
from torch_geometric.loader import DataLoader
from torch_geometric.nn import GATConv, Linear, global_mean_pool
from torcheval.metrics.functional import binary_auroc, binary_auprc

from asd_final_dataset import from_gene_ver3

# ============================================================
# Configuration (values reported in the manuscript)
# ============================================================
CONFIG = dict(lr=6e-5, hid=12, batch=64, layer_count=3, num_heads=4)
N_FOLDS = 4
SEEDS = [5155, 7, 21, 42, 99, 1, 2, 3, 4, 5]
MAX_EPOCH = 1000
PATIENCE = 200
LOG_EVERY = 10
DEVICE = torch.device('cuda:0' if torch.cuda.is_available() else 'cpu')


def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def load_processed(path):
    try:
        return torch.load(path, weights_only=False)
    except TypeError:          # torch versions without the weights_only argument
        return torch.load(path)


# ============================================================
# Dataset: one family-level fold (train / val / test)
# ============================================================
class FamilyFoldDataset(InMemoryDataset):
    """Graph dataset for one split of one family-level fold."""

    def __init__(self, root, split, fold, transform=None, pre_transform=None):
        assert split in ('train', 'val', 'test')
        self._split = split
        self._fold = int(fold)
        super().__init__(root, transform, pre_transform)
        self.data, self.slices = load_processed(self.processed_paths[0])

    @property
    def raw_file_names(self):
        return [
            f'orih_v3_bi_fam_{self._split}sp{self._fold}_sc_nca_ct_ent.csv',  # variant matrix of this split
            'st12_gene_ns.csv',                # gene-gene interactions
            'Korean_ASD_WGS_v4_2186.ped',      # pedigree
            'ko_info_ac2.csv',                 # ASD affection status (AC_check)
        ]

    @property
    def processed_file_names(self):
        return [f'GACorih_v3_bi_fam_{self._split}sp{self._fold}_st12_nca_sc_deg.pt']

    def process(self):
        variant_df = pd.read_csv(self.raw_paths[0], low_memory=False)
        graph_df = pd.read_csv(self.raw_paths[1], index_col=0, dtype='str')
        ped_df = pd.read_csv(self.raw_paths[2], sep=' ', header=None, low_memory=False)
        patient_df = pd.read_csv(self.raw_paths[3], index_col=0)

        ped_df.columns = ['fam_id', 's', 'f_id', 'm_id', 'sex', 'pheno']
        ped_patient_df = pd.merge(ped_df, patient_df, how='left')
        ped_patient_df['AC_check'] = ped_patient_df['AC_check'].fillna(0).replace(2, 0)
        ped_variant_df = pd.merge(ped_patient_df, variant_df)

        gene_edge = from_gene_ver3(ped_variant_df, graph_df)
        data_list = []
        for idx in range(len(ped_variant_df)):
            s_data = ped_variant_df.s.iloc[idx]
            y_data = torch.tensor(ped_variant_df['AC_check'][idx]).view(1, 1).float()
            x_data = torch.FloatTensor(ped_variant_df.iloc[idx, 9:]).view(-1, 1)
            data_list.append(Data(x=x_data, y=y_data, edge_index=gene_edge, s=s_data))

        data, slices = self.collate(data_list)
        torch.save((data, slices), self.processed_paths[0])


# ============================================================
# Model (identical to AutismGAT_stable.py)
# ============================================================
class GCN(torch.nn.Module):
    def __init__(self, hidden_channels, layer_count, num_heads):
        super().__init__()
        # input layer: num_heads attention heads, concatenated
        self.conv1 = GATConv(1, hidden_channels, heads=num_heads)
        # layer_count further single-head layers
        self.conv2 = nn.ModuleList([
            GATConv(in_channels=hidden_channels * num_heads,
                    out_channels=hidden_channels * num_heads)
            for _ in range(layer_count)
        ])
        if hidden_channels == 1:
            hidden_layer_size = 1
        else:
            hidden_layer_size = int(hidden_channels * num_heads / 2)
        self.lin1 = Linear(hidden_channels * num_heads, hidden_layer_size, weight_initializer='glorot')
        self.lin2 = Linear(hidden_layer_size, int(hidden_layer_size / 2), weight_initializer='glorot')
        self.lin3 = Linear(int(hidden_layer_size / 2), 1, weight_initializer='glorot')

    def forward(self, data):
        x, edge_index = data.x, data.edge_index
        x = F.gelu(self.conv1(x, edge_index))
        attn_weights = None
        for layer in self.conv2:
            x, attn_weights = layer(x, edge_index, return_attention_weights=True)
            x = F.gelu(x)
        x = global_mean_pool(x, data.batch)     # readout: mean over genes
        x = F.gelu(self.lin1(x))
        x = F.gelu(self.lin2(x))
        out = torch.sigmoid(self.lin3(x))
        return out, attn_weights


class EarlyStopping:
    def __init__(self, patience=200):
        self.loss = np.inf
        self.patience = 0
        self.patience_limit = patience

    def step(self, loss):
        if self.loss > loss:
            self.loss = loss
            self.patience = 0
        else:
            self.patience += 1

    def is_stop(self):
        return self.patience >= self.patience_limit


# ============================================================
# Training and evaluation of one model
# ============================================================
def evaluate(model, loader, criterion):
    model.eval()
    epoch_loss, preds, labels = 0.0, [], []
    with torch.no_grad():
        for i, data in enumerate(loader):
            out, _ = model(data.to(DEVICE))
            epoch_loss += criterion(out, data.y).item()
            preds.append(out.cpu())
            labels.append(data.y.cpu())
    p, y = torch.cat(preds), torch.cat(labels)
    acc = ((p > 0.5).float() == y).float().mean().item()
    auroc = binary_auroc(p.reshape(-1), y.reshape(-1)).mean().item()
    auprc = binary_auprc(p.reshape(-1), y.reshape(-1)).mean().item()
    return epoch_loss / (i + 1), acc, auroc, auprc


def run_fold(root, fold, seed, cfg, model_dir):
    set_seed(seed)
    train_ds = FamilyFoldDataset(root, 'train', fold)
    val_ds = FamilyFoldDataset(root, 'val', fold)
    test_ds = FamilyFoldDataset(root, 'test', fold)
    train_loader = DataLoader(train_ds, batch_size=cfg['batch'], shuffle=True)
    val_loader = DataLoader(val_ds, batch_size=cfg['batch'])
    test_loader = DataLoader(test_ds, batch_size=cfg['batch'])

    model = GCN(cfg['hid'], cfg['layer_count'], cfg['num_heads']).to(DEVICE)
    optimizer = torch.optim.Adam(model.parameters(), lr=cfg['lr'])
    criterion = nn.BCELoss()
    early = EarlyStopping(patience=PATIENCE)

    best_val_loss, best_epoch = np.inf, 0
    best_state = copy.deepcopy(model.state_dict())
    t0 = time.time()
    for epoch in range(MAX_EPOCH):
        model.train()
        for data in train_loader:
            out, _ = model(data.to(DEVICE))
            loss = criterion(out, data.y)
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
        val_loss, _, val_auroc, _ = evaluate(model, val_loader, criterion)
        is_best = val_loss < best_val_loss
        if is_best:
            best_val_loss, best_epoch = val_loss, epoch
            best_state = copy.deepcopy(model.state_dict())
        if is_best or epoch % LOG_EVERY == 0:
            print(f'  [fold {fold} | seed {seed}] epoch {epoch:4d}  train loss {loss.item():.4f}  '
                  f'val loss {val_loss:.4f}  val AUROC {val_auroc:.4f}  '
                  f'(best epoch {best_epoch}, {time.time() - t0:.0f}s)', flush=True)
        early.step(val_loss)
        if early.is_stop():
            break

    # evaluate the model with the lowest validation loss
    model.load_state_dict(best_state)
    _, train_acc, train_auroc, train_auprc = evaluate(model, DataLoader(train_ds, batch_size=cfg['batch']), criterion)
    _, val_acc, val_auroc, val_auprc = evaluate(model, val_loader, criterion)
    _, test_acc, test_auroc, test_auprc = evaluate(model, test_loader, criterion)
    torch.save(best_state, os.path.join(model_dir, f'fam_cv_bestmodel_fold{fold}_seed{seed}.pt'))
    print(f'  [fold {fold} | seed {seed}] stopped at epoch {epoch} (best {best_epoch})  '
          f'test acc {test_acc:.4f} | AUROC {test_auroc:.4f} | AUPRC {test_auprc:.4f}', flush=True)
    return dict(fold=fold, seed=seed, stop_epoch=epoch, best_epoch=best_epoch,
                train_acc=train_acc, train_auroc=train_auroc, train_auprc=train_auprc,
                val_acc=val_acc, val_auroc=val_auroc, val_auprc=val_auprc,
                test_acc=test_acc, test_auroc=test_auroc, test_auprc=test_auprc)


# ============================================================
# Main
# ============================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='./data/bapdata/', help='dataset root (contains raw/ and processed/)')
    ap.add_argument('--out', default='./family_cv', help='output directory')
    ap.add_argument('--folds', type=int, nargs='+', default=list(range(N_FOLDS)))
    ap.add_argument('--seeds', type=int, nargs='+', default=SEEDS)
    args = ap.parse_args()

    model_dir = os.path.join(args.out, 'models')
    os.makedirs(model_dir, exist_ok=True)
    print(f'device={DEVICE}  config={CONFIG}  folds={args.folds}  seeds={args.seeds}')

    for seed in args.seeds:
        for fold in args.folds:
            res_csv = os.path.join(args.out, f'family_cv_results_seed{seed}_fold{fold}.csv')
            if os.path.exists(res_csv):
                print(f'  [fold {fold} | seed {seed}] result exists, skipped', flush=True)
                continue
            row = run_fold(args.root, fold, seed, CONFIG, model_dir)
            pd.DataFrame([row]).to_csv(res_csv, index=False)

    parts = [pd.read_csv(f) for f in glob.glob(os.path.join(args.out, 'family_cv_results_seed*_fold*.csv'))]
    if parts:
        df = pd.concat(parts).drop_duplicates(['fold', 'seed'], keep='last')
        print(f'\nFamily-level cross-validation summary ({len(df)} models), mean +/- SD')
        for split in ('train', 'val', 'test'):
            print('  ' + '   '.join(f'{split}_{m} {df[f"{split}_{m}"].mean():.4f} +/- {df[f"{split}_{m}"].std(ddof=1):.4f}'
                                    for m in ('acc', 'auroc', 'auprc')))


if __name__ == '__main__':
    main()
