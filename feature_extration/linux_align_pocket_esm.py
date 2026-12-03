import os
import json
import torch
import pandas as pd
import numpy as np
from Bio.PDB import PDBParser
from Bio import pairwise2
from esm import pretrained

# =========================
# 路径配置 (保持不变)
# =========================
ENZYME_DATA_FILE = "./data/atomic_conservation.json"
POCKET_CSV = "./data/260716_three_pocket_validation_diffdock_no_cofactor_pocket.csv"
OUTPUT_PT_FILE = "./data/prepared_with_pocket_alignment.pt"
ERROR_LOG_FILE = "./data/pocket_alignment_esm_errors.json"

# PDB 目录：向外跳 2 层到 3_DiffDock，上传服务器后按实际布局修改
DIFFDOCK_DIR = "../Data/pocket/DiffDock"
PDB_DIRS = [
    os.path.join(DIFFDOCK_DIR, "AlphaFoldFiles"),
    os.path.join(DIFFDOCK_DIR, "AlphaFoldFiles_mutant"),
    os.path.join(DIFFDOCK_DIR, "PCSB_PDB_Files"),
    os.path.join(DIFFDOCK_DIR, "PCSB_PDB_Files_mutant"),
]

MATCH_THRESHOLD = 1
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}
ESM_CACHE = {}


def resolve_pdb(pdb_path):
    if not pdb_path: return None
    pdb_path = pdb_path.strip().replace('"', '').replace("'", "")
    if os.path.exists(pdb_path): return pdb_path
    pdb_name = os.path.basename(pdb_path)
    for d in PDB_DIRS:
        candidate = os.path.join(d, pdb_name)
        if os.path.exists(candidate): return candidate
    return None


def get_pdb_sequence_and_coords(pdb_file):
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("protein", pdb_file)
    except:
        return None, {}
    pdb_seq_list = []
    for model in structure:
        for chain in model:
            for residue in chain:
                hetero_flag, res_id, _ = residue.id
                if hetero_flag != " " or "CA" not in residue: continue
                resname = residue.resname
                if resname not in THREE_TO_ONE: continue
                pdb_seq_list.append((THREE_TO_ONE[resname], chain.id, res_id, residue["CA"].coord))
    if not pdb_seq_list: return None, []
    full_pdb_seq = "".join([x[0] for x in pdb_seq_list])
    return full_pdb_seq, pdb_seq_list


def align_and_map(fasta_seq, pdb_info):
    pdb_str = "".join([x[0] for x in pdb_info])
    alignments = pairwise2.align.globalms(fasta_seq, pdb_str, 2, -1, -0.5, -0.1)
    if not alignments: return {}
    best_al = alignments[0]
    al_fasta, al_pdb = best_al[0], best_al[1]
    mapping = {}
    f_idx, p_idx = 0, 0
    for char_f, char_p in zip(al_fasta, al_pdb):
        if char_f != "-" and char_p != "-":
            mapping[p_idx] = f_idx
            f_idx += 1
            p_idx += 1
        elif char_f == "-":
            p_idx += 1
        elif char_p == "-":
            f_idx += 1
    return mapping


def main():
    print(f"[*] Starting Alignment-Based Process (V2). Device: {device}")
    esm_model, alphabet = pretrained.esm2_t33_650M_UR50D()
    batch_converter = alphabet.get_batch_converter()
    esm_model = esm_model.to(device).eval()

    with open(ENZYME_DATA_FILE, "r", encoding="utf-8-sig") as f:
        enzyme_data = json.load(f)
    df_pocket = pd.read_csv(POCKET_CSV)
    # 将口袋数据转为字典，注意处理 NaN
    pocket_map = {str(row["pdb_id"]): row["pocket_residues_final"] for _, row in df_pocket.iterrows()}

    final_dict = {}
    error_log = []
    all_keys = list(enzyme_data.keys())

    for idx, reaction_id in enumerate(all_keys):
        enzyme = enzyme_data[reaction_id]
        pdb_file = resolve_pdb(enzyme.get("pdbFile"))
        if not pdb_file: continue

        pdb_id = os.path.basename(pdb_file).replace(".pdb", "")
        pocket_res_str = pocket_map.get(pdb_id)

        # --- 修复位置：增加对 NaN (float) 的检查 ---
        if not pocket_res_str or pd.isna(pocket_res_str):
            error_log.append({"id": reaction_id, "type": "MissingPocketData", "pdb": pdb_id})
            continue

        pdb_str, pdb_info = get_pdb_sequence_and_coords(pdb_file)
        if not pdb_str: continue

        pocket_residues = []
        try:
            for item in str(pocket_res_str).split(","):
                parts = item.strip().split("_")
                if len(parts) == 3: pocket_residues.append((parts[0], int(parts[1])))
        except Exception as e:
            error_log.append({"id": reaction_id, "type": "PocketParseError", "msg": str(e)})
            continue

        primary_seq = enzyme.get("mutant") or enzyme.get("chain")
        fallback_seq = enzyme.get("sequence")

        best_match = None
        for seq_type, current_fasta in [("Primary", primary_seq), ("Fallback", fallback_seq)]:
            if not current_fasta: continue

            mapping = align_and_map(current_fasta, pdb_info)
            if not mapping: continue

            p_embs, p_coords = [], []
            matched_count = 0

            if current_fasta in ESM_CACHE:
                fasta_embs = ESM_CACHE[current_fasta]
            else:
                _, _, tokens = batch_converter([("ptr", current_fasta)])
                with torch.no_grad():
                    res = esm_model(tokens.to(device), repr_layers=[33])["representations"][33][0, 1:-1].cpu()
                fasta_embs = res
                ESM_CACHE[current_fasta] = fasta_embs

            for p_chain, p_res_id in pocket_residues:
                for i, (char, c_id, r_id, coord) in enumerate(pdb_info):
                    if c_id == p_chain and r_id == p_res_id:
                        if i in mapping:
                            f_idx = mapping[i]
                            p_embs.append(fasta_embs[f_idx])
                            p_coords.append(torch.tensor(coord))
                            matched_count += 1
                        break

            if len(pocket_residues) > 0 and (matched_count / len(pocket_residues)) >= MATCH_THRESHOLD:
                best_match = {
                    "global_esm": fasta_embs.mean(0).half(),
                    "pocket_embeddings": torch.stack(p_embs).half(),
                    "pocket_coords": torch.stack(p_coords).float(),
                    "sequence": current_fasta,
                    "match_rate": round(matched_count / len(pocket_residues), 3)
                }
                break

        if best_match:
            final_dict[reaction_id] = best_match
        else:
            error_log.append({"id": reaction_id, "type": "AlignFailed", "pdb": pdb_id})

        if (idx + 1) % 50 == 0:
            torch.save(final_dict, OUTPUT_PT_FILE)
            print(f"Progress: {idx + 1}/{len(all_keys)} | Success: {len(final_dict)}")

    torch.save(final_dict, OUTPUT_PT_FILE)
    with open(ERROR_LOG_FILE, "w") as f:
        json.dump(error_log, f, indent=4)
    print(f"Finished. Success: {len(final_dict)}")


if __name__ == "__main__":
    main()