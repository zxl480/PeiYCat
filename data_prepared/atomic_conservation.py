import json
from rdkit import Chem
from collections import Counter



def write_utf_8_sig(file_name, data):
    print("------存储{}中".format(file_name))
    with open(file_name, 'w', encoding='utf-8-sig') as file:
        json.dump(data, file, indent=2, ensure_ascii=False)
    print("------存储完成")

# 加载JSON数据
with open('./data/expand_smile_remaining.json', 'r', encoding='utf-8-sig') as f:
    data = json.load(f)

# 移除分号的函数
def remove_semicolons(smiles):
    return smiles.replace(";", "")


# 使用 RDKit 计算原子计数
def get_atomic_counts(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    atoms = mol.GetAtoms()
    atom_counts = Counter([atom.GetSymbol() for atom in atoms])
    return atom_counts


# 比较底物和产物的原子是否守恒
def check_atom_conservation(substrate_smiles, product_smiles):
    # substrate_smiles = remove_semicolons(substrate_smiles)
    # product_smiles = remove_semicolons(product_smiles)
    substrate_counts = Counter()
    product_counts = Counter()
    for sub in substrate_smiles:
        # if sub == '[H+]':
        #     continue
        # print(sub)
        _count = get_atomic_counts(sub)
        if _count is None:
            return False, Counter(), Counter()
        substrate_counts += _count
    for pro in product_smiles:
        # if pro == '[H+]':
        #     continue
        _count = get_atomic_counts(pro)
        if _count is None:
            return False, Counter(), Counter()
        product_counts += _count

    return substrate_counts == product_counts, substrate_counts, product_counts

match = 0
unMatch = 0
res = {}
# 检查每个反应
with open('./data/atomic_conservation.txt', 'w') as f:
    for key, value in data.items():
        substrate_smiles = value["SubstrateSmiles"].split(';')
        product_smiles = value["ProductSmiles"].split(';')

        is_conserved, substrate_counts, product_counts = check_atom_conservation(substrate_smiles, product_smiles)

        if not is_conserved:
            f.write(f"unmatch Key: {key}\t")
            f.write(f"Substrate: {substrate_counts}\t")
            f.write(f"Product: {product_counts}\t")
            f.write("Atom conservation is NOT maintained.\n")
            unMatch += 1
        else:
            # print(f"Key: {key} - Atom conservation is maintained.\n")
            # f.write(f"match Key: {key}")
            # f.write(f"Substrate Atomic Counts: {substrate_counts}")
            # f.write(f"Product Atomic Counts: {product_counts}")
            # f.write("Atom conservation is NOT maintained.\n")
            match += 1
            res[key] = value

write_utf_8_sig('./data/atomic_conservation.json', res)
print(f"Match: {match}")
print(f"UnMatch: {unMatch}")
# Match: 17934
# UnMatch: 1164

# Match: 17904
# UnMatch: 1164

# Match: 18305
# UnMatch: 1181