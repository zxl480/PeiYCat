import json
import time

import requests
from rdkit import Chem


def write_utf_8_sig(file_name, data):
    print("------存储{}中".format(file_name))
    with open(file_name, 'w', encoding='utf-8-sig') as file:
        json.dump(data, file, indent=2, ensure_ascii=False)
    print("------存储完成")


def read_utf_8_sig(file_name):
    with open(file_name, 'r', encoding='utf-8-sig') as file:
        data = json.load(file)
    return data

smilesCachePath1 = './data/cache/smiles_cache_pubchem.json'
smilesCachePath2 = './data/cache/smiles_cache_cactus.json'
smilesCachePath3 = './data/expand_smile_sabio.json'
resPath = './data/merge_smile_sources.json'
smilesCache1 = read_utf_8_sig(smilesCachePath1)
smilesCache2 = read_utf_8_sig(smilesCachePath2)
smilesCache3 = read_utf_8_sig(smilesCachePath3)

res = smilesCache1

for key, val in smilesCache2.items():
    if key in res:
        if res[key] == '':
            res[key] = val
        else:
            continue
    else:
        res[key] = val


for key, val in smilesCache3.items():
    if key in res:
        if res[key] == '':
            res[key] = val
        else:
            continue
    else:
        res[key] = val
count = 0
result = {}
for key, val in res.items():
    mol = Chem.MolFromSmiles(val)
    if mol is not None:
        val = Chem.MolToSmiles(mol, isomericSmiles=False)
    else:
        val = ''
    if val != "":
        count += 1

    result[key] = val

write_utf_8_sig(resPath, result)
print("smile {}".format(len(result)))
# smile 15686
print('smile not null {}/{}'.format(count, len(result)))
# smile not null 11177/15686

# smile 15693
# smile not null 11176/15693