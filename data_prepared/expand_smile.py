import json
import os
import time

import requests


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
resPath = './data/expand_smile.json'
expandSeqDataPath = './data/expand_seq.json'
smilesCache1 = read_utf_8_sig(smilesCachePath1)
smilesCache2 = read_utf_8_sig(smilesCachePath2)
seqData = read_utf_8_sig(expandSeqDataPath)
if os.path.exists(resPath):
    res = read_utf_8_sig(resPath)
else:
    res = {}


def request_smiles1(name):
    try:
        url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s/property/CanonicalSMILES/TXT' % name
        req = requests.get(url)
        if req.status_code != 200:
            raise Exception("no found 1")
        else:
            smiles = req.content.splitlines()[0].decode()
    except Exception as e:
        print("r1----底物:{}请求失败".format(name))
        print(e.args)
        smiles = ""
    smilesCache1[name] = smiles


def request_smiles2(name):
    try:
        time.sleep(5.5)
        url1 = "https://cactus.nci.nih.gov/chemical/structure/{}/smiles".format(name)
        req1 = requests.get(url1)
        if req1.status_code != 200:
            smiles = ""
        else:
            smiles = req1.text
    except Exception as e:
        print("r2----底物:{}请求失败".format(name))
        print(e.args)
        raise Exception('no found 2')
    smilesCache2[name] = smiles


noFind = 0
count = 0
for key, val in seqData.items():
    if key in res.keys():
        print('skip {}'.format(key))
        continue
    print(key)
    SubstrateSmiles = []
    for sub in val['Substrate'].split(';'):
        if sub not in smilesCache1.keys():
            request_smiles1(sub)
        if smilesCache1[sub] != '':
            SubstrateSmiles.append(smilesCache1[sub])
        else:
            if sub not in smilesCache2.keys():
                request_smiles2(sub)
            SubstrateSmiles.append(smilesCache2[sub])

    if '' in SubstrateSmiles or len(SubstrateSmiles) == 0:
        noFind += 1
        continue

    ProductSmiles = []
    for pro in val['Product'].split(';'):
        if pro not in smilesCache1.keys():
            request_smiles1(pro)
        if smilesCache1[pro] != '':
            ProductSmiles.append(smilesCache1[pro])
        else:
            if pro not in smilesCache2.keys():
                request_smiles2(pro)
            ProductSmiles.append(smilesCache2[pro])

    if '' in ProductSmiles or len(ProductSmiles) == 0:
        noFind += 1
        continue

    val['SubstrateSmiles'] = ';'.join(SubstrateSmiles)
    val['ProductSmiles'] = ';'.join(ProductSmiles)
    res[key] = val
    count += 1
    # if count % 200 == 0:
    #     write_utf_8_sig(resPath, res)
    #     write_utf_8_sig(smilesCachePath1, smilesCache1)
    #     write_utf_8_sig(smilesCachePath2, smilesCache2)

write_utf_8_sig(resPath, res)
write_utf_8_sig(smilesCachePath1, smilesCache1)
write_utf_8_sig(smilesCachePath2, smilesCache2)

print("一共有数据{}; 有{}找不到".format(len(res), noFind))

# 一共有数据28480; 有11169找不到
# 一共有数据25477; 有10370找不到
# 一共有数据23293; 有9939找不到

