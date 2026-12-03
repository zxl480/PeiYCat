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

smilesCachePath = './data/merge_smile_sources.json'

resPath = './data/expand_smile_remaining.json'
expandSeqDataPath = './data/cut_duplication.json'
smilesCache = read_utf_8_sig(smilesCachePath)
seqData = read_utf_8_sig(expandSeqDataPath)
if os.path.exists(resPath):
    res = read_utf_8_sig(resPath)
else:
    res = {}

noFind = 0
count = 0
for key, val in seqData.items():
    if key in res.keys():
        print('skip {}'.format(key))
        continue
    print(key)
    SubstrateSmiles = []
    for sub in val['Substrate'].split(';'):
        if sub in smilesCache.keys():
            SubstrateSmiles.append(smilesCache[sub])
        else:
            SubstrateSmiles.append("")
    if '' in SubstrateSmiles or len(SubstrateSmiles) == 0:
        noFind += 1
        continue
    ProductSmiles = []
    for pro in val['Product'].split(';'):
        if pro in smilesCache.keys():
            ProductSmiles.append(smilesCache[pro])
        else:
            ProductSmiles.append("")

    if '' in ProductSmiles or len(ProductSmiles) == 0:
        noFind += 1
        continue

    val['SubstrateSmiles'] = ';'.join(SubstrateSmiles)
    val['ProductSmiles'] = ';'.join(ProductSmiles)
    res[key] = val
    count += 1

write_utf_8_sig(resPath, res)

print("一共有数据{}; 有{}找不到".format(len(res), noFind))
#  一共有数据19098; 有7185找不到
# 一共有数据19068; 有7156找不到
# 一共有数据19486; 有6684找不到
