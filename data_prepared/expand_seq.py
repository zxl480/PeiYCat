import json
import hashlib
import numpy as np
import os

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


def request_uniprot(uniprot_entry_id):
    try:
        request_url = 'https://rest.uniprot.org/uniprotkb/{}.json'.format(uniprot_entry_id)
        response = requests.get(request_url)
        if response.status_code == 200:
            r = json.loads(response.content)
        else:
            r = None
    except Exception as e:
        print("uniprot_Id:{}请求失败".format(uniprot_entry_id))
        print(e.args)

        r = None
    return r

expandSeqPath = './data/expand_seq.json'
uniprotCachePath = './data/cache/uniprot_entry_cache.json'
processPath = './data/merge_brenda_sabio.json'
uniprot_entry_cache = read_utf_8_sig(uniprotCachePath)
process = read_utf_8_sig(processPath)
if os.path.exists(expandSeqPath):
    res = read_utf_8_sig(expandSeqPath)
else:
    res = {}

skip = 0
count = 0
uniprot_entry_cache_len = len(uniprot_entry_cache)

for key, value in process.items():
    if key in res:
        print("skip: " + key)
        continue

    uni_id = value['UniprotID']
    seq_id = 'sequence'
    if uni_id not in uniprot_entry_cache.keys():
        uniprot_entry_cache[uni_id] = request_uniprot(uni_id)

    if uniprot_entry_cache[uni_id] is None or 'sequence' not in uniprot_entry_cache[uni_id].keys():
        skip += 1
        value[seq_id] = ''
        continue
    value[seq_id] = uniprot_entry_cache[uni_id]['sequence']['value']
    res[key] = value
    print(key + '---' + uni_id)
    count += 1
    if count % 2000 == 0:
        print('------正在存储res....')
        write_utf_8_sig(expandSeqPath, res)
        print("------存储完成res")
    if len(uniprot_entry_cache) - uniprot_entry_cache_len >= 1000:
        print('------正在存储cache....')
        print('cache增加了{}条数据'.format(len(uniprot_entry_cache) - uniprot_entry_cache_len))
        write_utf_8_sig(uniprotCachePath, uniprot_entry_cache)
        uniprot_entry_cache_len = len(uniprot_entry_cache)
        print("------存储完成cache")

if uniprot_entry_cache_len != len(uniprot_entry_cache):
    write_utf_8_sig(uniprotCachePath, uniprot_entry_cache)
write_utf_8_sig(expandSeqPath, res)

print("完成{}条数据处理，{}条跳过".format(len(res), skip))
#  完成33380条数据处理，281条跳过
# 完成33313条数据处理，281条跳过
# 完成33232条数据处理，281条跳过（更改系数）