
import json
import re


uniprot_pattern = re.compile(r"(?i)[,\s;]+|(?<!\w)(?i)and(?!\w)")

if __name__ == "__main__":
    input_file = "./data/sabio_filter_kcat.json"  # 你的原始 JSON 数据
    cache_file = "../merge/data/cache/uniprot_entry_cache.json"  # Uniprot 缓存
    output_file = "./data/sabio_split_uniprot.json"

    with open(input_file, 'r', encoding='utf-8-sig') as f:
        _data = json.load(f)

    with open(cache_file, 'r', encoding='utf-8-sig') as f:
        cache = json.load(f)

    # 过滤 kcat ≤ 0 的数据
    data = {k: v for k, v in _data.items() if float(v.get("kcat", 0)) > 0}

    result = {}
    for key, entry in data.items():
        if key == '36956':
            print(111)
        # uniprot_ids = list(set(entry["UniprotID"].split()))  # 去重
        uniprot_ids = list(set(uniprot_pattern.split(entry["UniprotID"])))
        enzyme_ids = []

        for uid in uniprot_ids:
            entry_info = cache.get(uid, {})
            if entry_info is None:
                continue
            # name_info = entry_info.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {})
            # protein_name = name_info.get("value", "")
            protein_desc = entry_info.get("proteinDescription", {})

            # 优先查找 recommendedName 的 fullName
            name_info = protein_desc.get("recommendedName", {}).get("fullName", {})
            protein_name = name_info.get("value", "")

            # 如果 recommendedName 不存在或为空，则查找 submissionNames
            if not protein_name:
                submission_names = protein_desc.get("submissionNames", [])
                if isinstance(submission_names, list) and submission_names:
                    # 取第一个 submissionName 的 fullName
                    name_info = submission_names[0].get("fullName", {})
                    protein_name = name_info.get("value", "")

            if "ase" in protein_name.lower():
                enzyme_ids.append(uid)

        if enzyme_ids:
            del entry["UniprotID"]
            final_uniprot = min(enzyme_ids)  # 取最小的 ID
            result[key] = {"UniprotID": final_uniprot, **entry}
            continue
        if len(uniprot_ids) == 1:
            result[key] = entry
            continue
        print(key)

    with open(output_file, 'w', encoding='utf-8') as f:
        json.dump(result, f, indent=4, ensure_ascii=False)

    print(f"处理完成，结果已保存至 {output_file}")
    print(f"处理完成{len(data)} - {len(result)}")
# 处理完成，结果已保存至 ./data/sabio_data_only_one_uniprotId.json
# 处理完成24631 - 24600

#
# 处理完成，结果已保存至 ./data/sabio_data_only_one_uniprotId.json
# 处理完成24631 - 24614