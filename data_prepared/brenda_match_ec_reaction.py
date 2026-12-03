import json

# 读取JSON文件
def read_json(file_path):
    with open(file_path, 'r', encoding='utf-8-sig') as f:
        return json.load(f)

# 写入JSON文件
def write_json(data, file_path):
    with open(file_path, 'w', encoding='utf-8-sig') as f:
        json.dump(data, f, indent=4, ensure_ascii=False)

# 主逻辑

def merge_jsons(json1, json2):
    result = {}

    for hash_key, entries1 in json1.items():
        # 如果 hash_key 存在于两个 JSON 文件中
        if hash_key in json2:
            entries2 = json2[hash_key]

            for entry1 in entries1:
                substrate1 = entry1.get("Substrate", "")

                for entry2 in entries2:
                    substrate2 = entry2.get("Substrate", "")

                    # 检查 json1 的 Substrate 是否包含在 json2 的 Substrate 中
                    if substrate1 and substrate1 in substrate2:
                        # 提取需要的字段
                        new_entry = {
                            "ECNumber": entry1["ECNumber"],
                            "UniprotID": entry1["UniprotID"],
                            "Organism": entry1["Organism"],
                            "kcat": entry1["kcat"],
                            "unit": "s^(-1)",
                            "commentary": entry1.get("commentary", ""),
                            "Reaction": entry2.get("Reaction", entry2.get("reaction", "")),
                            "Substrate": entry2["Substrate"],
                            "Product": entry2["Product"]
                        }

                        # 添加到结果中
                        result.setdefault(hash_key, []).append(new_entry)

    return result

# 文件路径
json1_path = "./data/brenda_filter_ec_data.json"
json2_path = "./data/brenda_filter_reaction_data.json"
output_path = "./data/brenda_match_ec_reaction.json"

# 运行代码
if __name__ == "__main__":
    # 读取 JSON 文件
    json1_data = read_json(json1_path)
    json2_data = read_json(json2_path)

    # 合并数据
    merged_data = merge_jsons(json1_data, json2_data)

    # 写入输出文件
    write_json(merged_data, output_path)

    print(f"Merged data has been written to {output_path}")
