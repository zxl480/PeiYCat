
import json
import re

def update_substrate_product(json_data):
    coefficient_updates = 0  # 记录修改了系数的数据数
    for entry_id, entry in json_data.items():
        if entry_id =="5926":
            print(111)
        reaction = entry.get("Reaction", "")
        substrate = entry.get("Substrate", "")
        product = entry.get("Product", "")

        # 更新 Substrate
        updated_substrate = []
        for sub in substrate.split(";"):
            # match = re.search(rf'(?:^|\s)(\d*)\s*{re.escape(sub)}(?:\s|$)', sub)
            match = re.search(rf'^\s*(?:(\d+)\s+)?(.+?)\s*$', sub.strip())
            if match:
                # print("ersu  ror", sub)

                count = int(match.group(1)) if match.group(1) else 1
                if count > 1:  # 如果系数大于1，表示有修改
                    coefficient_updates += 1
                updated_substrate.extend([match.group(2)] * count)
            else:

                # print("error", sub)

                updated_substrate.append(sub)
        entry["Substrate"] = ";".join(updated_substrate)

        # 更新 Product
        updated_product = []
        for prod in product.split(";"):
            # match = re.search(rf'(?:^|\s)(\d*)\s*{re.escape(prod)}(?:\s|$)', prod.strip())
            match = re.search(rf'^\s*(?:(\d+)\s+)?(.+?)\s*$', prod.strip())
            if match:
                # print("ersuror  -", prod)

                count = int(match.group(1)) if match.group(1) else 1
                if count > 1:  # 如果系数大于1，表示有修改
                    coefficient_updates += 1
                updated_product.extend([match.group(2)] * count)
            else:
                # print(prod)
                # print("error", prod)

                updated_product.append(prod)
        entry["Product"] = ";".join(updated_product)

    return json_data, coefficient_updates


def clean_and_filter_data(json_data):
    # 需要清理的离子
    ions_to_remove = [
        "H+", "H2", "Cu+[side 1]", "Cu+[side 2]", "Ca2+", "Ca2+/cis", "Ca2+/trans",
        "Mg2+[side 1]", "Mg2+[side 2]", "Zn2+/out", "Zn2+/in", "Li+/in", "Li+/out", "n H+/in",
        "n H+/out", "H+[side1]", "H+[side2]", "n Li+/in", "n Li+/out", "Na+/in", "Na+/out", "Ca2+"
    ]

    # 需要删除整条数据的物质
    remove_reaction_items = [
        "Cl-", "HCl", "reduced [2Fe-2S] Ferredoxin", "Fe2+", "Fe3+", "Fe4+", "Fe5+", "Fe-coproporphyrin III", "Cu+",
        "Na+", "Na2S", "I-", "Mn2+", "MnO2+", "NH3", "SH-",
        "Hg2+", "Hg", "H2Se", "Mg2+", "C", "N", "K+", "Li+", "Zn2+", "Al3+", "Co3+", "Co", "Cr3+", "Cr6+",

    ]

    filtered_data = {}
    unknown_count = 0  # 记录删除的 "Unknown" 数据数
    ion_updates = 0  # 记录清除了离子的字段数
    removed_reaction_count = 0  # 记录因反应式删除的数据数
    removed_large_sub_pro_count = 0  # 记录因底物或产物过多删除的数据数

    for entry_id, entry in json_data.items():
        # 删除包含 'Unknown' 的数据
        if "Unknown" in entry.get("Substrate", "") or "Unknown" in entry.get("Product", ""):
            unknown_count += 1
            continue  # 跳过包含 "Unknown" 的数据


        # 清理 Substrate
        substrate = entry.get("Substrate", "")
        original_substrate = substrate.split(";")
        cleaned_substrate = [sub for sub in original_substrate if sub not in ions_to_remove]
        ion_updates += len(original_substrate) - len(cleaned_substrate)
        entry["Substrate"] = ";".join(cleaned_substrate)

        # 清理 Product
        product = entry.get("Product", "")
        original_product = product.split(";")
        cleaned_product = [prod for prod in original_product if prod not in ions_to_remove]
        ion_updates += len(original_product) - len(cleaned_product)
        entry["Product"] = ";".join(cleaned_product)

        # 删除 Reaction、Substrate 或 Product 中含有指定物质的数据
        reaction = entry.get("Reaction", "")
        substrate = entry.get("Substrate", "")
        product = entry.get("Product", "")

        if any(item in substrate.split(";") for item in remove_reaction_items) or \
                any(item in product.split(";") for item in remove_reaction_items):
            removed_reaction_count += 1
            print(entry_id)
            continue

        # 检查 Substrate 和 Product 的数量是否超过 5
        if len(cleaned_substrate) > 5 or len(cleaned_product) > 5:
            removed_large_sub_pro_count += 1
            print("--------------------------------")
            print(entry_id)
            print(reaction)
            continue

        filtered_data[entry_id] = entry

    return filtered_data, unknown_count, ion_updates, removed_reaction_count, removed_large_sub_pro_count


# 读取数据
with open('./data/brenda_split_uniprot.json', 'r', encoding='utf-8') as f:
    json_data = json.load(f)

# 先更新 Substrate 和 Product 的计数
updated_data, coefficient_updates = update_substrate_product(json_data)

# 再进行清理和筛选
cleaned_data, unknown_count, ion_updates, removed_reaction_count, removed_large_sub_pro_count = clean_and_filter_data(
    updated_data)

# 保存清理后的数据
with open("./data/brenda_get_sub_pro_clean_ion.json", 'w') as f:
    json.dump(cleaned_data, f, indent=4)

# 打印记录
print(f"修改了 {coefficient_updates} 条 Substrate/Product 物质的系数。")
print(f"删除了 {unknown_count} 条包含 'Unknown' 的数据。")
print(f"清除了 {ion_updates} 次离子相关的数据。")
print(f"删除了 {removed_reaction_count} 条含特定物质的反应数据。")
print(f"删除了 {removed_large_sub_pro_count} 条底物或产物超过 5 个的反应数据。")
print(f"处理完成{len(json_data)} - {len(cleaned_data)}")
# brenda
# 修改了 2071 条 Substrate/Product 物质的系数。
# 删除了 0 条包含 'Unknown' 的数据。
# 清除了 3810 次离子相关的数据。
# 删除了 1132 条含特定物质的反应数据。
# 删除了 143 条底物或产物超过 5 个的反应数据。
# 处理完成18881 - 17606

