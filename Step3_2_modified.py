#!/usr/bin/env python
# coding: utf-8
import pandas as pd
import os
import argparse
import csv
import sys
import io
import textwrap
import itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import bisect
from typing import List, Dict, Any, Union, Set, Tuple
import random
import logging
from concurrent.futures import ThreadPoolExecutor
import json
from datetime import datetime
from collections import Counter
import ast  # 用于安全解析字符串

# ==========================================
# 1. 硬编码的数量性状转换标准 (保留此功能)
# ==========================================
QUANTITATIVE_RULES = {
    # 茎基强度：分割点1（515.4203558）、分割点2（835.6556396）
    "Stem-base_strength": [
        ((0, 515.4203558), "低"),
        ((515.4203558, 835.6556396), "中"),
        ((835.6556396, float('inf')), "高")
    ],
    # 中部茎强度：分割点1（267.8545559）、分割点2（410.7760597）
    "Mid-stem_strength": [
        ((0, 267.8545559), "低"),
        ((267.8545559, 410.7760597), "中"),
        ((410.7760597, float('inf')), "高")
    ],
    # 株高：分割点1（178.240533）、分割点2（237.8880496）
    "Plant_height": [
        ((0, 178.240533), "低"),
        ((178.240533, 237.8880496), "中"),
        ((237.8880496, float('inf')), "高")
    ],
    # 茎断裂力：分割点1（31.56401814）、分割点2（243.8121925）
    "Stem_breaking_force": [
        ((0, 31.56401814), "低"),
        ((31.56401814, 243.8121925), "中"),
        ((243.8121925, float('inf')), "高")
    ],
    # 穗长：分割点1（47.3596439）、分割点2（67.05958542）
    "Panicle_length": [
        ((0, 47.3596439), "低"),
        ((47.3596439, 67.05958542), "中"),
        ((67.05958542, float('inf')), "高")
    ],
    # 穗宽：分割点1（13.42408353）、分割点2（20.28387186）
    "Panicle_width": [
        ((0, 13.42408353), "低"),
        ((13.42408353, 20.28387186), "中"),
        ((20.28387186, float('inf')), "高")
    ],
    # 茎基宽度：分割点1（14.13154635）、分割点2（16.80010933）
    "Stem-base width": [
        ((0, 14.13154635), "低"),
        ((14.13154635, 16.80010933), "中"),
        ((16.80010933, float('inf')), "高")
    ],
    # 中部茎宽度：分割点1（12.18199507）、分割点2（14.50760199）
    "Mid-stem width": [
        ((0, 12.18199507), "低"),
        ((12.18199507, 14.50760199), "中"),
        ((14.50760199, float('inf')), "高")
    ],
    # 千粒重：分割点1（2.335367943）、分割点2（2.940919609）
    "1000-grain-weight": [
        ((0, 2.335367943), "低"),
        ((2.335367943, 2.940919609), "中"),
        ((2.940919609, float('inf')), "高")
    ]
}

def setup_logging(log_file):
    """设置日志记录"""
    log_dir = os.path.dirname(log_file)
    if log_dir and not os.path.exists(log_dir):
        os.makedirs(log_dir, exist_ok=True)
        
    for handler in logging.root.handlers[:]:
        logging.root.removeHandler(handler)
    
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_file, encoding='utf-8'),
            logging.StreamHandler(sys.stdout)
        ]
    )

def parse_args():
    parser = argparse.ArgumentParser(description='生物信息学数据处理脚本-Step3_2 (对齐 Step3_1 输出版)')
    parser.add_argument('--input-excel', type=str, default='./raw_data/藜麦表型数据.xlsx', help='输入Excel文件路径')
    parser.add_argument('--input-sheet', type=str, default='表型值分类', help='Excel表单名称')
    parser.add_argument('--input-column', type=str, default='Growth_stage', help='要处理的列名')
    parser.add_argument('--input-dir', type=str, default='./processed_data', help='输入基因型数据目录')
    parser.add_argument('--output-dir', type=str, default='./labels', help='输出CSV目录')
    # 移除了 --output-filename，因为 Step3_1 不输出中间表型文件
    parser.add_argument('--threads', type=int, default=4, help='处理线程数')
    parser.add_argument('--log-file', type=str, default='./processing.log', help='日志文件路径')
    parser.add_argument('--dataset-name', type=str, default='QuinoaGrowthStage', help='数据集名称')
    parser.add_argument('--variant-level', type=str, default='snp', help='变体类型 (snp, sv, merged)')
    parser.add_argument('--save-dir', type=str, default='/mnt2/test/dataset', help='FASTA文件保存目录')
    parser.add_argument('--val-ratio', type=float, default=0.1, help='验证集比例')
    parser.add_argument('--test-ratio', type=float, default=0.1, help='测试集比例')
    parser.add_argument('--random-seed', type=int, default=1221, help='随机种子')
    parser.add_argument('--status-file', type=str, default='./processing_status.json', help='状态文件路径')
    # 移除了 --rule-save-file，确保不输出额外的 JSON
    return parser.parse_args()

def update_status(status_file, status_dict, key, value):
    status_dict[key] = value
    try:
        status_dir = os.path.dirname(status_file)
        if status_dir and not os.path.exists(status_dir):
            os.makedirs(status_dir, exist_ok=True)
        with open(status_file, 'w', encoding='utf-8') as f:
            json.dump(status_dict, f, ensure_ascii=False, indent=2)
    except Exception:
        pass

def transform_trait_value(value, rules):
    """根据规则将数值转换为标签"""
    try:
        val = float(value)
        for (min_v, max_v), label in rules:
            if min_v <= val < max_v:
                return label
        return f"OutOfRange_{val}"
    except ValueError:
        return str(value)

def csv_reader(handle, header=True, header_filter=True):
    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'r')
    try:
        reader = csv.reader((line.replace('\0', '') for line in handle))
        cnt = 0
        for row in reader:
            cnt += 1
            if header and header_filter and cnt == 1:
                continue
            yield row
    except Exception:
        raise StopIteration
    finally:
        if not handle.closed:
            handle.close()

def csv_writer(dataset, handle, header, append=False):
    handle = handle if isinstance(handle, io.TextIOWrapper) else open(handle, 'a+' if append else 'w')
    try:
        writer = csv.writer(handle)
        if header and not append:
            writer.writerow(header)
        for row in dataset:
            writer.writerow(row)
    except Exception as e:
        raise e
    finally:
        if not handle.closed:
            handle.close()

def write_fasta(filepath, sequences):
    if sequences:
        # 确保目录存在
        os.makedirs(os.path.dirname(filepath), exist_ok=True)
        with open(filepath, "w") as output_handle:
            if len(sequences[0]) > 1 and isinstance(sequences[0][0], str):
                for row in sequences:
                    seq_id = row[0]
                    seq = row[1]
                    s = SeqRecord(Seq(seq, None), id=seq_id[1:] if seq_id.startswith(">") else seq_id, description="")
                    SeqIO.write(s, output_handle, "fasta")
            else:
                for sequence in sequences:
                    SeqIO.write(sequence, output_handle, "fasta")

def get_flag_seq(seq_start, seq, variants, selected_variant_level):
    seq_start = int(seq_start)
    new_seq = ["0"] * len(seq)
    
    # 优化：使用 ast.literal_eval 替代 eval，提高安全性
    try:
        if isinstance(variants, str):
            variants = ast.literal_eval(variants)
    except Exception:
        variants = [] # 解析失败认为无变异

    for variant in variants:
        if len(variant) < 3: continue
        variant_level, variant_pos, variant_type = variant
        
        if selected_variant_level != "merged" and variant_level != selected_variant_level:
            continue
            
        try:
            variant_pos = int(variant_pos)
        except ValueError:
            continue

        variant_pos = variant_pos - seq_start
        if 0 <= variant_pos < len(seq):
            if variant_type == "0/1":
                new_seq[variant_pos] = "1"
            elif variant_type == "1/0":
                new_seq[variant_pos] = "2"
            elif variant_type == "1/1":
                new_seq[variant_pos] = "3"
    return "".join(new_seq)

def extract_sample_id_from_filename(filename):
    """
    从文件名中提取样本ID
    支持格式：
    - dataset_{样本ID}.csv
    - {样本ID}.csv (向后兼容)
    """
    # 去掉.csv后缀
    base_name = filename.replace(".csv", "")
    # 如果以dataset_开头，去掉该前缀
    if base_name.startswith("dataset_"):
        sample_id = base_name[8:]  # "dataset_" 长度为8
    else:
        sample_id = base_name
    return sample_id

def process_sample_file(args):
    """
    多线程处理函数
    """
    sample_id, filepath, selected_variant_level = args
    local_dataset = {} # unique_flag -> [sample_id, ...]
    
    if os.path.exists(filepath):
        try:
            for item in csv_reader(filepath):
                # item: sample_id, chr_id, window_seq, start, end, num_vars, vars
                if len(item) < 7: continue
                
                window_seq = item[2]
                best_start = item[3]
                variants = item[6]
                
                flag_seq = get_flag_seq(best_start, window_seq, variants, selected_variant_level)
                unique_flag = window_seq + "_" + flag_seq
                
                if unique_flag not in local_dataset:
                    local_dataset[unique_flag] = []
                local_dataset[unique_flag].append(sample_id)
        except Exception:
            pass
            
    return local_dataset

def main():
    args = parse_args()
    setup_logging(args.log_file)
    
    status_dict = {
        'total_samples': 0,
        'current_step': 'Initialization',
        'progress': 0
    }
    update_status(args.status_file, status_dict, 'current_step', 'Initialization')

    # 1. 按照定量或定性规则加载表型数据
    logging.info(f"读取表型文件: {args.input_excel}")
    df = pd.read_excel(args.input_excel, sheet_name=args.input_sheet)
    
    # 获取规则 (如果存在)
    rules = QUANTITATIVE_RULES.get(args.input_column, None)
    if rules:
        logging.info(f"应用定量性状转化规则: {args.input_column}")
    
    # 构建 Sample -> Label 映射
    sample_to_label = {}
    for _, row in df.iterrows():
        # 假设第一列是 SampleID，直接取 columns[0] 或者 'Sample'
        # Step3_1 一般用 'Sample' 列，这里做个兼容
        col_0 = row.keys()[0]
        sample_id = str(row[col_0]).strip()
        
        raw_val = row[args.input_column]
        
        if rules:
            label = transform_trait_value(raw_val, rules)
        else:
            label = str(raw_val).strip()
            
        sample_to_label[sample_id] = label

    logging.info(f"加载了 {len(sample_to_label)} 个样本的表型数据。")
    # 注意：这里不再输出 Processed_Traits.csv 以及 conversion_rules.json

    # 2. 准备基因型文件列表
    input_dir = args.input_dir
    tasks = []
    
    # 获取目录下所有 csv
    files = [f for f in os.listdir(input_dir) if f.endswith(".csv")]
    if not files:
        logging.error(f"在 {input_dir} 下未找到CSV文件")
        return

    # 过滤出有表型的样本文件
    valid_files_count = 0
    for f in files:
        # 修改：使用新函数提取样本ID，支持 dataset_{样本ID}.csv 格式
        s_id = extract_sample_id_from_filename(f)
        if s_id in sample_to_label:
            tasks.append((s_id, os.path.join(input_dir, f), args.variant_level))
            valid_files_count += 1
            
    logging.info(f"共发现 {len(files)} 个文件，其中 {valid_files_count} 个有对应表型。")
    
    # 3. 多线程处理
    update_status(args.status_file, status_dict, 'current_step', 'Gene Processing')
    
    flag_to_samples = {} # unique_flag -> [sample_id, sample_id, ...]
    
    completed_tasks = 0
    
    # 包装函数以更新进度
    def process_wrapper(task_args):
        return process_sample_file(task_args)

    with ThreadPoolExecutor(max_workers=args.threads) as executor:
        fs = executor.map(process_wrapper, tasks)
        results = list(fs)

    # 聚合结果
    for res in results:
        for u_flag, s_ids in res.items():
            if u_flag not in flag_to_samples:
                flag_to_samples[u_flag] = []
            flag_to_samples[u_flag].extend(s_ids)
            
    logging.info(f"收集到 {len(flag_to_samples)} 个唯一序列切片(Unique Flags)")

    # 4. 去冲突与标签匹配
    logging.info("执行去冲突与标签匹配...")
    
    # 重构最终数据集：[new_id, type, window_seq, flag_seq, final_label]
    new_dataset = []
    
    # 预先生成 Label ID map，保持和 Step3_1 逻辑类似
    # 收集当前所有出现的 label
    all_final_labels = set()
    
    # 临时存储有效数据，用于后续生成 fasta 和 csv
    # 结构: { unique_flag: (seq, flag_seq, label) }
    valid_data_buffer = {}

    for u_flag, samples in flag_to_samples.items():
        # 获取这组样本对应的所有 Labels
        labels = [sample_to_label[s] for s in samples if s in sample_to_label]
        if not labels: continue
        
        # 投票机制
        counter = Counter(labels)
        most_common_label, count = counter.most_common(1)[0]
        
        # 简单冲突比例判断
        ratio = count / len(labels)
        if ratio > 0.90:
            # 有效
            # 解析 u_flag 还原 sequence
            # u_flag = window_seq + "_" + flag_seq
            # 找到分隔符位置。考虑到 sequence 可能包含 _，最好从后往前找或分割
            # 因为 flag_seq 也是数字组成的字符串，可能不容易混淆，但稳妥起见：
            sep_idx = u_flag.rfind("_") 
            # 注意：flag_seq 本身是 '001200' 这种，不含 _。但 window_seq 是 DNA 序列，可以含 _ 吗？通常是 ATGCN
            # 之前的代码直接 split("_") 是有风险的，如果 seq 里有 _ 。但假设 seq 是纯碱基。
            # Step3_2 原代码逻辑： u_flag = window_seq + "_" + flag_seq
            
            parts = u_flag.split("_")
            if len(parts) != 2:
                # 尝试修复：最后一部分是 flag_seq，前面全是 window_seq
                flag_seq = parts[-1]
                window_seq = "_".join(parts[:-1])
            else:
                window_seq = parts[0]
                flag_seq = parts[1]
                
            # 构建一个代表性的 sample_id (使用第一个匹配该 Label 的样本)
            rep_sample = next(s for s in samples if sample_to_label[s] == most_common_label)
            
            # Step3_1 的输出 ID 格式通常是: SampleID_Index 或者 SampleID
            # Step3_2 原代码生成了: f"{s_id}_{item[1]}_{st}_{item[4]}" 这种极其详细的ID
            # 这里为了简化并对齐，我们生成一个唯一 ID： UniqueID_SampleRep
            # 实际上 Step3_1 new_dataset 中的 ID 并不关键，关键是 Sequence 和 Label
            
            # 这里的 new_id 我们使用 unique_flag 的 hash 或者 simply u_flag 
            # Step3_1 使用 new_sample_id = "%s_%s_%s_%s"
            # 这里我们无法还原 chr, start, end，除非再次读取文件。
            # 为了"输出文件数目完全相同"且"不做过多集成阅读文件"，我们简化 ID 生成，保证唯一即可。
            new_id = f"{rep_sample}_{len(new_dataset)}"
            
            all_final_labels.add(most_common_label)
            
            # 保存到 buffer
            valid_data_buffer[new_id] = {
                'w_seq': window_seq,
                'f_seq': flag_seq,
                'label': most_common_label,
                'u_flag': u_flag
            }

    logging.info(f"去冲突逻辑完成，生成 {len(valid_data_buffer)} 条有效数据。")

    # 5. 生成 Label 索引
    sorted_labels = sorted(list(all_final_labels))
    label_map = {label: idx for idx, label in enumerate(sorted_labels)}
    logging.info(f"标签映射: {label_map}")

    # 6. 转为列表并打乱
    # CSV 格式对应 Step3_1: [ID, Type, Sequence, FlagSeq, Label] (Header通常不一样，这里按 csv_writer 的 input)
    # Step3_1 输出 csv header: ['id', 'sequence', 'label_index'] ? 
    # 让我们看 csv_writer 的 header 参数。
    # 通常训练用 CSV 需要: id, sequence, label (int)
    
    final_list = []
    fasta_dict = {}
    
    for new_id, info in valid_data_buffer.items():
        label_str = info['label']
        label_idx = label_map[label_str]
        seq = info['f_seq'] # 通常用 flag_seq 进行训练
        
        # 添加到 CSV 列表
        final_list.append([new_id, seq, label_idx])
        
        # 添加到 FASTA 列表 (ID 需要 > 开头)
        fasta_dict[f">{new_id}"] = seq

    # 打乱
    random.seed(args.random_seed)
    random.shuffle(final_list)
    
    # 7. 划分数据集 (Train/Val/Test)
    total = len(final_list)
    n_val = int(total * args.val_ratio)
    n_test = int(total * args.test_ratio)
    n_train = total - n_val - n_test
    
    dataset_map = {
        'train': final_list[:n_train],
        'val': final_list[n_train:n_train+n_val],
        'test': final_list[n_train+n_val:]
    }
    
    # 8. 输出 CSV 文件 (Labels 目录)
    # Header 保持标准: id, sequence, label_index
    header = ['id', 'sequence', 'label_index']
    
    if not os.path.exists(args.output_dir):
        os.makedirs(args.output_dir)
        
    for name, data in dataset_map.items():
        out_path = os.path.join(args.output_dir, f"{name}_index.csv")
        csv_writer(data, out_path, header)
        logging.info(f"保存 CSV: {out_path} ({len(data)} 条)")

    # 9. 输出 FASTA 文件 (Save 目录)
    # Step3_1 逻辑: 先保存 all, 再分割 4 份
    if not os.path.exists(args.save_dir):
        os.makedirs(args.save_dir)

    all_seqs_list = [[k, v] for k, v in fasta_dict.items()]
    
    # 9.1 保存全量
    all_fasta_path = os.path.join(args.save_dir, "all_seqs.fasta")
    write_fasta(all_fasta_path, all_seqs_list)
    logging.info(f"保存全量 FASTA: {all_fasta_path}")
    
    # 9.2 分割为 4 份 (对齐 Step3_1)
    chunk_size = (len(all_seqs_list) + 3) // 4
    for i in range(4):
        sub_list = all_seqs_list[i*chunk_size : (i+1)*chunk_size]
        part_path = os.path.join(args.save_dir, f"all_seqs_0{i+1}_04.fasta")
        write_fasta(part_path, sub_list)
        logging.info(f"保存分片 FASTA: {part_path}")

    # 完成
    status_dict['current_step'] = 'Completed'
    status_dict['progress'] = 100
    update_status(args.status_file, status_dict, 'current_step', 'Completed')
    logging.info("所有处理已完成。")

if __name__ == "__main__":
    main()
