# NP-BC（neuropeptide binary classification）

神经肽（neuropeptide）预测研究项目。

## 1. 文献调研

下载相关论文并进行中文翻译，文件存放于 [Reference papers and translations](Reference%20papers%20and%20translations/)：

| 论文 | 中文翻译 |
| --- | --- |
| Multitask Contrastive Learning.pdf | p1_多任务对比学习_中文.docx |
| NeuroPpred-MSN.pdf | p2_NeuroPpred-MSN_中文.docx |
| prediction with MSKDNP.pdf | p3_MSKDNP_中文.docx |

## 2. 数据集构建

### 2.1 正样本（NeuroPep 2.0）

从 NeuroPep 2.0 下载全部神经肽数据，并进行以下处理：

1. 保留氨基酸长度为 5–100 的序列；
2. 序列统一转换为大写；
3. 删除完全重复的序列；
4. 使用 CD-HIT 按 90% 序列一致性去除相似序列。

结果保存为 `data/processed/positive_nr.fasta`。

### 2.2 负样本（UniProt）

从 UniProt 筛选并下载氨基酸序列长度为 5–100 的数据，并进行以下处理：

1. 按标题中的 neuropeptide、proenkephalin、prodynorphin、pro-opiomelanocortin 等词剔除；
2. 删除与正样本完全重复的序列；
3. 使用 CD-HIT 按 90% 序列一致性去除相似序列。

结果保存为 `data/processed/negative_nr.fasta`。

### 2.3 数据集划分

经过上述处理，正样本共 4550 条、负样本共 31541 条。为构建平衡的二分类数据集，按正样本的长度分布抽取相同数量的负样本（4550 条），与全部正样本合并为 9100 条，再按 9∶1 划分为训练集与测试集：

| 数据集 | 文件 | 样本数 | 正样本 | 负样本 |
| --- | --- | --- | --- | --- |
| 训练集 | `data/split/train.csv` | 8190 | 4095 | 4095 |
| 测试集 | `data/split/test.csv` | 910 | 455 | 455 |

CSV 文件字段说明：

| 字段 | 说明 |
| --- | --- |
| `id` | 样本编号（NeuroPep ID 或 UniProt 登录号） |
| `sequence` | 氨基酸序列 |
| `label` | 标签：`1` 为神经肽，`0` 为非神经肽 |
| `length` | 序列长度 |
| `length_bin` | 长度区间：`5-32`、`33-60`、`61-100` |

## 3. 数据处理脚本

正、负样本的初步过滤与去冗余由 [filter_datasets.py](filter_datasets.py) 实现，数据集划分由 [split_dataset.py](split_dataset.py) 实现。

**输入文件**

- `data/raw/neuropeptide_excel_NeuroPepV2_neuropeptide.fasta`（NeuroPep 2.0 原始数据）
- `data/raw/uniprotkb_reviewed_true_AND_length_5_TO_2026_12_10.fasta`（UniProt 原始数据）

**运行**

```bash
python filter_datasets.py   # 生成 positive_nr.fasta、negative_nr.fasta
python split_dataset.py     # 生成 train.csv、test.csv
```

脚本依赖 [CD-HIT](https://github.com/weizhongli/cdhit)，`cd-hit` 按以下顺序查找：

1. `PATH` 中的 `cd-hit`；
2. 用户目录下的 `~/.local/opt/cd-hit`。

两个脚本仅面向 WSL/Linux 环境，在 Windows 原生 Python 或 macOS 下运行会直接报错退出。运行过程中只输出简洁的统计摘要，CD-HIT 自身的日志默认不显示，仅在运行失败时随错误信息一并给出。

## 4. 目录结构

```text
NP-BC/
├── data/
│   ├── raw/        # 下载的原始 FASTA 数据
│   ├── processed/  # 处理后的数据（positive_nr.fasta、negative_nr.fasta）
│   └── split/      # 划分后的数据集（train.csv、test.csv）
├── Reference papers and translations/  # 参考文献及中文翻译
├── filter_datasets.py                  # 数据过滤与去冗余脚本
├── split_dataset.py                    # 数据集划分脚本
└── readme.md
```
