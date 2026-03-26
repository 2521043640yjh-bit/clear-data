# IEDB Affinity Pipeline

这个项目用于整理 IEDB 导出的原始 CSV，生成可直接用于后续建模的标准化数据表。

## 项目结构

```text
.
|-- data
|   |-- raw
|   |   `-- iedb
|   |-- interim
|   `-- processed
|       `-- iedb
|-- docs
|   `-- iedb_download_clicks_cn.md
|-- scripts
|   `-- run_clean_iedb.py
|-- src
|   `-- iedb_affinity
|       |-- __init__.py
|       `-- clean_iedb.py
`-- tests
    `-- test_clean_iedb.py
```

## 你要做什么

1. 按 [docs/iedb_download_clicks_cn.md](D:\codeworkplace\others\docs\iedb_download_clicks_cn.md) 下载 IEDB 原始 CSV。
2. 把下载好的 CSV 放进 `data/raw/iedb/`。
3. 运行：

```bash
python scripts/run_clean_iedb.py
```

4. 输出文件会生成到：
   - `data/processed/iedb/iedb_affinity_cleaned.csv`
   - `data/processed/iedb/iedb_affinity_summary.json`

## 建议的原始文件命名

为了让脚本更容易识别受体类型和亲和力类型，建议文件名使用下面这种格式：

- `b_cell_ic50.csv`
- `b_cell_kd.csv`
- `t_cell_ic50.csv`
- `t_cell_kd.csv`

## 清洗后主要字段

- `epitope_sequence`
- `antigen_name`
- `antigen_id`
- `affinity_measure_type`
- `affinity_relation`
- `affinity_value_raw`
- `affinity_unit_raw`
- `affinity_nM`
- `receptor_type`
- `reference_pmid`
- `reference_doi`
- `reference_id`
- `affinity_bucket`
- `recommended_binary_set`
- `source_file`
- `source_row_number`

## 说明

- 脚本默认保留中等亲和力样本，但会额外标记 `recommended_binary_set`。
- 高亲和力定义：`< 50 nM`
- 低亲和力定义：`>= 1000 nM`
- 中间区间样本保留为 `medium`

