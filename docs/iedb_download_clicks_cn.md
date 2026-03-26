# IEDB 英文界面超具体点击清单

这份清单按你当前要的目标来写：下载实验验证过的表位记录，并尽量拿到 `IC50 / KD`、抗原信息、受体类型、参考文献。

## 下载前先定好 4 份文件

建议分开下载这 4 份：

1. `B Cell` + `IC50`
2. `B Cell` + `KD`
3. `T Cell` + `IC50`
4. `T Cell` + `KD`

这样后面脚本可以更稳定地区分 `Antibody` 和 `TCR`。

## A. 下载抗体数据：B Cell + IC50

1. 打开 [IEDB 首页](https://www.iedb.org/)。
2. 在首页中间找到 `Start Your Search Here`。
3. 在 `Assay` 这一栏，点击 `B Cell`。
4. 在 `Assay` 这一栏右侧带占位符 `Ex: neutralization` 的输入框里输入 `IC50`。
5. 点击这个输入框右边的 `Find`。
6. 在 `Epitope` 这一栏点击 `Linear peptide`。
7. 在 `Epitope Source` 这一栏里：
   - 如果你知道病原或物种，在 `Organism` 的输入框里输入名称后点 `Find`
   - 如果你知道蛋白名，在 `Antigen` 的输入框里输入抗原名称后点 `Find`
8. 如果你想优先和结构数据对应，在后续结果页里使用 `Include related structure`。
9. 点击页面底部的 `Search`。

## B. 进入结果页后继续筛

1. 进入 `View Results and Refine Search` 页面后，看左侧 `Filter Options`。
2. 把顶部下拉框从 `Default` 改成 `B Cell`。
3. 确认 `Assay` 下面的 `Positive` 是选中的。
4. 确认 `Epitope` 下面的 `Linear peptide` 已经保留。
5. 如果你要更贴近 PDB，可在 `Epitope Source` 区域使用 `Include related structure`。
6. 如果左侧有待生效筛选，点击左侧或中部的 `Search` 让筛选生效。

## C. 选择正确结果标签页

1. 在页面中间结果区域，找到 `Assays` 这个大分类。
2. 切换到 `B Cell Assays` 标签页。
3. 不要在 `B Cell Receptors` 标签页导出主数据。
   - `B Cell Receptors` 主要是受体链序列
   - 你这次要的主表应该从 `B Cell Assays` 导

## D. 导出 CSV

1. 在 `B Cell Assays` 表格右上角找到 `Export Results`。
2. 点击 `Export Results`。
3. 在导出弹窗里：
   - `File Format` 选择 `CSV`
   - `Header Row Format` 选择 `Single header`
   - `Export Type` 选择 `Custom Export`
4. 在字段列表中，优先勾选这些含义对应的字段：
   - 表位序列：`Epitope sequence` 或 `Linear sequence`
   - 抗原名称：`Antigen name`
   - 抗原标识：`UniProt ID`、`Accession` 或类似外部标识字段
   - 定量值：`Quantitative measurement` 或 `Measured response`
   - 单位：`Unit`
   - 测定类型：`Assay type`、`Method` 或 `Qualitative measurement`
   - 文献：`PMID`、`DOI`
   - 如果有受体相关字段，也一并勾上
5. 点击弹窗底部的 `Export`。
6. 把文件保存成 `b_cell_ic50.csv`。

## E. 下载 B Cell + KD

1. 回到首页，或者在结果页重新筛。
2. 把上面输入的 `IC50` 改成 `KD`。
3. 重复前面的导出步骤。
4. 文件保存成 `b_cell_kd.csv`。

## F. 下载 TCR 数据：T Cell + IC50 / KD

重复相同流程，但要把以下几处改掉：

1. 首页 `Assay` 里点击 `T Cell`。
2. 在结果页左侧 `Filter Options` 顶部下拉框切到 `T Cell`。
3. 在结果区域切到 `T Cell Assays` 标签页。
4. 导出时分别保存成：
   - `t_cell_ic50.csv`
   - `t_cell_kd.csv`

## G. 你这次最关键的勾选原则

1. 一定从 `Assays` 标签页导出，不是 `Receptors` 标签页。
2. 一定勾上数值和单位，不然后面没法统一转成 `nM`。
3. 一定勾上 `PMID` 或 `DOI`，方便后续追文献。
4. 如果 `UniProt ID` 没有，至少保留 `Antigen name`。
5. 文件名里最好带上 `b_cell / t_cell` 和 `ic50 / kd`。

## H. 下载完怎么放

把 4 个文件放到：

`D:\codeworkplace\others\data\raw\iedb\`

然后运行：

```bash
python scripts/run_clean_iedb.py
```

