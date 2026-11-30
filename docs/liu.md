# Liu 等人的 CATH-S20 对照

HomoBench 从 Liu 等人的公开代码仓库冻结 CATH v4.4 S20 分类表。文件有 15,043 个结构域，包含 Class、Architecture、Topology 和 Homologous superfamily 四层分类。原始项目执行 S20 全库自比对，并按四种分类层级计算第一个误报前的召回。HomoBench 的两个小面板固定查询和候选，默认评分终点是最后一层的超家族分类一致性。 [论文](https://doi.org/10.1186/s13059-026-04201-z) · [Zenodo](https://zenodo.org/records/19688505) · [作者仓库及评分](https://github.com/YuanLiu-SJTU/protein-search-benchmark/tree/dc77232d49bb6960cbf20caa3b875c04bfa44b89/Fold_classification) · [分类表直链](https://raw.githubusercontent.com/YuanLiu-SJTU/protein-search-benchmark/dc77232d49bb6960cbf20caa3b875c04bfa44b89/Fold_classification/cath-domain-list-S20-v4_4_0.txt)

## `liu-cath-smoke` 自动下载

```bash
python -m homobench download --dataset liu-cath-smoke
python -m homobench all --dataset liu-cath-smoke --methods blast
```

面板由 CATH 工具项目里同时出现在 S20 表中的实测结构组成。查询为 `1a04A02`，目标为 `1cf7B00`、`2j7jA03` 和 `1fi2A00`。第一个目标与查询同属 `1.10.10.10`，另两个目标分别归属 `3.30.160.60` 和 `2.60.120.10`。序列由 PDB 中具有 Cα 坐标的残基生成，同时生成重编号的 PDB，统一用 A 链和从 1 开始的残基序号。每个下载与生成文件的 SHA-256 均记录在 `provenance.json`。 [查询 PDB](https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/example_pdbs/1a04A02) · [同分类目标 PDB](https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/example_pdbs/1cf7B00) · [目标 PDB 2](https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/example_pdbs/2j7jA03) · [目标 PDB 3](https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/weighted_superposition/1fi2A00)

这个 1 × 3 面板用于核对下载、输入格式、候选排序和指标计算，样本规模只支持流程验证。

## `liu-cath-s20` 本地 CATH 发布文件

从 CATH v4.4 下载 domain sequence FASTA 并解压。也可以直接提供 gzip 压缩的 FASTA。为了跑有 PDB 输入的方法，可再提供同一发布版的 domain PDBs 解压目录。FASTA 支持 CATH 标准 `cath|4_4_0|域ID/残基范围` 标头或以域 ID 开头的标头。目录支持域 ID 或 `域ID.pdb` 命名，可按 PDB ID 第 2、3 字符分目录。 [CATH 官方发布页](https://www.cathdb.info/download)

```bash
export HOMOBENCH_CATH_FASTA=/data/cath-v4.4/domain-sequences.fa
export HOMOBENCH_CATH_PDBS=/data/cath-v4.4/domains  # 仅评测序列时省略
python -m homobench download --dataset liu-cath-s20 --workspace /data/homobench-cath
python -m homobench all --dataset liu-cath-s20 --workspace /data/homobench-cath --methods blast
```

分类表自动下载。程序从 CATH 1、2、3 三类分别用固定哈希顺序选取四个至少有三个成员的超家族。每家族选出一个查询和两个目标，共 12 条查询与 24 条目标。每类各保留一个验证家族和三个测试家族，查询分割依家族划分。程序检查 FASTA 中所选结构域的完整性以及查询与候选中的相同序列。提供结构时会逐条检查实际观测的 Cα 序列与 FASTA 一致。更换本地输入时请指定新的 `--workspace`，原目录用于复用已通过校验的面板。

## 标签语义与可用范围

- `cath.tsv` 保存每个查询和目标的四层分类。`labels.tsv` 只把同超家族配对标为同源正例，留下其余配对未判定。`cath_superfamily.tsv` 专门记录分类一致性。两个均有 CATH 分类的结构域之间，`positive` 表示超家族一致，`negative` 表示超家族分类不同。进化学上的阴性判定仍需独立证据，例如 ECOD 与结构类似物复核。
- 指标 `recall_at_fp["0"]["confirmed_negatives_only"]` 是这个分类终点上首个分类错配前的召回。测试输出采用实际返回候选的排名。论文报告的全库自比对、四层分类统计和跨数据集结果有不同的候选分母。
- 当前云环境已实际下载并校验作者分类表及四个 CATH 工具项目结构。CATH 发布文件和 Zenodo 归档在本云环境遇到代理 403，完整原始全库流程仍待验证。
- 作者仓库的分类表和脚本采用 CC BY-NC 4.0。CATH 工具项目和 CATH 发布数据各有自己的条款。 [作者仓库授权](https://github.com/YuanLiu-SJTU/protein-search-benchmark/blob/dc77232d49bb6960cbf20caa3b875c04bfa44b89/LICENSE) · [CATH 工具项目授权](https://github.com/UCLOrengoGroup/cath-tools/blob/d29c02aa9dfe1b98d4123126b1134b054602ec6d/LICENSE)
