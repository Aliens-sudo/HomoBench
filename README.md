# HomoBench

HomoBench 面向需要挑选同源候选的生物学研究者。它把查询、参考库、工具输出和独立证据组织成可重复运行的检索评测。分别记录进化同源、域定位、蛋白架构、具体功能和正交证据，避免用单一“相似”标签替代这些判断。

## 快速开始

在 Linux x86-64 上使用 Python 3.12、Git 和 Bash。自动安装工具需要访问其发行站点。结构比对的部分安装路径需要 `make`、C++ 编译器、Perl 或 Fortran 工具链。模型方法的权重、GPU 显存和依赖另行说明。

```bash
git clone https://github.com/Aliens-sudo/HomoBench.git
cd HomoBench
./scripts/benchmark.sh list

# 用小规模公开实验结构数据验证完整流程
./scripts/benchmark.sh all --dataset pdb-smoke \
  --methods BLAST DIAMOND Jackhmmer MMseqs2 TM-align Foldseek GTalign Dali GraSR --threads 4

# 单独验证一个功能标签评测
./scripts/benchmark.sh all --dataset care-ec --methods BLAST --threads 4
```

`pdb-smoke` 验证真实输入、元数据、检索和计分是否连通。它的规模和难度适合排错。跨家族实证比较需要更大的、独立标注的参考库。`care-ec` 对完整 EC 一致的候选计分，用于检验功能标签流程。它的 EC 标签和样本划分采用 CARE 发布的数据，不能代表独立的时间切分或同条件活性实验。另有自动构建的 `liu-cath-smoke` 和使用本地 CATH v4.4 文件的 `liu-cath-s20`，用于复核论文中的 CATH 超家族分类终点。自动下载清单、来源版本、标注规则和各场景的数据入口见数据目录。[数据目录](docs/data.md)

### 分步运行和单方法调试

```bash
./scripts/benchmark.sh download --dataset pdb-smoke
./scripts/benchmark.sh deploy --methods Foldseek
./scripts/benchmark.sh run --dataset pdb-smoke --methods Foldseek --threads 4
./scripts/benchmark.sh evaluate --dataset pdb-smoke --methods Foldseek --k 1 5 10
```

- 每个步骤可用 `--workspace /absolute/path` 指定共享下载、工具和结果目录，默认是仓库内的 `.homobench/`。
- `run` 使用已准备的数据和工具。`evaluate` 可从上次成功运行重新计分，也可以用 `--dataset-dir` 配合 `--hits` 导入独立排序文件。
- `all` 依次准备、部署、检索和计分。省略 `--methods` 会尝试图中的 14 个方法。某个方法失败后会继续运行其他方法并写出汇总，只要有任一选中方法失败，命令退出码即为 1。
- 每次尝试保留自己的目录。先看命令输出的汇总 JSON，再查相邻的对比 TSV 和各方法的原生命令日志。修好部署问题后，可以只重跑受影响的方法。

### 方法与部署

| 方法 | 输入 | 搜索条件与输出 |
| --- | --- | --- |
| BLAST、DIAMOND、MMseqs2 | 蛋白 FASTA | 本地建库或预筛，排序使用 bit score，保留两侧坐标 |
| Jackhmmer | 蛋白 FASTA | 迭代 profile 搜索，排序使用序列 bit score |
| GTalign、Foldseek | PDB 结构 | 结构参考库搜索 |
| TM-align、Dali | PDB 结构 | 逐对结构比对，适合小库验证 |
| GraSR | PDB 结构 | 结构嵌入 |
| TMvec、PLMSearch、DHR | 蛋白 FASTA | 上游权重或编码器，按各方法原生评分排序 |
| FoldExplorer | PDB 结构 | 从结构提取残基序列，使用序列和结构联合表示 |
| ERAST | 蛋白 FASTA | 原生候选流程，可选重排，步骤需要相应模型和 Pfam 数据 |

DHR 按上游 v1 发布的检查点调用原始 ESM-1 预训练编码器。方法文档记录具体变体和依赖。原生工具和模型分别维护版本、安装条件和排错说明。部署成功表示工具能够安装或定位。模型推理依赖具体权重和数据，实测状态以验证章节为准。[原生方法](docs/native.md) · [表示方法](docs/representation.md)

## 输入与输出契约

已有独立真值时，可用 `--dataset-dir /path/to/prepared` 运行任何兼容的方法。目录包含下列文件。TSV 使用 UTF-8、制表符和表头。

| 文件 | 要求 |
| --- | --- |
| `queries.fasta`、`targets.fasta` | 未比对的蛋白序列。取首个空格前的 ID，ID 唯一，并使用字母、数字、下划线、点或连字符 |
| `labels.tsv` | 列为 `query target label`。状态为 `positive`、`negative` 或 `unknown`。省略的配对按未知处理 |
| `queries.tsv` | 可选，列为 `query family split`。`split` 为 `validation` 或 `test`，未列出的查询进入测试集，未指定家族的查询各自成组 |
| `queries/`、`targets/` | 结构方法使用。每侧一 ID 一文件，命名为 `<id>.pdb`，FASTA 与结构代表同一链或域。局部坐标按提供的序列编号 |
| `provenance.json` | 推荐，记录来源、冻结版本、校验值、筛选规则、授权和证据来源 |
| `architecture.tsv`、`function.tsv`、`orthology.tsv` | 可选，使用与 `labels.tsv` 相同的列。分别记录架构一致、特定功能可转移、正交候选的独立标签 |
| `cath_superfamily.tsv` | 可选，使用与 `labels.tsv` 相同的列。用于独立评分 CATH 分类的一致性，分类不同的配对在这个视图计为阴性 |
| `domains.tsv` | 可选，列为 `query target qstart qend tstart tend`。对 `labels.tsv` 中有可信边界的正例提供两侧 1-based 闭区间。一对配对可有多个参考域配对 |

规范化的 `hits.tsv` 使用 `query target score qstart qend tstart tend`。分数越大排名越高。不提供坐标的工具将这四列留空。同 ID 的自身命中被移除。同一配对保留最佳分数的比对，并列按固定规则决胜。同序列异名条目、同工型和近重复应在数据冻结阶段按任务规则排除或记录。

`run.json` 记录输入和命中的 SHA-256、方法、线程、运行时间和运行平台。汇总 TSV 按方法、证据视图和 K 展示指标；完整 JSON 还保留逐查询结果、误报预算指标和可用的应用指标。搜索计时包含适配器内的建库与编码，因此它是该运行的总耗时。把建库与线上延迟、峰值内存、显存和磁盘计入同一硬件上的正式比较需要单独采集。

## 指标解释

- Hit@K 和 Recall@K 的分母只包含库内有已确认正例的查询。没有库内已知正例的查询单独记录无命中、确认错误和未判定等结果。
- 精度同时给出已判定结果上的精度、将未知全视为负或正得到的区间，以及未知比例。对固定误报预算，同时给出仅将确认负例计为误报和将未知也计为误报时的召回。
- 按查询和家族输出宏平均及有效样本量。空分母输出 JSON `null`。分数并列时按目标 ID 稳定排序，正式结论应检查预算截断处的并列敏感性。
- 对域定位，每对候选最佳比对在查询侧和目标侧都达到 0.5 IoU 时记为定位成功。报告两侧 IoU、定位缺失、未判定和配对 F1。只提供全长分数的方法仍可参评检索，坐标缺失会影响定位分数。
- 有显式验证集时，`evaluate --target-error 0.05 --min-judged 20` 在验证集拟合 Top-1 接受阈值。测试集报告实际覆盖率、已判定错误率和未知比例；测试误差可能高于验证目标。各工具的分数须独立校准。仅输出排序的运行不适用全局分数阈值。

## 与方案的对应关系

| 任务 | 当前可运行内容及待补数据 |
| --- | --- |
| 1. 远同源发现 | 公开结构样本、CATH-S20 分类端点和三态评分。正式远同源实验仍需按序列一致性、覆盖度和分类一致性建立独立分层 |
| 2. 域边界与架构 | 支持双侧坐标和独立架构评分。全长、单域、融合及拆分的配对证据需要由 CATH、ECOD 与 SIFTS 冻结并核查 |
| 3. 功能迁移 | CARE 完整 EC 子集及独立功能标签评分。GO 时间切分、家族留出和同条件负例要单独建立 |
| 4. 跨物种正交候选 | 可导入独立正交标签评估候选排序。基因树、共线性和共同正交拷贝的选择流程待补 |
| 5. 基因家族历史 | 数据目录记录果蝇基因组比对入口。需要独立同源位点证据、谱系覆盖和树推断 |
| 6. 单体结构 | 数据目录记录 CASP 靶标入口。需要发布时间冻结的模板库、固定 MSA/预测器和实验结构评分 |
| 7. 复合物结构 | 数据目录记录 CASP、DiffPALM 入口。需要成对 MSA、固定预测器和界面真值 |
| 8. 变体效应 | 数据目录记录 ProteinGym 入口。需要固定 MSA 与评分器，并按实验比较排序 |
| 9. 细胞类型对齐 | 数据目录记录 BENGAL 和 Biodiversity Cell Atlas 入口。需要成对物种样本、类型对应和固定下游算法 |
| 10. 宏基因组片段 | 数据目录记录 CAMI II 与 MGnify 入口。需要来源核查、全长与截断对照和独立环境留出 |
| 11. 活性酶筛选 | 数据目录记录 PET 水解酶面板入口。需要筛选所用的候选池和同条件活性、表达真值 |
| 12. 蛋白组质控 | 数据目录记录 OMArk 和 BUSCO 入口。需要冻结标记、模拟日志及四种状态的独立真值 |
| 13. 跨物种蛋白质组和修饰 | 数据目录记录公开论文及补充数据入口。需要已核查正交关系、局部位点对应及实验条件 |

正式比较时，同一批查询和库内 ID 应保持一致。各方法的推荐外部数据库、Pfam、预计算折叠和重排可以作为独立的端到端实验。报告库内是否存在合格模板、方法是否命中以及结果是否可判定，才能区分参考库覆盖和检索能力。发布选型结果前还需要在独立家族、物种或物种对上估计变异。

## 本地验证

```bash
python3 -m unittest discover -s tests -v
```

在 Linux x86-64、Python 3.12 和 CPU 上实测了以下流程。

- `pdb-smoke` 开通了从自动下载、部署到计算指标的完整路径。四个序列方法、四个结构方法以及用官方五个权重的 GraSR 均返回了真实命中。
- `care-ec` 用四个序列方法生成独立的完整 EC 一致性指标。BLAST 对两条测试查询均返回同 EC 的 Top-1，DIAMOND 的默认配置在这两条查询上没有返回。
- `liu-cath-smoke` 用 BLAST 和 TM-align 实测。唯一的测试查询中，TM-align 的 Top-1 与目标超家族一致，BLAST 的 Top-1 归到另一超家族。两个小面板的结果用于检验标签和指标路径，样本量不足以排名选型。
- TMvec、DHR、ERAST 用合成模型校验了接口，PLMSearch 用合成嵌入校验了原生计分。FoldExplorer 校验了五个图模型的前向计算。本次云环境拒绝访问 Zenodo、Hugging Face、Google Drive 或 Meta 的相关模型文件，五种方法的完整官方权重流程仍待验证。[模型资产和离线布局](docs/representation.md)
- `liu-cath-s20` 的资料解析和固定抽样用测试数据验证。正式 CATH v4.4 文件和 Zenodo 全库未能从当前代理下载。[CATH 资料和交叉检查](docs/liu.md)
