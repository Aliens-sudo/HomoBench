# 评测数据与应用场景

## 可自动构建的公开面板

| 数据集 | 查询与候选 | 评测证据 | 下载入口 |
| --- | --- | --- | --- |
| `pdb-smoke` | 3 条查询，6 条候选。每条均有链 A 的实验坐标和观测序列。 | AMPA 受体 N 端旁系同源域和 CATH v4.0 超家族 3.90.400.10 的组内配对为正例。泛素与 crambin 是已选的跨折叠阴性对照。其余跨组结果标为未判定。 | [ProDy 坐标快照](https://github.com/prody/ProDy/tree/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/tests/datafiles) · [CATH 工具实验域与分类](https://github.com/UCLOrengoGroup/cath-tools/tree/d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/multi_ssap_superpose_3.90.400.10) · [3HSY](https://www.rcsb.org/structure/3HSY) · [3O21](https://www.rcsb.org/structure/3O21) |
| `care-ec` | 3 条 CARE 留出查询，14 条 CARE 训练库候选。包括脂肪酶、纤维素酶及其他公开参考酶。使用原始氨基酸序列。 | `function.tsv` 记录已发表 CARE 快照中有相同完整 EC 编号的配对，编号无交集的配对未判定。主标签 `labels.tsv` 只包含表头，全部同源关系未判定。 | [<30% 查询表](https://raw.githubusercontent.com/jsunn-y/CARE/e570c36300bce1dd345bb726612784e518aae6b9/splits/task1/30_protein_test.csv) · [30–50% 查询表](https://raw.githubusercontent.com/jsunn-y/CARE/e570c36300bce1dd345bb726612784e518aae6b9/splits/task1/30-50_protein_test.csv) · [候选来源](https://raw.githubusercontent.com/jsunn-y/CARE/e570c36300bce1dd345bb726612784e518aae6b9/splits/task1/protein_train.csv) · [CARE 归档](https://zenodo.org/records/14004425) |

`pdb-smoke` 和 `care-ec` 的下载地址固定到上游 Git 提交，对每个输入校验 SHA-256。首次构建 `care-ec` 需下载约 89 MB。构建成功后 `provenance.json` 保存输入来源与输出校验和，重复运行可校验本地缓存。若要重建，使用另一个输出目录或先移走原目录。

`pdb-smoke` 从首模型链 A 选取有 Cα 的氨基酸。替代构象按 Cα 占有率确定。观测结构使用连续编号，使工具返回的残基位置可与 FASTA 对应。原 PDB 编号和插入码保存在 `residues.tsv`。全库的查询与候选之间无完全相同的 FASTA。验证组是 CATH 域，测试组是 AMPA 域。每组规模只适合验证管线与结果格式。

`care-ec` 用三酰甘油脂肪酶查询 P40601 作验证组，用纤维素酶查询 P16218 与 O08342 作测试组。候选表全量保留每个被选条目的 CARE EC 编号。评分使用 `function.tsv`。由于没有同条件测得的负例，该面板可检查已知功能证据的召回、未判定比例与评分过程，无法估计实验确认的误注释率。冻结日期与独立实验来源应在正式时间留出评测中单独补齐。

Liu 等 CATH-S20 的公开分类表可用于 `liu-cath-smoke` 自动下载结构子集，也可用于 `liu-cath-s20` 导入完整版本的官方域序列。规模、结构输入条件、标签定义与下载入口见 [CATH-S20 说明](liu.md)。

## 方案 13 项任务的公开资源

下表区分公开输入与将输入转化为可评分评测所需的证据。成果发布页含多个文件时，先冻结实际使用的发布版本和文件，然后记录配对标签制作过程。涉及实验终点的任务需要对应的独立标注或统一的下游程序。

| 方案任务 | 下载入口 | 制作正式评测所需的关键处理 |
| --- | --- | --- |
| 1. 远同源发现 | [Liu 等数据与脚本](https://zenodo.org/records/19688505) · [作者代码](https://github.com/YuanLiu-SJTU/protein-search-benchmark) · [CATH](https://www.cathdb.info/download) · [ECOD](https://prodata.swmed.edu/ecod/) | 对齐域 ID 和版本，筛出同超家族正例及有证据的结构类似物。记录 CATH、ECOD 冲突及未判定配对。 |
| 2. 多域结构与边界 | [Liu 等多域基准](https://zenodo.org/records/19688505) · [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) · [TED](https://ted.cathdb.info/) | 将实验域映射到全长序列两侧坐标。区分共享域、顺序与数量一致的全长架构。TED 预测标签应独立汇报。 |
| 3. 具体功能迁移 | [GO 历史快照](https://geneontology.org/docs/go-archives/) · [Rhea 下载](https://www.rhea-db.org/help/download) · [CARE 数据](https://zenodo.org/records/14004425) | 构造旧库与后取得的实验功能标签。保留实验条件、证据代码及可靠模板是否在库。 |
| 4. 跨物种正交候选 | [QfO 2022.1 发布](https://zenodo.org/records/10517603) · [ID 映射](https://zenodo.org/records/10517603/files/mapping.json.gz) · [SwissTrees 真值](https://zenodo.org/records/10517603/files/ReconciledTrees_SwissTrees.drw) · [参考评测](https://orthology.benchmarkservice.org/proxy/doc) · [十字花科数据](https://doi.org/10.5061/dryad.8sf7m0cw8) | 将序列映射到基因与共线性/基因树证据，分别记录共同正交拷贝和同家族旁系对照。 |
| 5. 基因家族历史 | [果蝇基因组比对与位点](https://doi.org/10.6084/m9.figshare.19989395) · [论文与补充材料](https://doi.org/10.1038/s41467-024-45028-1) | 比较外群编码、非编码和未判定证据。蛋白库漏收与基因组缺失分别模拟。 |
| 6. 单体结构 MSA/模板 | [CASP 数据入口](https://predictioncenter.org/) · [CASP16 靶标](https://predictioncenter.org/casp16/targetlist.cgi) | 固定靶标发布前的搜索库和预测器。仅改变同源候选或模板选择，记录独立实验结构。 |
| 7. 复合物与互作界面 | [CASP16 复合物评估](https://doi.org/10.1002/prot.70068) · [PDB 下载](https://www.wwpdb.org/ftp/pdb-ftp-sites) · [DiffPALM](https://pubmed.ncbi.nlm.nih.gov/38913900/) | 准备双链候选、实验链身份及界面。固定链间配对与预测流程，保留旁系拷贝竞争。 |
| 8. 变体效应 | [ProteinGym v1.3 替换突变 ZIP](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip) · [插缺突变 ZIP](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_indels.zip) · [MSA ZIP](https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_msa_files.zip) | 确认实验测量对象、条件及读数方向，固定 MSA 构建和评分器后比较读数排序。 |
| 9. 跨物种细胞类型 | [BENGAL AnnData 文件归档](https://figshare.com/articles/dataset/Single_cell_data_used_in_the_BENGAL_pipeline/29604461) · [BENGAL 代码](https://github.com/Papatheodorou-Group/BENGAL) · [Biodiversity Cell Atlas 门户](https://portal.biodiversitycellatlas.org/) | 冻结供体划分与表达预处理。需有独立支持的跨物种类型标注和谱系特有对照。 |
| 10. 宏基因组蛋白片段 | [CAMI II 海洋数据评测表 TSV](https://raw.githubusercontent.com/CAMI-challenge/data/60baec9f02efadef2465484509740562a3f63244/CAMI2/challenge/marine/genome_binning.tsv) · [短读长组装真值映射](https://raw.githubusercontent.com/CAMI-challenge/second_challenge_evaluation/501b543f65d62e5c1d6c3813be0badcac5e079ca/binning/genome_binning/marine_dataset/data/ground_truth/gsa_pooled_mapping_short.binning) · [CAMI 发布归档](https://zenodo.org/communities/cami/) · [MGnify Proteins](https://www.ebi.ac.uk/metagenomics/proteins/) | 从已知来源基因构造成对的完整/截断查询，并独立记录片段来源和家族。 |
| 11. 天然酶筛选 | [PET 水解酶源数据](https://pmc.ncbi.nlm.nih.gov/articles/PMC12455559/) · [分析文件](https://zenodo.org/records/15361079) | 从相同底物与测量条件提取实测活性，分别标记未表达和未测。 |
| 12. 蛋白组完整性 | [OMArk 数据](https://doi.org/10.5281/zenodo.10034236) · [BUSCO 谱系库](https://busco-data.ezlab.org/v5/data/lineages/) | 冻结参考蛋白组与独立家族。保存删除、截断和复制的基因清单并复核真实拷贝变化。 |
| 13. 跨物种磷酸化 | [ABA 蛋白组与磷酸化补充数据](https://pmc.ncbi.nlm.nih.gov/articles/PMC12922155/) | 先独立确认蛋白对应，再用唯一可定位的磷酸肽和人工核查局部坐标评分。 |

上游数据按各项目许可使用。Liu 等代码库标有 CC BY-NC 4.0，下载实验数据前请查看相应 Zenodo 记录的许可。各任务的发表日期、基准上游训练重叠、物种划分和结构可得性都是正式报告的变量。相同的排名可以用域、功能、正交等证据表分别评分。

QfO 2022.1 文件名来自官方评测服务的获取脚本。ProteinGym v1.3 的 ZIP 路径和 BENGAL 的 AnnData 归档由上游文档给出。本环境的代理阻止了 Zenodo、ProteinGym 文件主机和 Figshare 的下载验证。CAMI II 海洋评测表 TSV 与短读长组装真值映射均已下载并核对格式。[QfO 获取脚本](https://github.com/qfo/benchmark-webservice/blob/c0854a96c1a0fd7f2a891d971af0863002fabc90/fetch_reference_data.py) · [ProteinGym v1.3 资源清单](https://github.com/OATML-Markslab/ProteinGym/blob/144fe22b07dfaeec2b366f2346203a9838a55b4c/README.md#resources) · [BENGAL 下载说明](https://github.com/Papatheodorou-Group/BENGAL/blob/9625eb858feee52d00b2860115e2e692097097de/README.md#data)
