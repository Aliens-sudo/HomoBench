# 表示学习检索方法

用 `python3 -m homobench deploy --methods METHOD` 安装单个方法，再用
`python3 -m homobench run --dataset-dir /path/to/dataset --methods METHOD` 运行。
默认工作目录为 `.homobench`，两个命令均可通过 `--workspace` 指向同一位置。
下面的路径以 `$WORKSPACE/tools` 为根。在每次运行目录中保留模型日志和原生输出。
这些方法提供候选排名，命中行中的残基坐标留空。

| 方法 | 输入 | 运行方式和数据 |
| --- | --- | --- |
| GraSR | PDB | 克隆固定版本，下载其五个官方权重并校验，编码 PDB 图，使用作者代码中的长度加权余弦相似度。 [来源](https://github.com/chunqiux/GraSR) |
| FoldExplorer | PDB | 从结构读出 Cα 对应序列，经 ESM-2 和官方五模型集成后用余弦相似度排名。推荐 GPU。 [来源](https://github.com/YuanLiu-SJTU/FoldExplorer) |
| TMvec | FASTA | 作者推荐的维护版，使用 Swiss-Model TMvec 和 ProtT5，余弦相似度。原生长度上限 1,024 个残基，跳过情况记录在 `length-filtered.tsv`。 [来源](https://github.com/valentynbez/tmvec) · [TMvec 权重](https://huggingface.co/scikit-bio/tmvec-swissmodel) · [ProtT5 权重](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) |
| PLMSearch | FASTA | 用作者的 ESM-1b 均值嵌入和 SS-predictor 对所有候选进行打分。此配置未启用 Pfam 预筛，且保留官方 ESM 编码的 1,022 个残基截断。 [来源](https://github.com/maovshao/PLMSearch) · [权重归档](https://zenodo.org/records/11480660) |
| DHR | FASTA | 作者推荐给同源检索评测的 `v1`，使用其 43M ESM-1 编码器、400 残基截断、点积检索。保留 DHR 检索输出，便于接统一后处理。 [来源](https://github.com/ml4bio/Dense-Homolog-Retrieval/tree/v1) · [DHR 权重](https://drive.google.com/file/d/1fRqMwaiWnZ0msW_pp3ircaMIeIVxc4CX/view) |
| ERAST | FASTA | 本地蛋白版使用 ESM-2、Pfam 37.0 和 EHSM 重排。原生输出只有顺序，统一格式中的分数为负名次，适用于排名指标。 [来源](https://github.com/TencentAILabHealthcare/ERAST/tree/main/pipeline) · [ESM-2 权重](https://huggingface.co/facebook/esm2_t33_650M_UR50D) · [EHSM 权重](https://zenodo.org/records/16879060) · [Pfam 37.0](https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.0/) |

## 模型文件与离线目录

默认先使用以下路径中已有的模型。没有本地模型时，部署或首次运行会尝试从表中的
服务下载。模型较大，运行前应预留磁盘、内存和显存。使用自定义镜像或完全离线时，
按以下布局预置从官方来源获取的文件。记录本地模型版本和文件哈希有助于复现。

- **TMvec** 把 Hugging Face 的两个模型快照分别放在 `TMvec/models/tmvec/` 和
  `TMvec/models/prott5/`。保留配置、权重和分词器文件。缺少目录时，首次运行
  从 Hugging Face 载入所需模型。
- **PLMSearch** 把官方归档中的 `plmsearch_data/model/plmsearch.sav` 放在
  `PLMSearch/models/plmsearch.sav`。有 ESM 权重时也将
  `esm1b_t33_650M_UR50S.pt` 及对应的 `-contact-regression.pt` 放在同目录。
  部署从 Zenodo 下载归档并校验时，仅保留模型文件。已有预测器时会保留现有模型。
- **DHR** 把 v1 权重放在 `DHR/models/fastmsa-cpu.ckpt`。部署默认通过作者的
  Google Drive 链接下载。运行还需 fair-esm 的 `esm1_t6_43M_UR50S.pt` 与
  `esm1_t6_43M_UR50S-contact-regression.pt`。可以把它们放在
  `DHR/torch/hub/checkpoints/`，或用自定义 `TORCH_HOME`。
  [ESM 模型下载说明](https://github.com/facebookresearch/esm#available-models-and-datasets)
- **ERAST** 把官方 EHSM 分类模型放在 `ERAST/models/ehsm/`，把 ESM-2
  Hugging Face 快照放在 `ERAST/models/esm2/`。部署从 Zenodo 下载并校验 EHSM，
  运行时缺少本地 ESM-2 则从 Hugging Face 载入。部署还会下载并压制 Pfam 37.0，
  本地已有文件时也可将 `Pfam-A.hmm`、`Pfam-A.hmm.dat` 与
  `hmmpress` 输出的四个 `.h3*` 文件放在 `ERAST/pfam/`。HMMER 可以在
  PATH 中提供，或由 Jackhmmer 的部署步骤安装。
  `HOMOBENCH_ERAST_NO_RERANK=1` 可运行无 EHSM 重排的消融配置。
- **FoldExplorer** 自动下载 ESM-2 650M 权重及接触预测权重，也可使用
  `${TORCH_HOME}/hub/checkpoints/`，其中放置 `esm2_t33_650M_UR50D.pt` 与
  `esm2_t33_650M_UR50D-contact-regression.pt`。默认缓存为 `FoldExplorer/torch-cache/hub/checkpoints/`。
  [模型发布页](https://github.com/facebookresearch/esm#available-models-and-datasets)

## 实现差异与验证

- 默认每个方法有独立 Python 环境。TMvec、PLMSearch、DHR、ERAST 可用
  `HOMOBENCH_<METHOD>_PYTHON=/absolute/path/to/python` 指定预装环境。变量中的
  方法名用大写。可通过 `HOMOBENCH_TORCH_INDEX` 指定 PyTorch 的 CPU/CUDA
  wheel 索引。Python 3.11 或 3.12 更适合已固定的依赖版本。
- TMvec 使用维护版向量器和 FAISS 查找。当前维护版命令行的结果写出会把目标
  ID 当作行标签，因此 HomoBench 由查询批次和 FAISS 索引直接生成结果行。
- ERAST 的蛋白流程在进程内补上上游缺少的 PyTorch 导入、将蛋白模式显式传给嵌入函数、补齐无 Pfam 命中的空标注，并处理零个待重排候选。这些兼容处理保持已打补丁的源版本号可追踪。
- 大库上，全量查询与候选的配对开销可达 `O(Q×T)`，带重排时尤其明显。
  建议先在一个固定的小库验证流程和资源需求。此表中的本地流程与公开服务的
  预建数据库、筛选配置和硬件不同，结果需要按各自运行配置解读。
