# 序列和结构检索工具

本页列出八个本地可执行工具的安装来源和比对设置。可以逐个运行 `python -m homobench deploy --methods METHOD`。部署优先使用工作目录中的工具，也支持已经位于 `PATH` 上的同名工具。建议在一组正式实验中使用同一次部署，并保留工作目录内的 Pixi 锁文件、工具日志和结果文件。

| 方法 | 自动安装版本与来源 | 检索与统一分值 |
| --- | --- | --- |
| BLAST | BLAST+ 2.16.0，Bioconda | `makeblastdb` + `blastp`，按 bit score 排序 |
| DIAMOND | 2.1.11，Bioconda | `makedb` + `blastp`，原生灵敏度和 E-value 筛选，按 bit score 排序 |
| Jackhmmer | HMMER 3.4，Bioconda | 原生默认最多五轮迭代，按最终命中的序列级 bit score 排序 |
| MMseqs2 | 15.6f452，Bioconda | `easy-search`，保留默认预过滤与显著性筛选，按 bit score 排序 |
| Foldseek | [10-941cd33](https://github.com/steineggerlab/foldseek/releases/tag/10-941cd33)，Linux x86_64 AVX2 | `easy-search`，保留默认预过滤与显著性筛选，按 bit score 排序 |
| GTalign | [1.1.2 CPU](https://github.com/minmarg/gtalign_alpha/tree/852f491fa2e90d95138281f6b85fc41f92ef571f)，Linux x86_64 | 关闭 TM-score 预筛选，按查询长度归一化的 TM-score 排序 |
| TM-align | [pylelab/USalign 的 TMalign 独立目标](https://github.com/pylelab/USalign/tree/23f14ffcf8647f2dc1c0e01043db3a7f3a661c28) | 全部查询与目标逐对比较，按查询长度归一化的 TM-score 排序 |
| Dali | [DaliLite v5](https://github.com/liisaholm/DaliLite.v5/tree/152dc04c257019d1714bf198592a69853c3f4681) | 在本地 DAT 上进行系统比对，按程序输出的 Z-score 排序 |

序列工具通过 Pixi 在独立目录安装，通常需要访问 `github.com`、`release-assets.githubusercontent.com` 和 `conda.anaconda.org`。四个结构方法的部署还需要 `raw.githubusercontent.com` 或 `codeload.github.com`。TM-align 需要 `make` 和 C++ 编译器。Dali 需要 `make`、GCC、Perl 和 GNU Fortran。缺少 GNU Fortran 时，部署会在 Linux x86_64 上尝试使用 Pixi 安装编译器。Dali 可通过 `HOMOBENCH_DALI_HOME` 指向已配置的安装根目录，该目录下须有 `bin/dali.pl`、`bin/import.pl` 和 `bin/serialcompare`。Dali 安装路径需要使用字母、数字、点、下划线、连字符和目录分隔符。DaliLite v5 的许可证包含学术和非商业使用条款。[许可证](https://github.com/liisaholm/DaliLite.v5/blob/152dc04c257019d1714bf198592a69853c3f4681/LICENCE)

结构方法使用单链 PDB。结构残基序号需要与对应 FASTA 的位置一致，尤其是输入原始结构存在缺失、插入码或备选构象时。内置 `pdb-smoke` 数据已按观察到的残基重新编号。统一坐标采用 1-based 闭区间；对于结构匹配中的非连续片段，TM-align 和 Dali 的区间表示各侧首末比对位置。Jackhmmer 的迭代 profile 输出采用序列级得分，统一结果中省略位置。

自动构建 Dali 时，会扩大其内置 DSSP 的日期缓冲区，避免两位数日期损坏残基计数。运行时检查导入的 DAT 含有效残基以及每个查询生成了输出表。用 `pdb-smoke` 验证时，Dali 返回五个带坐标的命中，其中 `3hsyA → 3o21A` 的 Z-score 为 46.1。

GTalign 的 CPU 部署固定使用一个线程。小样本重复测试中，用两个线程偶发挂起，用一个线程的 20 次重复运行均完成。Dali 使用串行系统比对。TM-align 的成对命令可按 `--threads` 并发。TM-align 和 Dali 的计算量随查询数和目标数的乘积增长，运行时间与可扩展方法的索引检索不同。
