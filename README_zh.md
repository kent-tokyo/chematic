# chematic

[English](README.md) | [日本語](README_ja.md)

[![CI](https://github.com/kent-tokyo/chematic/actions/workflows/ci-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/github/deployments/kent-tokyo/chematic/github-pages?label=docs)](https://kent-tokyo.github.io/chematic/)
[![Coverage](https://github.com/kent-tokyo/chematic/actions/workflows/coverage-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/kent-tokyo/chematic/branch/main/graph/badge.svg)](https://app.codecov.io/github/kent-tokyo/chematic)
[![OpenSSF Scorecard](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.scorecard.dev%2Fprojects%2Fgithub.com%2Fkent-tokyo%2Fchematic%3Fsource%3Dreadme&query=%24.score&label=openssf%20scorecard&color=blue)](https://scorecard.dev/viewer/?uri=github.com/kent-tokyo/chematic)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17890/badge)](https://www.bestpractices.dev/projects/17890)
[![PyPI](https://img.shields.io/pypi/v/chematic?logo=pypi)](https://pypi.org/project/chematic/)
[![crates.io](https://img.shields.io/crates/v/chematic?logo=rust)](https://crates.io/crates/chematic)
[![npm](https://img.shields.io/npm/v/@kent-tokyo/chematic?logo=npm)](https://www.npmjs.com/package/@kent-tokyo/chematic)
[![许可证](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-MIT)
[![Ask DeepWiki](docs/assets/ask-deepwiki.svg)](https://deepwiki.com/kent-tokyo/chematic)

**核心算法有机器检查的形式化证明支撑、默认结果与 RDKit 兼容的化学信息学引擎。**

chematic 可用于分子结构的搜索、分析和绘制。Python、Rust、Node.js 和浏览器应用共用同一个纯 Rust 内核。

- **形式化证明**：证明用 Lean 4 编写，对象是算法的数学模型，而不是 Rust 代码本身。Rust 代码在生成的输入和真实分子上与这些模型对照测试。[已证明和未证明的范围](#如何确认正确性) · [全部定理（英文）](https://kent-tokyo.github.io/chematic/reference/formal-verification/)
- **RDKit 兼容**：默认结果遵循 RDKit 2026.09。`Mol.ecfp4()` 等采用 chematic 自有方法的例外在文档中注明，`Mol.rdkit_ecfp4()` 返回与 RDKit 相同的位。在 100 万个 ChEMBL 分子和 100 个 SMARTS 模式上，全部 1 亿次判定均一致。Python 的 `rdkit_compat` 在文档说明的范围内接受 RDKit 风格的调用，超出范围则报错。[一致性测量](docs/reference/rdkit-comparison.md) · [从 RDKit 迁移](docs/reference/rdkit-migration.md)
- **3D 结构**：无需 RDKit。内置构象生成（ETKDGv3）、分子叠合（RMSD 和形状）以及 MMFF94/UFF 结构优化，在测试过的分子上结果与 RDKit 相同。[对比表与代码](#3d-结构)

[官方网站](https://chematic.io/) · [文档](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## 如何确认正确性

chematic 将依据分为三个层级，并为每项结论标明层级。

| 层级 | 含义 |
|---|---|
| **已证明** | 关于参考模型的定理，由 Lean 4 检查，没有 `sorry`，只使用 Lean 的标准公理。 |
| **对照证明检查** | 由定理支撑的检查器在生成的输入和真实分子上判定 Rust 的输出。 |
| **差分测试** | 在固定数据上将 Rust 的输出与独立实现（主要是 RDKit）比较。 |

### 已证明，并检查了 Rust 输出的范围

| 算法 | 关于模型已证明的内容 | 已判定的 Rust 运行（均为 0 失败） |
|---|---|---|
| Kekulé 赋值 | 当且仅当赋值存在时，参考搜索能找到它。 | 220 万个随机图，3.3 万个分子 |
| 图编辑 | 删除原子或键以及重新编号后，键方向和立体标记仍位于同一原子和键上。 | 95 万个编辑步骤 |
| SMARTS 搜索 | 用于跳过分子的预筛选不会排除真实匹配（键筛选适用于没有平行键的查询）。 | 34 万个生成的对，1.4 万个 ChEMBL 对 |
| 最大公共子结构（MCS） | 剪枝上界和分支规则不会丢失最优解。 | 在不超过 6 个原子的输入上进行 67,016 次穷举搜索 |
| 环 | `[R]` 恰好匹配位于简单环上的原子。通过检查的环集合是环基；未证明总大小最小。 | 30.6 万个图，8,300 个分子 |
| 规范 SMILES | 如果两个分子的字符串解析回同一个图且通过证书检查，则它们是同一分子。包含四面体立体，不包含 E/Z。 | 由 26,138 个分子写出的 104,752 个字符串 |
| 相似性搜索 | 带剪枝的 top-k 搜索与全量计算的排名一致。前提是 IEEE 754 除法单调，已对不超过 4,096 的分母检查。 | 384 万个查询/指纹对 |
| SDF 记录 | 拆分不会丢失任何行，恢复运行恰好得到剩余的记录。 | 15 万个随机输入 |
| 3D 几何（精确有理数） | 最优 RMSD 与输入姿态无关。距离上下界平滑不会排除有效的几何构型。MMFF94 的 `dE/dr`、`dE/dθ` 和扭转项是能量的导数。旋转保持 R/S，镜像使其反转。 | 131 万个 MMFF94 原子对项；R/S 和 E/Z 为 1,378 个分子 |

证明源码：[kekule](formal/kekule/README.md)、[graph](formal/graph/README.md)、[fp](formal/fp/README.md)、[sdf](formal/sdf/README.md)、[geom](formal/geom/README.md)。指纹位向量、SMILES 环编号和图的构建另有使用其他证明检查器的实验性证明（[rattle](formal/rattle/README.md)）。指纹位向量还有一项试验，在限定范围内直接验证 Rust 代码，不包括相似度计算（[kani](formal/kani/README.md)）。

这项工作发现了真实的缺陷。MCS 穷举搜索曾可能返回偏小且依赖输入顺序的结果；Lean 检查器发现了该问题，在 1,778 个 ChEMBL 对中也有 4 个受影响，已在 v1.2.9 中修复。Kekulé 检查还发现 SMILES 解析器会接受与自身成键的原子（`C11`），同样已修复。每个项目还会在 Rust 代码中故意植入错误，并要求检查器将其发现。

### 与 RDKit 的兼容性

如果规范能给出唯一的正确答案，我们的方针是以该答案为默认结果，即使与 RDKit 不同；从 1.4.0 起，省略配体的手性 SMARTS 就是一例。芳香性、描述符、标准化等取决于定义的结果则遵循 RDKit（目前为 2026.09）。这既便于迁移，也提供了可对照的独立实现。已发布的 1.3.14 wheel 在 6,000 行 ChEMBL 和 NCI 数据上，所有 SMARTS、分子查询、`useChirality`、`SubstructLibrary` 和 `TautomerQuery` 比较均与 RDKit 2026.9.3 一致（[记录](benchmarks/2026-12-26-wheel-1314/README.md)）。在测试前选定的分子上，立体化学在 1,201 个分子中没有差异，MCS 在 2,412 次比较中没有不一致（[最新结果](benchmarks/README.md#latest-results-against-rdkit)）。

与 RDKit 一致说明兼容，不等于正确。

### 不保证的内容

- Rust 代码没有经过形式化证明，也没有给出浮点误差的上界。
- 化学规则没有独立的规范。例如，哪些原子必须带双键沿用 RDKit 的规则。
- CIP 排序、描述符、2D 布局、构象生成的整体流程和 pKa/ADMET 经过测试，但未经证明。
- 只有不超过 6 个原子的输入，MCS 的最大性才与精确搜索对照。更大的输入通过与 Lean 已验证的公共子结构比较来测试。

超出文档范围时，API **安全失败**：返回类型化错误或诊断信息，而不是近似结果。各版本的记录见[验证](docs/reference/validation.md)。

## 速度

**chematic 1.3.14 用 17.2 秒对 100 万个 ChEMBL 分子逐一匹配 100 个 SMARTS 模式。全部 1 亿次判定均与 RDKit 一致。**

在同一台 GitHub 托管的 Linux 机器（AMD EPYC）上使用已发布的 Python wheel，单线程运行每项任务各三次，表中为中位数。两个工具包均处理了全部记录，Morgan 指纹逐条一致，TPSA 的绝对误差均不超过 1e-9。

| 100 万条 ChEMBL 36 SMILES（含解析时间） | chematic 1.3.14 | RDKit 2026.9.3 | 耗时比（RDKit / chematic） |
|---|---:|---:|---:|
| 100 个 SMARTS 模式 | 17.20 秒 | 515.98 秒 | 30.0 倍 |
| Morgan 指纹（半径 2，2,048 位） | 10.26 秒 | 102.21 秒 | 10.0 倍 |
| TPSA | 6.14 秒 | 78.98 秒 | 12.9 倍 |

两个工具包都预先编译了 SMARTS 模式。对于每个分子，chematic 调用一次 `SmartsSet.get_matches`，RDKit 调用 100 次 `HasSubstructMatch`。表中的时间包含这些调用开销。[测量条件与结果核对](benchmarks/2026-12-26-wheel-1314/README.md) · [更多速度对比](https://kent-tokyo.github.io/chematic/reference/speed-comparison/)

在[与六个工具包的对比](benchmarks/2026-12-26-toolkit-landscape-1314.md)（包括 Open Babel、CDK 和 FPSim2）中，chematic 在同一台 Linux 机器上测试的 17 项操作中均为最快。

## 安装

```bash
python -m pip install chematic
cargo add chematic --features "smiles,perception,chem,threed,fp"
npm install @kent-tokyo/chematic
```

Python 包也可从 conda-forge 安装（Linux x86-64、Intel 和 Apple 芯片的 macOS、Windows）。

```bash
conda install -c conda-forge chematic
```

[安装与 Node.js 初始化](docs/getting_started/installation.md)

安装 Python wheel 无需 C/C++ 编译器。在浏览器中，WebAssembly 可直接在用户设备上处理分子数据。

只需要 SMILES、SMARTS、指纹、常用描述符和 2D SVG 的网页可以使用更小的 `@kent-tokyo/chematic-lite` 包（1.3.17 的 WebAssembly 经 gzip 压缩后为 0.8 MB，完整包为 6.9 MB，结果与完整包相同；[README](crates/chematic-wasm-lite/README.md)）。

### v1.4.2 范围

当前版本为 **v1.4.2**。参见[更新记录](https://github.com/kent-tokyo/chematic/releases/tag/v1.4.2)和[发布验证](docs/reference/validation.md)。下一版本的变更见[未发布条目](CHANGELOG.md#unreleased)。

## 3D 结构

| 任务 | RDKit | chematic（Python） | 与 RDKit 2026.09.3 的一致性 |
|---|---|---|---|
| 构象生成 | `EmbedMultipleConfs`（ETKDGv3） | `mol.rdkit_embed_multiple_confs(n)` | 在 [299 个未用于开发的 PDB 配体](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)上坐标相同（Linux 和 Windows） |
| 结构优化 | `MMFFOptimizeMolecule`、`UFFOptimizeMolecule` | `mol.rdkit_mmff_optimize(coords)`、`mol.rdkit_uff_optimize(coords)` | 坐标相同：MMFF94 为 297/297（同一记录），UFF 为 [297/297](benchmarks/2027-01-01-compat-3d/README.md) |
| RMSD 叠合 | `AlignMol`、`GetBestRMS` | `mol.rdkit_align(...)`、`mol.rdkit_best_rms(...)` | 在 [300 个分子](benchmarks/2027-01-01-compat-3d/README.md)上 RMSD 和位姿相同 |
| 形状叠合 | `rdShapeAlign.AlignMol` | `chematic.rdkit_shape_align(...)` | 在 [1,297 对未用于开发的分子](benchmarks/2026-12-08-rdkit-shape-align/README.md)上得分和位姿相同 |

将 `from rdkit` 改为 `from chematic.rdkit_compat` 后，RDKit 代码也可运行；其中 UFF 和叠合函数名将在 1.4.2 之后的版本中提供。[示例与尚不支持的功能（英文）](docs/reference/3d-rdkit.md)

## 分子搜索与分析

- 从 SMILES 或 SDF 读取分子，计算分子量、LogP 和拓扑极性表面积（TPSA）。
- 用 SMARTS 搜索指定的子结构，或用 Morgan 指纹和 Tanimoto 系数查找结构相似的分子。
- 求出多个分子的最大公共子结构（MCS）。
- 用与 RDKit 兼容的 ETKDGv3 生成 3D 构象，并用 MMFF94 或 UFF 优化。也可使用 RDKit 的嵌入选项，如随机坐标起始（`useRandomCoords`）、失败原因统计（`trackFailures`）和超时。需要接近晶体结构的构象时，推荐使用 `pose_accuracy_conformers()` (= `compact_conformer_ensemble(10, dielectric="distance")`)（[推荐方法](docs/reference/checked-conformer-ensembles.md#recommended-for-pose-accuracy)）。在 299 个未用于开发的 PDB 配体上，重现晶体构象的比例与采用相同方法的 RDKit 相同（[预注册测试](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)）。
- 为分子生成 IUPAC 风格的名称（实验性）。在 1.3.15 中，5,000 个类药分子中有 48% 得到名称，其余会被拒绝。给出的名称不一定是 IUPAC 首选名称。
- 离线将英文系统命名解析为结构；不支持或有歧义的名称会报错，不作猜测。Python 的 `chematic.resolve(name, provider="local")` 还能用内置词典查询 `aspirin` 等俗名。
- 离线估算 1H 和 13C NMR 化学位移，并给出每个信号的不确定度（[精度](#nmr-化学位移估算)）。
- 将分子和反应绘制为 SVG，用于网页和报告。
- 用一个函数或 `chematic convert` 转换文件格式：1.3.17 可读取 116 种、写出 104 种（[格式转换](docs/reference/format-conversion.md)）。
- 使用 IUPAC 库计算标准 InChI 和 InChIKey（Rust、Python 和 WASM）。数据库检索请使用标准 API；纯 Rust 的 `approximate_inchi` 和 `approximate_inchi_key`（原 `inchi`、`inchi_key`）生成的是非标准标识符。详见 [API 与迁移指南](docs/reference/inchi-migration.md)。
- 从 mmCIF 读取蛋白质、核酸和配体复合物：基于 CCD 的配体提取、序列、生物组装体、接触、叠合、二硫键、金属配位和二级结构。还可用统一的 API 选择原子、提取选区的局部环境（包括跨组装体副本），以及将选区写出为 mmCIF 或 PDB、将配体写出为 SDF 和 JSON（[结构生物学计划](ROADMAP.md#structural-biology-plan)）。
- 从小分子晶体 CIF 构建完整且对称不重复的分子，也支持只给出空间群的 CIF（`cif_molecules` 及已与 gemmi、spglib 核对的空间群表；[晶体范围](docs/reference/crystal_scope.md)、[空间群](docs/reference/space-groups.md)）。BigSMILES 可以读写，包括无规共聚物（[BigSMILES](docs/reference/bigsmiles.md)）。
- 在使用数据之前先检查：逐条检查 SDF 文件（`chematic validate`），对每种输出格式写出后读回核对（`chematic convert --checked`），按方面比较两个文件或分子（`chematic diff`），并解释 SMARTS 查询为何不匹配（[SMARTS 不匹配说明](docs/reference/smarts-explain.md)、[SDF 检查](docs/reference/sdf-validate.md)、[带检查的转换](docs/reference/checked-conversion.md)）。
- 读写 MD 轨迹（XTC、TRR、DCD 等），计算 RMSD、RMSF 和径向分布函数；从体积网格（Cube、MRC、XSF、DelPhi PHI）提取等值面。

## 使用

```python
import chematic

mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print(mol.mw, mol.logp, mol.tpsa)
print(mol.has_substructure("[OH]"))
```

```rust
use chematic::smiles::parse;

fn main() {
    let mol = parse("c1ccccc1").expect("valid SMILES");
    println!("{}", mol.atom_count()); // 6
}
```

```js
import init, { parse_smiles, get_descriptors_json } from "@kent-tokyo/chematic";

await init();
const mol = parse_smiles("CCO");
try {
  console.log(JSON.parse(get_descriptors_json(mol)));
} finally {
  mol.free();
}
```

`rdkit_compat` 仅覆盖已文档化的子集；不支持的选项会明确失败而非静默近似。

## NMR 化学位移估算

1.4.0 及之后的版本包含 `chematic-additive-nmrexp-4` 模型，下列数值即该模型的结果。1.3.16 和 1.3.17 的 `nmrexp-3` 精度略低；1.3.15 中模型的 13C 平均误差为 4.0 ppm，1H 为 0.30 ppm。

`predict_nmr_shifts`（Rust、Python、WASM）离线估算 1H 和 13C 化学位移，并为每个信号给出 80% 不确定度。`predict_h1_splitting` 按固定规则为每个 1H 信号给出一级裂分多重度和典型的 J 范围（[输出内容与一致率](docs/reference/nmr-splitting.md)）。

| | 13C | 碳上的 1H |
|---|---:|---:|
| 平均误差 | 2.8 ppm | 0.26 ppm |
| 误差中位数 | 1.6 ppm | 0.14 ppm |

以上在模型未拟合过的 nmrshiftdb2 谱图上测得（[记录](validation/results/nmr_shift_model-nmrexp-4.json)）。未考虑立体化学和溶剂，N、O、S 上的氢不给出数值。模型拟合自 [NMRexp](https://zenodo.org/records/17296666)（CC BY 4.0）。

| 子集 | 13C 平均误差 | 1H 平均误差 |
|---|---:|---:|
| 训练分子中没有的环骨架 | 3.2 ppm | 0.32 ppm |
| 芳杂环中的碳（或其上的氢） | 3.5 ppm | 0.45 ppm |

80% 不确定度在总体上成立（81% 的位移落在范围内）。芳杂环给出更宽的不确定度，13C 有 79%、1H 有 81% 落在范围内。

## 范围

SMILES/SMARTS、描述符、指纹、相似度和子结构搜索、常用 MOL/SDF I/O 以及已文档化的
Rust/Python/Node/WASM 绑定属于稳定范围。

3D 方面，与 RDKit 兼容的 ETKDGv3 嵌入和 MMFF94 优化已经过验证：在开发中未使用的 299 个 PDB 配体上，
Linux 和 Windows 的坐标与 RDKit 2026.09.3 相同（[记录](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)）。
该结论仅适用于这些函数在固定随机种子下、针对测试过的分子。其他 3D 路径
（ETKDGv4 all-in-one、DREIDING 和分子动力学）仍为实验性功能。

轨迹、体积表面、pKa/ADMET、IUPAC 名称生成、Markush/polymer、复杂 CDXML 编辑和 RDKit 风格 API
为实验性功能，或只支持文档说明的子集。

有明确规范答案的默认行为以规范为准，其余遵循 RDKit（目前为 2026.09）。chematic 自有的方法以附加的可选模式提供，
实现前先评估需求和维护成本；见[路线图](ROADMAP.md#direction)。

`canonical_smiles()` 不是通用的身份键；需要时只应在文档化范围内使用 fail-closed 的
`canonical_smiles_stable_key()`。

## Chemilva：SDS、GHS 与法规

[Chemilva](https://github.com/kent-tokyo/chemilva) 离线检查 SDS、GHS、化学品法规和混合物信息。它在独立的仓库中开发。

```bash
cargo add chemilva
pip install chemilva
```

chematic 中保留的兼容入口已在 1.4.0 中移除（[迁移指南](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)）。Chemilva 不保证法规符合性。

## 指南

- [选择指南](docs/reference/choosing-chematic.md)
- [与 RDKit、pandas、scikit-learn、DeepChem、KNIME 搭配使用](docs/use-cases/python-ecosystem.md)（英文）
- [入门与 Cookbook](https://kent-tokyo.github.io/chematic/)
- [兼容性范围](docs/reference/compatibility-scope.md) 与 [RDKit 迁移](docs/reference/rdkit-migration.md)
- [验证](docs/reference/validation.md) 与 [基准方法](docs/reference/benchmark.md)
- [格式和绑定](docs/reference/format-capabilities.md)
- [MCP 服务](crates/chematic-mcp/README.md)
- [路线图](ROADMAP.md)、[架构](ARCHITECTURE.md)、[治理](GOVERNANCE.md) 与 [贡献指南](CONTRIBUTING.md)

## 开发

```bash
cargo test --workspace --all-targets --locked --exclude chematic-py
cargo test -p chematic-py --lib --no-default-features --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
```

## 许可证

采用 Apache-2.0 或 MIT。归属信息见 [NOTICE](NOTICE)。
