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

chematic 是用 Rust 编写的化学信息学库，可用于分子结构的搜索、分析和绘制。
Python、Rust、Node.js 和浏览器应用共用同一个 Rust 内核。

> **chematic 1.3.14 用 17.2 秒对 100 万个 ChEMBL 分子逐一匹配 100 个 SMARTS 模式。全部 1 亿次判定均与 RDKit 一致。**

其目标是**具备形式化规范并经独立验证的计算内核**：结果不仅与其他工具包的输出对比，
还要用经机器检查的数学规范和独立的参考实现来检验。下文每项结论都注明其依据。[如何确认正确性](#如何确认正确性)

[官方网站](https://chematic.io/) · [文档](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## 速度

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

### v1.3.17 范围

当前版本为 **v1.3.17**。参见[更新记录](https://github.com/kent-tokyo/chematic/releases/tag/v1.3.17)和[发布验证](docs/reference/validation.md)。下一版本的变更见[未发布条目](CHANGELOG.md#unreleased)。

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

## 如何确认正确性

chematic 将保证强度分为三个层级，并为每项结论标明层级。

| 层级 | 含义 | 当前适用范围 |
|---|---|---|
| **已证明** | 由 Lean 4 检查的定理，没有 `sorry`，只使用 Lean 的标准公理。 | Kekulé 赋值（图论部分）：检查器恰好判定该规范；参考搜索是可靠且完备的，**当且仅当**不存在赋值时才找不到。芳构化→Kekulé 化往返：通过检查的往返保持每个原子的价数、氢数和电荷不变，只在环内移动芳香双键（新的双键构成恰好覆盖原先有双键原子的 Kekulé 赋值）。[formal/kekule](formal/kekule/README.md)<br>图编辑（参考模型）：删除原子或键以及重新编号后，每个原子、键、键方向和立体标记都仍位于同一实体上；恒等重排不改变任何内容，因此属性不会丢失。MCS 证书：嵌入检查器恰好判定该规范，且与 `G` 一样大的嵌入就是 `G` 本身。MCS 精确参考：对于默认的双输入目标，Lean 搜索枚举所有对应关系，且其最优值确实可达。SMARTS 预筛选：原子数和必需元素筛选，以及预编译查询要求的键与三原子路径位，都不会排除真实匹配（适用于没有平行键的查询，与原子顺序和路径方向无关）；只要每个查询原子的标签在目标的某个原子上成立，查询原子固定的元素、芳香标志、电荷、氢数和度的原子标签位也不会排除目标。阈值 MCS：三个成对最大值中的最大者是所有至少在一对中有效的候选的上界。MCS 可达性剪枝：按元素的上界不会剪掉有效的扩展。MCS 分支：纳入分支与排除状态（去掉从已映射原子到边界原子的边，只有当其他邻居都无法到达时才排除该原子本身）合起来覆盖搜索节点的所有有效扩展，与目标函数、比较方式和选项无关，因此分支不会丢失最优解；精确参考对键优先目标函数也已证明。含单键、双键、任意键和未指定键的 SMARTS 匹配：穷举参考判定恰好在存在满足所有条件的原子对应时给出“匹配”。环原子（`[R]`）：路径搜索恰好在有简单环经过该原子时给出“是”。规范 SMILES：如果两个分子的规范字符串解析回同一个图且证书检查通过，则两个分子同构（原子、电荷、氢数、同位素、键和四面体立体；E/Z 尚未建模）。环基：通过证书检查（生成森林、环数等于环秩、GF(2) 上逆矩阵的验算）的环集合由简单环组成，线性无关并张成环空间；未证明总大小最小。[formal/graph](formal/graph/README.md)<br>指纹相似性搜索（参考模型）：位数范围、最小通过交集截断和 128 位奇偶折叠筛选，都不会排除舍入后 Tanimoto 值达到阈值的指纹；带剪枝的 top-k 搜索（任意遍历顺序、有界堆、阈值 1.0 专用路径）与全量计算的排名完全一致。前提是 IEEE 754 除法单调，已对分母不超过 4,096 的所有分数检查。[formal/fp](formal/fp/README.md)<br>3D 几何（参考模型，精确有理数）：对叠合的任一输入施加刚体运动都不改变最优 RMSD，且质心差是最佳平移。距离几何上下界的三角平滑（RDKit 的循环，含容差放宽）不会排除满足输入上下界的几何构型，只有在不存在这样的构型时才报告矛盾。对 MMFF94 的键伸缩、范德华和静电项，梯度代码中 `dE/dr` 的闭式是能量公式的导数。在任意旋转加平移下决定 R/S 的有向体积保持不变，在镜像下取反，决定 E/Z 的二面角余弦在两者下都保持不变。不涵盖键角项和扭转项，也不给出 Rust 舍入误差的上界。[formal/geom](formal/geom/README.md) |
| **由已证明的检查器判定** | 用已证明的检查器在生成输入和真实分子上判定 Rust 的输出。 | Rust `kekulize` 在约 220 万个随机图和约 3.3 万个分子上：没有无效赋值，也没有错误拒绝。该过程还发现了 SMILES 解析器的一个缺陷（原子与自身闭环，`C11`），现已修复。每当 Rust 的 Kekulé 化代码变更时都会在 CI 中重新运行。在相同语料（32,412 个分子，417,914 个芳香键）和 16,848 个随机稠环体系上判定芳构化→Kekulé 化往返，0 个失败；第一项检查看不到的两种错误的必须匹配规则都会被发现。<br>Rust 图编辑：约 95 万个编辑步骤逐字段与参考模型比较，没有不一致。Rust MCS：返回的查询必须能嵌入两个输入，不小于 Lean 已验证的任何公共子图，且交换输入或重新编号后大小不变。由此发现了一个真实缺陷（穷举 MCS 可能偏小且依赖输入顺序），已在 #1371 中修复（随 v1.2.9 发布）。对于不超过 6 个原子的输入，Rust 穷举 MCS 在两种输入顺序下、对原子优先和键优先两种目标函数都等于 Lean 的最优值（3 个种子共 67,016 次比较）；包括 #1371 在内的三个分支与上界错误实现都会被发现。<br>SMARTS 预筛选：4,106 个仅含原子的查询在两个 Rust 匹配 API 与 Lean 中给出相同的匹配结果。Rust 生成的键与三原子路径位在 300,054 个生成的和 7,000 个 ChEMBL 查询/目标对上与 Lean 参考值一致，0 个不一致；只在目标一侧按单一方向读取路径的错误实现会被固定用例发现。原子标签位在 40,044 个生成的和 7,000 个 ChEMBL 查询/目标对上与 Lean 参考值一致，查询原子谓词接受的全部 438,600 个原子对都满足其标签；把氢数放进度字段、不计显式 H 邻居、对只部分固定的字段也要求键这三个错误实现都会被发现。<br>含键的 SMARTS 匹配：在 300,051 个查询（不超过 4 个原子）与目标（不超过 6 个原子）上，普通匹配、感知芳香性后的匹配和 `PreparedQuery` 都与 Lean 参考判定一致，假阳性和假阴性均为 0。<br>环原子：在 300,042 个图和 3,256 个 ChEMBL 分子（约 170 万个原子）的每个原子上，`[R]` 和 `[!R]` 都与 Lean 参考判定一致；把连接两个环的链也算作环的错误实现（2-core）会被发现。<br>规范 SMILES：26,138 个不含 E/Z 立体的分子各以 4 种原子顺序写出（104,752 个字符串，35,872 个四面体中心）：每个字符串解析回的图都被认定与输入同构且保留每个四面体构型，各种重新编号都给出相同字符串；写出器中植入的 4 种错误（按输入顺序打破并列、漏写 `+1` 电荷、不校正或反转手性标记）都会被发现。<br>SSSR：在 6,032 个生成图和 5,105 个 ChEMBL 分子（68,878 个环）上，`find_sssr` 及其 Horton 参考实现的每个环集合都被认定为环基；加入相关环、缺少一个环或打乱环原子顺序的错误实现都会被发现。<br>指纹搜索：两种 Rust 索引在 384 万个查询/指纹对（约 13.4 万次搜索，阈值取实际分数及其前后相邻的双精度值）和跨折叠块的 8 位穷举情形上与 Lean 全量计算一致；故意写错的 5 种剪枝或排名步骤都会被发现。<br>3D 几何：Rust 的 Kabsch 叠合在 4,000 个随机点云和 1,378 对 ChEMBL 构象（输入经精确有理数旋转移动）上，距离几何平滑在 6,000 个二进有理数矩阵上（与 Lean 重算完全一致，所有见证构型都被保留），MMFF94 能量和梯度在 1,038 个分子（131 万个原子对项，与精确和之差在 1e-9 以内）上，R/S 与 E/Z 在精确旋转和镜像后的 1,378 个分子（1,439 个中心、335 个双键）上检查，0 个失败；故意植入的 14 种错误都会被发现。 |
| **差分测试** | 在固定语料上与独立实现比较输出，并记录版本和 SHA-256。 | 已发布的 1.3.14 wheel 与 RDKit 2026.9.3：8 项描述符和指纹运算在 1,000 行上全部一致；在 6,000 行 ChEMBL/NCI 数据上，所有 SMARTS、分子查询、`useChirality`、`SubstructLibrary` 和 `TautomerQuery` 比较均一致。[v1.3.14 记录](benchmarks/2026-12-26-wheel-1314/README.md) 在 `main` 上，考虑手性的子结构搜索与 RDKit 的 310,149 次有序比较中没有不一致。<br>在预先登记的未使用数据上与 RDKit 2026.09.3 比较：1,201 个新 PDB 组分的立体化学差异为零；带 FMCS 选项的 MCS 在 2,412 次比较中无不一致；2D 和反应绘图的碰撞与交叉少于 RDKit 和 Indigo。[最新结果](benchmarks/README.md#latest-results-against-rdkit) |

所有已证明的定理、各项检查的覆盖范围以及未覆盖的内容，见[形式验证页面](https://kent-tokyo.github.io/chematic/reference/formal-verification/)（英文）。

超出文档范围时，API **安全失败**：返回类型化错误或诊断信息，而不是近似结果
（例如 `rdkit_compat` 选项、`canonical_smiles_stable_key()` 和 CDXML 解析报告）。

**不保证的内容。** Rust 实现本身没有经过形式化证明；证明覆盖的是规范和 Lean 中的参考搜索，Rust 在已测试的输入上与之对照。
决定哪些原子必须带双键的化学规则沿用 RDKit，没有独立的规范。MCS 的最大性仅在不超过 6 个原子的输入上与独立的精确搜索对照，更大的输入通过与已验证的公共子图比较来测试；编辑的化学层面（化合价、隐式氢）不在图模型范围内。规范化、3D 生成、力场和 pKa/ADMET 经过测试，但未经证明。
与 RDKit 一致只说明兼容，不等于正确：存在数学上确定答案之处，以规范为准。
详情及各版本的验证记录见[验证](docs/reference/validation.md)。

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

1.3.17 之后的版本包含 `chematic-additive-nmrexp-4` 模型，下列数值即该模型的结果。1.3.16 和 1.3.17 的 `nmrexp-3` 精度略低；1.3.15 中模型的 13C 平均误差为 4.0 ppm，1H 为 0.30 ppm。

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
（ETKDGv4 all-in-one、旧版 `generate_3d`、DREIDING 和分子动力学）仍为实验性功能。

轨迹、体积表面、pKa/ADMET、IUPAC 名称生成、Markush/polymer、复杂 CDXML 编辑和 RDKit 风格 API
为实验性功能，或只支持文档说明的子集。

默认行为与 RDKit（目前为 2026.09）一致。chematic 自有的方法以附加的可选模式提供，
实现前先评估需求和维护成本；见[路线图](ROADMAP.md#direction)。

`canonical_smiles()` 不是通用的身份键；需要时只应在文档化范围内使用 fail-closed 的
`canonical_smiles_stable_key()`。

## Chemilva：SDS、GHS 与法规

[Chemilva](https://github.com/kent-tokyo/chemilva) 离线检查 SDS、GHS、化学品法规和混合物信息。它在独立的仓库中开发。

```bash
cargo add chemilva
pip install chemilva
```

`chematic-regulatory`、`-ghs`、`-sds` 以及对应的 Python 模块和 CLI 命令仅作为已弃用的兼容入口保留（[迁移指南](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)）。Chemilva 不保证法规符合性。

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
