# chematic

[English](README.md) | [中文](README_zh.md)

[![CI](https://github.com/kent-tokyo/chematic/actions/workflows/ci-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/github/deployments/kent-tokyo/chematic/github-pages?label=docs)](https://kent-tokyo.github.io/chematic/)
[![Coverage](https://github.com/kent-tokyo/chematic/actions/workflows/coverage-status.yml/badge.svg?branch=main)](https://github.com/kent-tokyo/chematic/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/kent-tokyo/chematic/branch/main/graph/badge.svg)](https://app.codecov.io/github/kent-tokyo/chematic)
[![OpenSSF Scorecard](https://img.shields.io/badge/dynamic/json?url=https%3A%2F%2Fapi.scorecard.dev%2Fprojects%2Fgithub.com%2Fkent-tokyo%2Fchematic%3Fsource%3Dreadme&query=%24.score&label=openssf%20scorecard&color=blue)](https://scorecard.dev/viewer/?uri=github.com/kent-tokyo/chematic)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17890/badge)](https://www.bestpractices.dev/projects/17890)
[![PyPI](https://img.shields.io/pypi/v/chematic?logo=pypi)](https://pypi.org/project/chematic/)
[![crates.io](https://img.shields.io/crates/v/chematic?logo=rust)](https://crates.io/crates/chematic)
[![npm](https://img.shields.io/npm/v/@kent-tokyo/chematic?logo=npm)](https://www.npmjs.com/package/@kent-tokyo/chematic)
[![ライセンス](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-MIT)
[![Ask DeepWiki](docs/assets/ask-deepwiki.svg)](https://deepwiki.com/kent-tokyo/chematic)

**主要アルゴリズムを形式証明で裏付け、既定でRDKit互換の結果を返す、ケモインフォマティクスエンジンです。**

chematicは分子構造の検索・解析・描画に使えます。Python、Rust、Node.js、ブラウザから、同じpure-Rustのコアを利用できます。

- **形式証明**：証明は Lean 4 で書かれており、対象はアルゴリズムの数学的なモデルです。Rust のコードそのものは証明していません。Rust の出力は、生成した入力と実際の分子を使ってモデルと照合しています。[証明した範囲としていない範囲](#正しさの確かめ方) · [定理の一覧（英語）](https://kent-tokyo.github.io/chematic/reference/formal-verification/)
- **RDKit互換**：既定の結果はRDKit 2026.09に合わせています。`Mol.ecfp4()` など、chematic独自の方式を使うものは文書に明記しており、RDKitと同じビットは `Mol.rdkit_ecfp4()` で得られます。ChEMBLの100万分子と100種類のSMARTSの照合では、1億件の判定がすべて一致しました。Pythonの `rdkit_compat` は、文書化した範囲でRDKit形式の呼び出しを受け付け、範囲外はエラーで知らせます。[一致の測定結果](docs/reference/rdkit-comparison.md) · [RDKitからの移行](docs/reference/rdkit-migration.md)
- **3D構造**：RDKitは不要です。配座生成（ETKDGv3）、分子の重ね合わせ（RMSDと形状）、MMFF94/UFFによる構造最適化を内蔵しています。試験した分子では、RDKitと同じ結果になりました。[比較表とコード](#3d構造)

[公式サイト](https://chematic.io/) · [ドキュメント](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## 正しさの確かめ方

chematicは根拠を3段階に分け、主張ごとにどの段階かを示します。

| 段階 | 意味 |
|---|---|
| **証明済み** | 参照モデルについての定理。Lean 4 が検査し、`sorry` はなく、使う公理は Lean の標準のものだけです。 |
| **証明に照らして検査** | 定理で裏付けた検査器が、生成した入力と実際の分子について Rust の出力を判定します。 |
| **差分検証** | 固定したデータで、独立した実装（主に RDKit）と Rust の出力を比べます。 |

### 証明し、Rust の出力も検査した範囲

| アルゴリズム | モデルについて証明したこと | Rust の検査件数（すべて失敗0件） |
|---|---|---|
| Kekulé割り当て | 割り当てが存在するとき、かつそのときに限り、参照探索が見つける。 | ランダムグラフ220万件、3.3万分子 |
| グラフ編集 | 原子・結合の削除や番号の付け直しをしても、結合の向きと立体の印は同じ原子・結合に付いたまま残る。 | 編集95万ステップ |
| SMARTS検索 | 分子を読み飛ばす事前選別が、本来の一致を除外しない（結合の選別は、平行結合のないクエリが対象）。 | 生成した34万組、ChEMBLの1.4万組 |
| 最大共通部分構造（MCS） | 枝刈りの上限と分岐の規則が、最適解を失わない。 | 6原子以下の入力で網羅探索67,016件 |
| 環 | `[R]` は単純閉路上の原子とちょうど一致する。検査を通った環の集合はサイクル基底になる（合計サイズの最小性は証明していない）。 | 30.6万グラフ、8,300分子 |
| 正準SMILES | 2つの分子の文字列を読み戻したグラフが同じで、証明書の検査を通れば、同じ分子である。四面体の立体を含み、E/Zは含まない。 | 26,138分子から書き出した104,752文字列 |
| 類似検索 | 候補を除外する上位k件検索が、全件計算と同じ順位を返す。IEEE 754の割り算が単調であることを前提とし、分母4,096以下で確認済み。 | クエリと指紋の組384万件 |
| SDFのレコード | 分割で行が失われず、再開した処理は残りのレコードをちょうど受け取る。 | ランダムな入力15万件 |
| 3D幾何（厳密な有理数） | 最適RMSDは入力の姿勢によらない。距離の上下限の平滑化は、条件を満たす幾何を除外しない。MMFF94の `dE/dr`、`dE/dθ`、ねじれ項はエネルギーの導関数である。回転はR/Sを保ち、鏡像は反転させる。 | MMFF94のペア項131万件、R/SとE/Zは1,378分子 |

証明のソース：[kekule](formal/kekule/README.md)、[graph](formal/graph/README.md)、[fp](formal/fp/README.md)、[sdf](formal/sdf/README.md)、[geom](formal/geom/README.md)。指紋のビット列、SMILESの環番号、グラフの組み立てについては、別の証明検査器を使った実験的な証明があります（[rattle](formal/rattle/README.md)）。指紋のビット列は、Rustのコードそのものを決めた範囲内で検証する試みもあります。類似度の計算は対象外です（[kani](formal/kani/README.md)）。

この取り組みで、実際の不具合も見つかりました。MCSの網羅探索は、本来より小さい結果を返し、入力順で結果が変わることがありました。Leanの検査器が見つけ、ChEMBLでも1,778組中4組で起きていたため、v1.2.9で修正しました。Kekulé化の検査では、原子が自分自身と結合するSMILES（`C11`）をパーサーが受け入れる不具合が見つかり、これも修正済みです。各プロジェクトでは、Rustのコードにわざと誤りを入れ、検査器がそれを検出することも確かめています。

### RDKitとの互換性

仕様から正解が一つに決まるものは、RDKitと違っても、正しい結果を既定にする方針です。1.4.0 からは、配位子を省略したキラルなSMARTSがその例です。芳香族性、記述子、標準化のように定義しだいのものは、RDKit（現在は2026.09）に合わせます。移行がしやすくなり、独立した実装との照合もできるためです。公開版1.3.14のwheelは、ChEMBLとNCIの6,000行で、SMARTS、分子クエリ、`useChirality`、`SubstructLibrary`、`TautomerQuery` のすべての比較がRDKit 2026.9.3と一致しました（[記録](benchmarks/2026-12-26-wheel-1314/README.md)）。試験前に選んでおいた分子では、立体化学の差異は1,201件中0件、MCSの不一致は2,412件中0件です（[最新の結果](benchmarks/README.md#latest-results-against-rdkit)）。

RDKitとの一致が示すのは互換性であり、正しさではありません。

### 保証していないこと

- Rustのコードは形式証明していません。浮動小数点の誤差の上限も示していません。
- 化学の規則には独立した仕様がありません。たとえば、どの原子が二重結合を持つべきかはRDKitに合わせています。
- CIPの順位付け、記述子、2Dの配置、配座生成の全体、pKa/ADMETは、試験済みですが証明していません。
- MCSが最大であることを厳密探索と照合しているのは、6原子以下の入力だけです。それより大きい入力は、Leanが確認した共通部分構造と比べて試験しています。

文書化した範囲の外では、APIは近似せずに**安全側で停止**し、型付きエラーか診断を返します。リリースごとの記録は[検証](docs/reference/validation.md)にあります。

## 速度

**chematic 1.3.14 は、ChEMBL の100万分子を100種類の SMARTS パターンと17.2秒で照合しました。1億件の判定結果はすべて RDKit と一致しました。**

両ライブラリの公開版 Python wheel を使い、GitHub の Linux 機（AMD EPYC）で各処理をシングルスレッドで3回ずつ測定した中央値です。100万件すべてで Morgan 指紋が一致し、TPSA の差は絶対値で 1e-9 以下でした。

| ChEMBL 36 の SMILES 100万件（解析時間を含む） | chematic 1.3.14 | RDKit 2026.9.3 | 所要時間の比（RDKit / chematic） |
|---|---:|---:|---:|
| SMARTS 100種類 | 17.20 秒 | 515.98 秒 | 30.0倍 |
| Morgan 指紋（半径2、2,048ビット） | 10.26 秒 | 102.21 秒 | 10.0倍 |
| TPSA | 6.14 秒 | 78.98 秒 | 12.9倍 |

SMARTS は両者とも事前にコンパイルしました。1分子あたり、chematic は `SmartsSet.get_matches` を1回、RDKit は `HasSubstructMatch` を100回呼び出しています。表の時間にはこの呼び出し時間も含みます。[測定条件と出力の検証](benchmarks/2026-12-26-wheel-1314/README.md) · [速度比較の一覧](https://kent-tokyo.github.io/chematic/reference/speed-comparison/)

Open Babel、CDK、FPSim2 などを含む[6ツールとの比較](benchmarks/2026-12-26-toolkit-landscape-1314.md)では、同じ Linux 機で測った17処理のすべてで chematic が最速でした。

## インストール

```bash
python -m pip install chematic
cargo add chematic --features "smiles,perception,chem,threed,fp"
npm install @kent-tokyo/chematic
```

Python パッケージは conda-forge でも配布しています（Linux x86-64、Intel/Apple シリコンの Mac、Windows）。

```bash
conda install -c conda-forge chematic
```

[インストールと Node.js での初期化](docs/getting_started/installation.md)

Python wheelはC/C++コンパイラを必要とせず、ブラウザではWebAssemblyを使って端末内で分子を処理できます。

SMILES・SMARTS・フィンガープリント・主な記述子・2D SVG だけを使うWebページ向けに、小さな `@kent-tokyo/chematic-lite` パッケージを提供します（1.3.17 の WebAssembly は gzip 後 0.8 MB。通常版は 6.9 MB。結果は通常版と同じ。[README](crates/chematic-wasm-lite/README.md)）。

### v1.4.2 の対応範囲

現在のリリースは **v1.4.2** です。[変更履歴](https://github.com/kent-tokyo/chematic/releases/tag/v1.4.2)と[検証結果](docs/reference/validation.md)を確認できます。次版の変更は[未公開の項目](CHANGELOG.md#unreleased)にまとめています。

## 3D構造

| 処理 | RDKit | chematic（Python） | RDKit 2026.09.3との一致 |
|---|---|---|---|
| 配座生成 | `EmbedMultipleConfs`（ETKDGv3） | `mol.rdkit_embed_multiple_confs(n)` | [開発に使っていないPDBリガンド299件](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)で座標が一致（LinuxとWindows） |
| 構造最適化 | `MMFFOptimizeMolecule`、`UFFOptimizeMolecule` | `mol.rdkit_mmff_optimize(coords)`、`mol.rdkit_uff_optimize(coords)` | 座標が一致。MMFF94は297/297件（同じ記録）、UFFは[297/297件](benchmarks/2027-01-01-compat-3d/README.md) |
| RMSDによる重ね合わせ | `AlignMol`、`GetBestRMS` | `mol.rdkit_align(...)`、`mol.rdkit_best_rms(...)` | [300分子](benchmarks/2027-01-01-compat-3d/README.md)でRMSDと配置が一致 |
| 形状による重ね合わせ | `rdShapeAlign.AlignMol` | `chematic.rdkit_shape_align(...)` | [開発に使っていない1,297組](benchmarks/2026-12-08-rdkit-shape-align/README.md)でスコアと配置が一致 |

RDKitのコードは、`from rdkit` を `from chematic.rdkit_compat` に変えても動きます。このうちUFFと重ね合わせの関数名は、1.4.2の次のリリースから使えます。[コード例と未対応の機能（英語）](docs/reference/3d-rdkit.md)

## 分子の検索と解析

- SMILESやSDFから分子を読み込み、分子量、LogP、トポロジカル極性表面積（TPSA）を計算する。
- SMARTSで指定した部分構造を探す。構造が似た分子を探すには、MorganフィンガープリントとTanimoto係数を使う。
- 複数の分子から最大共通部分構造（MCS）を求める。
- RDKit互換のETKDGv3で3D配座を生成し、MMFF94またはUFFで最適化する。ランダム座標からの開始（`useRandomCoords`）、失敗理由の集計（`trackFailures`）、タイムアウトなど、RDKitの埋め込みオプションも使える。結晶構造に近い配座が欲しいときは `pose_accuracy_conformers()` (= `compact_conformer_ensemble(10, dielectric="distance")`) を推奨する（[推奨手順](docs/reference/checked-conformer-ensembles.md#recommended-for-pose-accuracy)）。開発に使っていないPDBリガンド299件で、同じ手順のRDKitと同じ割合で結晶中の配座を再現した（[事前登録した検証](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)）。
- 分子にIUPAC形式の名前を付ける（実験的）。1.3.15 では、類薬分子5,000件の48%に名前が付いた。残りは名前を付けずに拒否する。付けた名前が推奨IUPAC名とは限らない。
- 英語の体系名から構造をオフラインで読み取る。未対応の名前やあいまいな名前は推測せずエラーにする。Pythonの `chematic.resolve(name, provider="local")` は、`aspirin` などの慣用名も内蔵辞書で調べる。
- 1Hと13CのNMR化学シフトを、信号ごとの不確かさ付きでオフライン推定する（[精度](#nmr化学シフトの推定)）。
- 分子と反応をSVGで描画し、ブラウザやレポートに表示する。
- ファイル形式を1つの関数または `chematic convert` で変換する。1.3.17 は116形式を読み、104形式を書き出せる（[形式の変換](docs/reference/format-conversion.md)）。
- IUPACライブラリで標準InChIとInChIKeyを計算する（Rust、Python、WASM）。データベース照合には標準版のAPIを選んでください。pure-Rust版の`approximate_inchi`と`approximate_inchi_key`（旧`inchi`・`inchi_key`）は標準ではない識別子を返します。[APIと移行ガイド](docs/reference/inchi-migration.md)を参照してください。
- タンパク質・核酸・リガンドの複合体をmmCIFから読み込む。CCDによるリガンド抽出、配列、生物学的集合体、接触、重ね合わせ、ジスルフィド結合、金属配位、二次構造に対応する。1つのAPIによる原子の選択、選択部分の周辺環境の抽出（集合体のコピーをまたぐ場合を含む）、選択部分のmmCIF・PDB書き出し、リガンドのSDF・JSON書き出しもできる（[構造生物学の計画](ROADMAP.md#structural-biology-plan)）。
- 低分子結晶のCIFから、対称操作で重複しない完全な分子を組み立てる。空間群だけを記したCIFにも対応する（`cif_molecules` と、gemmi・spglib と照合済みの空間群表。[結晶の対応範囲](docs/reference/crystal_scope.md)、[空間群](docs/reference/space-groups.md)）。BigSMILESの読み書きは、ランダム共重合体にも対応する（[BigSMILES](docs/reference/bigsmiles.md)）。
- データを使う前に確かめる。SDFファイルを1件ずつ検査する（`chematic validate`）、すべての出力形式で書き出し後に読み戻して確かめる（`chematic convert --checked`）、2つのファイルや分子を観点ごとに比べる（`chematic diff`）、SMARTSが一致しない理由を説明する（[SMARTS不一致の説明](docs/reference/smarts-explain.md)、[SDFの検査](docs/reference/sdf-validate.md)、[検証付き変換](docs/reference/checked-conversion.md)）。
- MDトラジェクトリ（XTC、TRR、DCDなど）を読み書きし、RMSD、RMSF、動径分布関数を計算する。体積グリッド（Cube、MRC、XSF、DelPhi PHI）から等値面を抽出する。

## 使い方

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

`rdkit_compat`の互換範囲は文書化されています。未対応オプションは近似せず、
明示的に失敗します。

## NMR化学シフトの推定

1.4.0 以降のリリースには `chematic-additive-nmrexp-4` モデルが含まれ、以下の数値はこのモデルのものです。1.3.16 と 1.3.17 の `nmrexp-3` はわずかに精度が低く、1.3.15 のモデルの平均誤差は13Cで4.0 ppm、1Hで0.30 ppmです。

`predict_nmr_shifts`（Rust、Python、WASM）は1Hと13Cのシフトをオフラインで推定し、信号ごとに80%の不確かさを付けます。`predict_h1_splitting` は固定ルールにより、1Hの各信号に一次の多重度と典型的なJの範囲を加えます（[出力内容と一致率](docs/reference/nmr-splitting.md)）。

| | 13C | 炭素上の1H |
|---|---:|---:|
| 平均誤差 | 2.8 ppm | 0.26 ppm |
| 誤差の中央値 | 1.6 ppm | 0.14 ppm |

モデルの当てはめに使っていない nmrshiftdb2 のスペクトルで測定しました（[記録](validation/results/nmr_shift_model-nmrexp-4.json)）。立体化学と溶媒は考慮せず、N・O・S上の水素には値を出しません。モデルは [NMRexp](https://zenodo.org/records/17296666)（CC BY 4.0）に当てはめています。

| 条件 | 13Cの平均誤差 | 1Hの平均誤差 |
|---|---:|---:|
| 学習分子にない環骨格 | 3.2 ppm | 0.32 ppm |
| 芳香族ヘテロ環内の炭素（またはその水素） | 3.5 ppm | 0.45 ppm |

80%の不確かさは全体では成り立ちます（81%のシフトが範囲内）。芳香族ヘテロ環には広い不確かさを付け、13Cで79%、1Hで81%が範囲内です。

## 範囲

SMILES/SMARTS、記述子、フィンガープリント、類似度・部分構造検索、主要なMOL/SDF I/O、
文書化済みのRust/Python/Node/WASMバインディングが安定対象です。

3Dでは、RDKit互換のETKDGv3埋め込みとMMFF94最適化を検証済みです。開発に使っていないPDBリガンド299件で、
LinuxとWindowsではRDKit 2026.09.3と同じ座標になりました（[記録](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)）。
対象は、これらの関数を固定シードで使った場合と、試験した分子の範囲です。そのほかの3D経路
（ETKDGv4 all-in-one、DREIDING、分子動力学）は実験的です。

トラジェクトリ、体積表面、pKa/ADMET、IUPAC名の生成、Markush/polymer、CDXML編集、RDKit型APIは、
実験的または文書化された一部の範囲に対応します。

既定の動作は、仕様から正解が決まるものは仕様に、それ以外はRDKit（現在は2026.09）に合わせます。chematic独自の手法は追加のオプトインとして提供し、
実装前に必要性と保守コストを検討します。[ロードマップ](ROADMAP.md#direction)を参照してください。

`canonical_smiles()`は汎用の同一性キーではありません。必要な場合は、文書化された範囲で
安全側に停止する`canonical_smiles_stable_key()`を使用してください。

## Chemilva：SDS・GHS・法規制

[Chemilva](https://github.com/kent-tokyo/chemilva)（ケミルヴァ）は、SDS、GHS、化学物質の法規制、混合物の情報をオフラインで点検します。専用のリポジトリで開発しています。

```bash
cargo add chemilva
pip install chemilva
```

chematic に残していた互換用の入り口は、1.4.0 で削除しました（[移行ガイド](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)）。法令適合を保証するものではありません。

## ガイド

- [選定ガイド](docs/reference/choosing-chematic.md)
- [RDKit・pandas・scikit-learn・DeepChem・KNIMEとの併用](docs/use-cases/python-ecosystem.md)（英語）
- [導入とCookbook](https://kent-tokyo.github.io/chematic/)
- [互換性範囲](docs/reference/compatibility-scope.md)・[RDKit移行](docs/reference/rdkit-migration.md)
- [検証](docs/reference/validation.md)・[ベンチマーク方法](docs/reference/benchmark.md)
- [形式とバインディング](docs/reference/format-capabilities.md)
- [MCPサーバー](crates/chematic-mcp/README.md)
- [ロードマップ](ROADMAP.md)・[アーキテクチャ](ARCHITECTURE.md)・[ガバナンス](GOVERNANCE.md)・[コントリビュート](CONTRIBUTING.md)

## 開発

```bash
cargo test --workspace --all-targets --locked --exclude chematic-py
cargo test -p chematic-py --lib --no-default-features --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
```

## ライセンス

Apache-2.0またはMIT。帰属表示は[NOTICE](NOTICE)を参照してください。
