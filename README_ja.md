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

chematicは、分子構造の検索・解析・描画に使えるRust製のケモインフォマティクスライブラリです。
Python、Rust、Node.js、ブラウザから同じRustコアを利用できます。

> **chematic 1.3.14 は、ChEMBL の100万分子を100種類の SMARTS パターンと17.2秒で照合しました。1億件の判定結果はすべて RDKit と一致しました。**

目指すのは**形式仕様と独立検証を備えた計算カーネル**です。結果は他のツールキットの出力と
比べるだけでなく、機械検証された数学的仕様と独立した参照実装で確かめます。以下の各主張には、
どの根拠に基づくかを明記しています。[正しさの確かめ方](#正しさの確かめ方)

[公式サイト](https://chematic.io/) · [ドキュメント](https://kent-tokyo.github.io/chematic/) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## 速度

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

### v1.3.17 の対応範囲

現在のリリースは **v1.3.17** です。[変更履歴](https://github.com/kent-tokyo/chematic/releases/tag/v1.3.17)と[検証結果](docs/reference/validation.md)を確認できます。次版の変更は[未公開の項目](CHANGELOG.md#unreleased)にまとめています。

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

## 正しさの確かめ方

chematicは保証の強さを3段階に分け、主張ごとにどの段階かを示します。

| 段階 | 意味 | 現在の対象 |
|---|---|---|
| **証明済み** | Lean 4で検査された定理。`sorry`なし、Lean標準の公理のみ。 | Kekulé割り当て（グラフ部分）：検査器が仕様をちょうど判定すること。参照探索が健全かつ完全で、割り当てが存在しないとき**に限り**見つからないこと。芳香族化→Kekulé化の往復：検査を通った往復では、すべての原子の価数・水素数・電荷が変わらず、芳香族の二重結合が環の中で移動するだけであること（新しい二重結合は、元々二重結合を持っていた原子をちょうど覆うKekulé割り当てになる）。[formal/kekule](formal/kekule/README.md)<br>グラフ編集（参照モデル）：原子・結合の削除と番号付け直しで、原子・結合・結合方向・立体の印がすべて同じ実体に付いたまま残ること、恒等の並べ替えでは何も変わらず属性が失われないこと。MCSの証明書：埋め込み検査器が仕様をちょうど判定し、`G`と同じ大きさの埋め込みは`G`そのものであること。MCSの厳密参照：既定の2入力目的について、Leanの探索がすべての対応を列挙し、その最適値が実際に達成されること。SMARTSの事前選別：原子数と必須元素による選別、および準備済みクエリが要求する結合と3原子経路のビットが、本来の一致を除外しないこと（平行結合のないクエリについて、原子の順序や経路をたどる向きによらない）。クエリ原子が固定する元素・芳香族フラグ・電荷・水素数・次数のビットも、各クエリ原子のラベルが対象のどれかの原子で成り立つ限り、対象を除外しないこと。しきい値MCS：3組のペアごとの最大値のうち最大のものが、少なくとも1組で有効な候補すべての上限になること。MCSの到達可能性による枝刈り：元素ごとの上限が有効な拡張を切り捨てないこと。MCSの分岐：取り込む分岐と除外側の状態（対応済み原子から境界原子への辺を外し、境界原子そのものは他の隣接原子から到達できないときだけ除外）を合わせると、探索ノードの有効な拡張をすべて含むこと。目的関数・比較方法・オプションによらないため、分岐で最適解を失わない。厳密参照は結合優先の目的関数についても証明済み。単結合・二重結合・任意結合・指定なしの結合を含むSMARTSの一致：全列挙の参照判定が「すべての条件を満たす原子対応が少なくとも一つある」ときに限り「一致あり」を返すこと。環に属する原子（`[R]`）：経路探索が「その原子を通る単純閉路がある」ときに限り真を返すこと。正準SMILES：2つの分子の正準SMILESを読み戻したグラフが同じで、証明書の検査を通るなら、2つの分子は同型であること（原子・電荷・水素数・同位体・結合・四面体立体。E/Zはまだ対象外）。サイクル基底：証明書の検査（全域森、環の数がサイクル階数に等しいこと、GF(2)上の逆行列の検算）を通った環の集合は、単純閉路からなり、独立で、サイクル空間を張ること。総サイズ最小性は証明していません。[formal/graph](formal/graph/README.md)<br>フィンガープリント類似検索（参照モデル）：ビット数の範囲、最小共通ビット数、128ビットのパリティ圧縮による候補除外が、丸め後のTanimoto値が閾値に届く候補を除外しないこと。除外付きの上位k件検索（候補をたどる順序によらず、有界ヒープ使用時、閾値1.0専用経路も含む）が全件計算の順位と完全に一致すること。IEEE 754の割り算が単調であることを前提とし、分母4,096以下のすべての分数で検査済み。[formal/fp](formal/fp/README.md)<br>3D幾何（参照モデル、厳密な有理数）：重ね合わせの入力をどちらも剛体運動で動かしても最適RMSDは変わらず、重心の差が最良の平行移動であること。距離幾何の上下限の三角スムージング（RDKitのループ、許容幅の緩和を含む）は入力の上下限を満たす幾何を除外せず、矛盾を報告するのはそのような幾何が存在しないときだけであること。MMFF94の結合伸縮・ファンデルワールス・静電項で、勾配コードの`dE/dr`の閉じた式がエネルギー式の導関数であること。回転＋平行移動ではR/Sを決める符号付き体積が保たれ、鏡像では符号が反転し、E/Zを決める二面角の余弦はどちらでも保たれること。角度項・ねじれ項は対象外で、Rustの丸め誤差の上界は示していない。[formal/geom](formal/geom/README.md) |
| **証明済み検査器で判定** | Rustの出力を、証明済みの検査器で生成入力と実分子について判定。 | Rustの`kekulize`を約220万のランダムグラフと約3.3万分子で判定し、不正な割り当て・誤った拒否はゼロ。この過程でSMILESパーサーの不具合（自分自身への環閉環`C11`）を発見し修正済み。Rust側のKekulé化が変わるたびにCIで再実行します。同じコーパス（32,412分子、芳香族結合417,914本）と16,848個のランダムな縮環系で芳香族化→Kekulé化の往復を判定し、失敗ゼロ。最初の検査では見えない、二重結合が必要な原子の判定規則の誤り2種類は検出される。<br>Rustのグラフ編集：約95万の編集ステップを参照モデルと項目ごとに比較し、不一致ゼロ。RustのMCS：返したクエリが両入力に埋め込めること、Leanが検証した共通部分グラフ以上の大きさであること、入力の交換や番号付け直しで大きさが変わらないことを判定。これで実際の不具合（網羅探索のMCSが小さすぎ、入力順に依存する）を発見し、#1371で修正（v1.2.9に収録）。6原子以下の入力では、Rustの網羅探索MCSが両方の入力順で、原子優先・結合優先のどちらの目的関数でもLeanの最適値と一致（3シードで67,016件）。#1371の不具合を含む、分岐と上限に関する3つの誤実装はそれぞれ検出される。<br>SMARTSの事前選別：原子のみの4,106クエリで、Rustの2つの照合APIとLeanの一致判定が同じ。Rustが作る結合・3原子経路のビットは、生成した300,054組とChEMBLの7,000組のクエリ・対象でLeanの参照値と一致し、不一致ゼロ。対象側だけ経路を一方向にしか読まない誤実装は固定例で検出される。原子ラベルのビットは、生成した40,044組とChEMBLの7,000組でLeanの参照値と一致し、クエリ原子の述語が受理する438,600組の原子対すべてでラベルが成り立つ。水素数を次数の欄に入れる、明示的なH隣接原子を数えない、一部しか固定していない欄のキーを要求する、の3つの誤実装はそれぞれ検出される。<br>結合を含むSMARTSの一致：4原子以下のクエリと6原子以下の対象の300,051件で、通常の照合・芳香族性を認識した照合・`PreparedQuery`がいずれもLeanの参照判定と一致し、偽陽性・偽陰性ともにゼロ。<br>環に属する原子：300,042グラフとChEMBLの3,256分子（約170万原子）のすべての原子で、`[R]`・`[!R]`がLeanの参照判定と一致。2つの環をつなぐ鎖まで環とみなす誤実装（2-core）は検出される。<br>正準SMILES：E/Z立体を持たない26,138分子を、原子の順序を変えてそれぞれ4通り書き出し（104,752文字列、四面体中心35,872個）、すべての文字列が読み戻すと四面体立体も含めて入力と同型と認定され、並べ替えても同じ文字列になった。書き出しに入れた4種類の誤り（同順位を入力順で決める、`+1`の電荷を書き落とす、立体の向きを補正しない・反転する）はそれぞれ検出される。<br>SSSR：生成した6,032グラフとChEMBLの5,105分子（68,878環）で、`find_sssr`とHorton参照実装の環の集合がすべてサイクル基底と認定された。従属な環・環の不足・環の原子順の乱れを入れた誤実装はそれぞれ検出される。<br>フィンガープリント検索：2種類のRust索引が、384万組の検索語・候補の組（約13.4万回の検索、閾値は実際のスコアちょうどとその前後の倍精度値）と、圧縮ブロックをまたぐ8ビットの全数ケースで、Leanの全件計算と一致。候補除外や順位付けを意図的に誤らせた5種類の実装はすべて検出される。<br>3D幾何：RustのKabsch重ね合わせを4,000個のランダム点群と1,378組のChEMBL配座（入力を厳密な有理数回転で移動）で、距離幾何のスムージングを6,000個の二進有理数行列（Leanの再計算と完全一致、すべての証拠幾何を保持）で、MMFF94のエネルギーと勾配を1,038分子（131万のペア項、厳密和との差1e-9以内）で、R/SとE/Zを厳密な回転・鏡像後の1,378分子（1,439中心、335二重結合）で検査し、不一致0件。意図的に埋め込んだ14種類のバグはすべて検出される。 |
| **差分検証** | 固定コーパス上で独立実装と出力を比較。バージョンとSHA-256を記録。 | 公開版1.3.14 wheelとRDKit 2026.9.3：記述子・フィンガープリント8演算で1,000行すべて一致。ChEMBL/NCIの6,000行でSMARTS・分子クエリ・`useChirality`・`SubstructLibrary`・`TautomerQuery`の全比較が一致。[v1.3.14の記録](benchmarks/2026-12-26-wheel-1314/README.md) `main`では、キラリティを考慮した部分構造検索がRDKitとの310,149件の順序付き比較で不一致ゼロ。<br>事前登録した未使用データでRDKit 2026.09.3と比較：新しいPDB成分1,201件で立体化学の差異ゼロ、FMCSオプション付きMCSは2,412件で不一致ゼロ、2D・反応の描画はRDKitとIndigoより衝突・交差が少ない。[最新の結果](benchmarks/README.md#latest-results-against-rdkit) |

証明済みの定理の一覧、各検査の範囲、対象外の事項は[形式検証のページ](https://kent-tokyo.github.io/chematic/reference/formal-verification/)（英語）にまとめています。

文書化された範囲の外では、APIは近似せずに**安全側で停止**し、型付きエラーまたは診断を返します
（例：`rdkit_compat`のオプション、`canonical_smiles_stable_key()`、CDXMLの解析レポート）。

**保証していないこと。** Rust実装そのものは形式証明していません。証明の対象は仕様とLean上の参照探索で、
Rustは検証した入力についてそれと照合しています。どの原子が二重結合を持つべきかを決める化学規則はRDKitに
合わせたもので、独立した仕様はありません。MCSの最大性を独立した厳密探索と照合しているのは6原子以下の入力だけで、それより大きい入力は検証済みの部分グラフとの比較で
試験しています。編集の化学（原子価、暗黙水素）はグラフモデルの対象外です。正準化、3D生成、力場、pKa/ADMETは
試験済みですが、証明済みではありません。RDKitとの一致は互換性の証拠であり、正しさの証明ではありません。数学的な正解がある箇所では
仕様を優先します。
詳細とリリースごとの記録は[検証](docs/reference/validation.md)を参照してください。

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

1.3.17 より後のリリースには `chematic-additive-nmrexp-4` モデルが含まれ、以下の数値はこのモデルのものです。1.3.16 と 1.3.17 の `nmrexp-3` はわずかに精度が低く、1.3.15 のモデルの平均誤差は13Cで4.0 ppm、1Hで0.30 ppmです。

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
（ETKDGv4 all-in-one、旧来の`generate_3d`、DREIDING、分子動力学）は実験的です。

トラジェクトリ、体積表面、pKa/ADMET、IUPAC名の生成、Markush/polymer、CDXML編集、RDKit型APIは、
実験的または文書化された一部の範囲に対応します。

既定の動作はRDKit（現在は2026.09）に合わせます。chematic独自の手法は追加のオプトインとして提供し、
実装前に必要性と保守コストを検討します。[ロードマップ](ROADMAP.md#direction)を参照してください。

`canonical_smiles()`は汎用の同一性キーではありません。必要な場合は、文書化された範囲で
安全側に停止する`canonical_smiles_stable_key()`を使用してください。

## Chemilva：SDS・GHS・法規制

[Chemilva](https://github.com/kent-tokyo/chemilva)（ケミルヴァ）は、SDS、GHS、化学物質の法規制、混合物の情報をオフラインで点検します。専用のリポジトリで開発しています。

```bash
cargo add chemilva
pip install chemilva
```

`chematic-regulatory`、`-ghs`、`-sds` と、対応する Python モジュール・CLI コマンドは、非推奨の互換用として残っています（[移行ガイド](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md)）。法令適合を保証するものではありません。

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
