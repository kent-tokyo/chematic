---
description: "chematic と RDKit の違い：測定した速度と一致、Lean 4 で証明した範囲、RDKit を選ぶべき場面をまとめています。"
---

# chematic と RDKit の違い

[English](rdkit-comparison.md)

**chematic は Pure Rust 製のケモインフォマティクスエンジンで、Python、Rust、Node.js、ブラウザから使えます。主要アルゴリズムは、数学的なモデルを Lean 4 で証明しています。RDKit は C++ 製の成熟したツールキットで、化学機能と Python の周辺ツールがはるかに豊富です。** chematic は RDKit の移植ではなく、別のエンジンです。既定の結果は RDKit 2026.09 に合わせています。仕様から正解が一つに決まり、RDKit と異なる場合だけは例外です。

| | chematic | RDKit |
|---|---|---|
| コア | Pure Rust | C++ |
| 使える環境 | Python、Rust、Node.js、ブラウザ（WebAssembly） | Python、C++、Java、PostgreSQL、JavaScript（[RDKit.js](https://github.com/rdkit/rdkit-js)） |
| 形式証明 | 主要アルゴリズムの参照モデルを Lean 4 で証明。Rust のコードはモデルと照合してテストしたもので、証明はしていない | ここでは比較していない |
| 速度：100万分子と100種類の SMARTS | 17.20 秒（1.3.14） | 515.98 秒（2026.9.3） |
| 化学機能と周辺ツール | 範囲が狭い。RDKit 形式の呼び出しは文書化した一部のみ | 広く成熟している |
| ライセンス | MIT または Apache-2.0 | BSD-3-Clause |

## 速度と測定条件

ChEMBL 36 の SMILES 100万件を、公開版の Python wheel で測りました。GitHub の Linux 機（AMD EPYC）1台、シングルスレッド、3回の中央値で、測定日は 2026-12-26 です。

| 処理（SMILES の解析を含む） | chematic 1.3.14 | RDKit 2026.9.3 | 所要時間の比（RDKit / chematic） |
|---|---:|---:|---:|
| SMARTS 100種類 | 17.20 秒 | 515.98 秒 | 30.0倍 |
| Morgan 指紋（半径2、2,048ビット） | 10.26 秒 | 102.21 秒 | 10.0倍 |
| TPSA | 6.14 秒 | 78.98 秒 | 12.9倍 |

SMARTS は、chematic が `SmartsSet` で分子ごとに1回呼び出し、RDKit はパターンごとに1回呼び出しました。1億件の判定はすべて一致しました。この比はこれらの処理についてのもので、すべての処理には当てはまりません。[測定方法と他の比較（英語）](speed-comparison.md)

## 証明している範囲

Lean 4 の定理は、Kekulé 割り当て、グラフ編集、SMARTS の事前選別、最大共通部分構造の枝刈り、環、正準 SMILES、類似検索、SDF のレコード分割、3D 幾何の一部の参照モデルが対象です。Rust のコードそのものは証明していません。[定理と対象外の一覧（英語）](formal-verification.md)

## 使い分け

**chematic が向く場面**：サーバーに送らずブラウザで処理したい、Rust のサービスに組み込みたい、Python と JavaScript で同じ結果がほしい、多数の SMARTS パターンを速く照合したい、結果の正しさの根拠を知りたい。

**RDKit が向く場面**：化学機能の広さが必要、Python や機械学習の周辺ツールと組み合わせたい、PostgreSQL カートリッジや Java ラッパーを使う、chematic の文書化した範囲にない API が必要。論文の再現でも RDKit が基準になります。

## 3D構造

配座生成、分子の重ね合わせ、MMFF94/UFFによる構造最適化は、chematicだけでも行えます。

| 処理 | chematic（Python） | RDKit 2026.09.3 との一致 |
|---|---|---|
| 配座生成（ETKDGv3） | `mol.rdkit_embed_multiple_confs(n)` | 開発に使っていない PDB リガンド299件で座標が一致（Linux と Windows） |
| MMFF94 による最適化 | `mol.rdkit_mmff_optimize(coords)` | 同じ試験で297件すべて一致 |
| UFF による最適化 | `mol.rdkit_uff_optimize(coords)` | 297分子で一致 |
| RMSD による重ね合わせ | `mol.rdkit_align(...)`、`mol.rdkit_best_rms(...)` | 300分子で一致 |
| 形状による重ね合わせ | `chematic.rdkit_shape_align(...)` | 開発に使っていない1,297組で一致 |

Open3DAlign に当たる `chematic.o3a_align` は独自の方法で、結果は RDKit の `GetO3A` と異なります。完全な ETKDGv4 には対応していません。[コード例と測定記録（英語）](3d-rdkit.md)

## RDKit との一致

固定したデータで RDKit 2026.09.3 と比べた結果です。条件と失敗例は[英語版](rdkit-comparison.md)の各記録にあります。RDKit との一致が示すのは互換性で、正しさではありません。

[RDKit からの移行（英語）](rdkit-migration.md) · [選定ガイド（英語）](choosing-chematic.md)
