# 元素の条件検索

[English](element-search.md) · [中文](element-search-zh.md)

元素の族や物性の範囲を組み合わせて検索できます。たとえば、17族のうち、融点が170 K以上300 K以下の元素を探します。

```python
from chematic import elements

matches = elements.search(group=17, ranges={"melting_point_k": (170, 300)})
print([(e.atomic_number, e.symbol) for e in matches])
# [(17, 'Cl'), (35, 'Br')]
```

検索条件はすべて満たす必要があり、結果は原子番号順です。範囲の端は含まれます。上限を設けない場合は `(170, None)`、下限を設けない場合は `(None, 300)` とします。`(None, None)` は、その物性値が存在する元素に限定します。欠損値は、範囲検索に一致しません。

コマンドラインでも同じ検索ができます。

```sh
chematic element-search --group 17 --range melting_point_k:170:300
# {"results":[{"atomic_number":17,"symbol":"Cl"},{"atomic_number":35,"symbol":"Br"}]}
```

MCPの `search_elements` ツールには次の引数を渡します。

```json
{"group":17,"ranges":{"melting_point_k":{"min":170,"max":300}}}
```

WebAssemblyでは `elements` 機能を有効にしたビルドで、同じJSONを文字列として `search_elements_json` に渡します。戻り値もJSON文字列です。詳細は[英語リファレンス](element-search.md)と[WASMの説明](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-wasm/README.md#element-properties)を参照してください。

検索できる数値項目は `electronegativity`（ポーリング尺度）、`atomic_radius_pm`（ファンデルワールス半径、pm）、`ionization_energy_ev`、`electron_affinity_ev`、`melting_point_k`、`boiling_point_k`、`density_g_cm3` です。値はPubChemのスナップショットに基づき、予測値や欠損を含みます。単位、測定条件、出典の制約は[元素データの説明](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-elements/README.md)を確認してください。
