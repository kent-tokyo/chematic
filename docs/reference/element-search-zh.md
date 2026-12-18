# 按条件搜索元素

[English](element-search.md) · [日本語](element-search-ja.md)

可以组合元素的族和物性范围进行搜索。例如，查找熔点在 170 K 至 300 K 之间的第 17 族元素：

```python
from chematic import elements

matches = elements.search(group=17, ranges={"melting_point_k": (170, 300)})
print([(e.atomic_number, e.symbol) for e in matches])
# [(17, 'Cl'), (35, 'Br')]
```

结果必须满足所有条件，并按原子序数排列。范围包含两端。`(170, None)` 表示没有上限，`(None, 300)` 表示没有下限；`(None, None)` 则只要求该物性有值。缺失值不会匹配范围条件。

命令行中可以执行相同的搜索：

```sh
chematic element-search --group 17 --range melting_point_k:170:300
# {"results":[{"atomic_number":17,"symbol":"Cl"},{"atomic_number":35,"symbol":"Br"}]}
```

向 MCP 的 `search_elements` 工具传入以下参数：

```json
{"group":17,"ranges":{"melting_point_k":{"min":170,"max":300}}}
```

对于启用了 `elements` 功能的 WebAssembly 构建，将相同 JSON 作为字符串传给 `search_elements_json`；返回值也是 JSON 字符串。详情请参阅[英文参考](element-search.md)和 [WASM 说明](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-wasm/README.md#element-properties)。

支持的数值字段包括 `electronegativity`（鲍林标度）、`atomic_radius_pm`（范德华半径，pm）、`ionization_energy_ev`、`electron_affinity_ev`、`melting_point_k`、`boiling_point_k` 和 `density_g_cm3`。数据来自 PubChem 快照，可能包含预测值或缺失值。单位、测量条件和来源限制请参阅[元素数据说明](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-elements/README.md)。
