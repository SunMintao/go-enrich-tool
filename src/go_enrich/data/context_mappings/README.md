# GO 上下文映射表（context_mappings）—— 阶段 A1

- 生成时间：2026-11-10 18:32:17
- OBO 文件：`E:\MyFiles\cc\go_enrich_tool\go-enrich-tool-0.3.0\src\go_enrich\data\go-basic.obo`
- OBO 版本：format-version=1.2，data-version=releases/2026-05-19
- OBO 术语总数：38263
- 生成脚本：`scripts/build_context_mappings.py`
- 本次生成的 context_tag 数：39

## 可复现性说明

TSV 文件保证逐字节一致（可用于 CI 校验）；README 中的生成时间戳每次运行更新，属预期差异。

TSV 无表头，列顺序固定：`go_id`、`prior`、`evidence`、`seed_root`、`context_tag`；编码 utf-8，LF 行尾；先按 prior 降序、再按 go_id 升序排序。

## 构建逻辑与 prior 阶梯

| 层 | evidence | prior | 说明 |
|---|---|---|---|
| 1 | hierarchy | 1.00 | 种子术语本身 |
| 1 | hierarchy | 0.90 | 种子直接后代（层级距离 = 1） |
| 1 | hierarchy | 0.80 | 种子更深层后代（层级距离 >= 2） |
| 2 | obo_synonym | 0.70 | synonym 字段命中（EXACT/RELATED/BROAD/NARROW 全类型） |
| 2 | keyword_match | 0.70 | name 字段命中 |
| 3 | inferred | - | 未实现，`--infer` 为占位参数 |

第二层对 name 与 synonym（lower 后）做匹配，两者同时命中时 obo_synonym 优先；已被第一层纳入的术语不重复添加，保留第一层的更高 prior。

## 关键词匹配说明

除 ros 外，第二层均为宽松子串匹配；ros 因误伤风险高（cross、gross、necrosis 等），改用词边界匹配（\bros\b）。

abiotic_stress、biotic_stress、nutrition、hormone、chemical 五个泛标签只做层级扩展（关键词为空）；gas 由子标签并集构成，无关键词层。

## seed_root 追溯说明

- hierarchy 条目的 seed_root 是真实祖先（BFS 扩展所自的种子）。
- 第二层（obo_synonym / keyword_match）条目的 seed_root 是追溯锚点（该 context 的第一个种子），**不代表真实祖先关系**；审计时以 evidence 列区分。
- gas 无独立种子：seed_root 保留贡献子标签（ethylene_gas / ozone / NO / H2S）的原始种子，追溯锚点落到具体气体子类型。

## 允许重叠

ethylene 同时出现在 hormone 与 ethylene_gas 两个上下文下是预期行为；--validate 时列为 "allowed overlap"，不算警告。

## 七类上下文的种子表

| context_tag | 类别 | 种子 GO ID | 种子名称（生成时读自 OBO） |
|---|---|---|---|
| cold | 非生物逆境 | GO:0009409 | response to cold |
| heat | 非生物逆境 | GO:0009408 | response to heat |
| drought | 非生物逆境 | GO:0009414 | response to water deprivation |
| salt | 非生物逆境 | GO:0009651 | response to salt stress |
| osmotic | 非生物逆境 | GO:0006970 | response to osmotic stress |
| oxidative | 非生物逆境 | GO:0006979 | response to oxidative stress |
| abiotic_stress | 非生物逆境 | GO:0009628 | response to abiotic stimulus |
|  |  | GO:0006950 | response to stress |
| defense | 生物逆境 | GO:0006952 | defense response |
| fungus | 生物逆境 | GO:0009620 | response to fungus |
| bacterium | 生物逆境 | GO:0009617 | response to bacterium |
| biotic_stress | 生物逆境 | GO:0006952 | defense response |
|  |  | GO:0098542 | defense response to other organism |
| nitrogen | 营养 | GO:0006995 | cellular response to nitrogen starvation |
| phosphate | 营养 | GO:0016036 | cellular response to phosphate starvation |
| iron | 营养 | GO:0010106 | cellular response to iron ion starvation |
| potassium | 营养 | GO:0051365 | cellular response to potassium ion starvation |
| magnesium | 营养 | GO:0010350 | cellular response to magnesium starvation |
| sulfur | 营养 | GO:0010438 | cellular response to sulfur starvation |
| nutrition | 营养 | GO:0031667 | response to nutrient levels |
|  |  | GO:0009267 | cellular response to starvation |
| auxin | 激素 | GO:0009733 | response to auxin |
|  |  | GO:0009734 | auxin-activated signaling pathway |
| cytokinin | 激素 | GO:0009735 | response to cytokinin |
|  |  | GO:0009736 | cytokinin-activated signaling pathway |
| ABA | 激素 | GO:0009737 | response to abscisic acid |
|  |  | GO:0009738 | abscisic acid-activated signaling pathway |
| GA | 激素 | GO:0009739 | response to gibberellin |
|  |  | GO:0009740 | gibberellic acid mediated signaling pathway |
| BR | 激素 | GO:0009741 | response to brassinosteroid |
|  |  | GO:0009742 | brassinosteroid mediated signaling pathway |
| SA | 激素 | GO:0009751 | response to salicylic acid |
|  |  | GO:0009863 | salicylic acid mediated signaling pathway |
| JA | 激素 | GO:0009753 | response to jasmonic acid |
|  |  | GO:0009867 | jasmonic acid mediated signaling pathway |
| ethylene | 激素 | GO:0009723 | response to ethylene |
|  |  | GO:0009873 | ethylene-activated signaling pathway |
| hormone | 激素 | GO:0009725 | response to hormone |
|  |  | GO:0009755 | hormone-mediated signaling pathway |
| photomorphogenesis | 光处理 | GO:0009640 | photomorphogenesis |
| blue_light | 光处理 | GO:0009637 | response to blue light |
|  |  | GO:0009785 | blue light signaling pathway |
| red_light | 光处理 | GO:0009639 | response to red or far red light |
|  |  | GO:0010114 | response to red light |
| light | 光处理 | GO:0009416 | response to light stimulus |
| xenobiotic | 化学物质 | GO:1990961 | xenobiotic detoxification by transmembrane export across the plasma membrane |
|  |  | GO:0042178 | xenobiotic catabolic process |
| toxic | 化学物质 | GO:0009636 | response to toxic substance |
| chemical | 化学物质 | GO:0042221 | response to chemical |
| ethylene_gas | 气体处理 | GO:0009723 | response to ethylene |
| ozone | 气体处理 | GO:0010193 | response to ozone |
| NO | 气体处理 | GO:0006809 | nitric oxide biosynthetic process |
| H2S | 气体处理 | GO:0070814 | hydrogen sulfide biosynthetic process |
| gas | 气体处理 | （无独立种子） | 由 ethylene_gas、ozone、NO、H2S 四个子标签的条目并集构成 |

注：biotic_stress 的种子 GO:0098542（defense response to other organism）即规格 A1.3 所写 GO:0009814 的现行主 ID——GO:0009814 在当前 GO 版本已废弃，在本 OBO 中作为 GO:0098542 的 alt_id 并入，术语语义不变。

## 各 context_tag 术语数量统计

| 类别 | context_tag | 种子数 | hierarchy | obo_synonym | keyword_match | 总计 |
|---|---|---|---|---|---|---|
| 非生物逆境 | cold | 1 | 6 | 1 | 5 | 12 |
| 非生物逆境 | heat | 1 | 8 | 37 | 26 | 71 |
| 非生物逆境 | drought | 1 | 8 | 6 | 3 | 17 |
| 非生物逆境 | salt | 1 | 9 | 16 | 2 | 27 |
| 非生物逆境 | osmotic | 1 | 30 | 13 | 4 | 47 |
| 非生物逆境 | oxidative | 1 | 41 | 84 | 19 | 144 |
| 非生物逆境 | abiotic_stress | 2 | 773 | 0 | 0 | 773 |
| 生物逆境 | defense | 1 | 173 | 216 | 82 | 471 |
| 生物逆境 | fungus | 1 | 17 | 242 | 97 | 356 |
| 生物逆境 | bacterium | 1 | 53 | 228 | 85 | 366 |
| 生物逆境 | biotic_stress | 2 | 173 | 0 | 0 | 173 |
| 营养 | nitrogen | 1 | 3 | 71 | 50 | 124 |
| 营养 | phosphate | 1 | 1 | 1057 | 243 | 1301 |
| 营养 | iron | 1 | 1 | 145 | 40 | 186 |
| 营养 | potassium | 1 | 1 | 68 | 31 | 100 |
| 营养 | magnesium | 1 | 1 | 10 | 9 | 20 |
| 营养 | sulfur | 1 | 1 | 191 | 79 | 271 |
| 营养 | nutrition | 2 | 135 | 0 | 0 | 135 |
| 激素 | auxin | 2 | 7 | 27 | 10 | 44 |
| 激素 | cytokinin | 2 | 4 | 12 | 6 | 22 |
| 激素 | ABA | 2 | 6 | 14 | 6 | 26 |
| 激素 | GA | 2 | 7 | 9 | 8 | 24 |
| 激素 | BR | 2 | 4 | 7 | 5 | 16 |
| 激素 | SA | 2 | 5 | 19 | 2 | 26 |
| 激素 | JA | 2 | 7 | 10 | 3 | 20 |
| 激素 | ethylene | 2 | 6 | 59 | 11 | 76 |
| 激素 | hormone | 2 | 154 | 0 | 0 | 154 |
| 光处理 | photomorphogenesis | 1 | 2 | 1 | 2 | 5 |
| 光处理 | blue_light | 2 | 7 | 0 | 2 | 9 |
| 光处理 | red_light | 2 | 17 | 5 | 4 | 26 |
| 光处理 | light | 1 | 96 | 5 | 6 | 107 |
| 化学物质 | xenobiotic | 2 | 59 | 27 | 29 | 115 |
| 化学物质 | toxic | 1 | 64 | 101 | 21 | 186 |
| 化学物质 | chemical | 1 | 1412 | 0 | 0 | 1412 |
| 气体处理 | ethylene_gas | 1 | 6 | 59 | 11 | 76 |
| 气体处理 | ozone | 1 | 2 | 0 | 0 | 2 |
| 气体处理 | NO | 1 | 1 | 17 | 19 | 37 |
| 气体处理 | H2S | 1 | 1 | 7 | 2 | 10 |
| 气体处理 | gas | 4 | 10 | 83 | 32 | 125 |
| **合计** | | | 3311 | 2847 | 954 | 7112 |
