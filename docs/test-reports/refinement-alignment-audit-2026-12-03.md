# 公开因式分解精化对齐审计

**最终迁移范围见[当前结论](#当前结论)。** 以下保留迁移前的审计基线及中间结果：SQF 和 DDF 已有抽象结果等式，但当时还未直接执行完整 Pass 8 DDF；EDF 当时只给出正确性规约，且旧 `edf` 与真实算法不等价。审计分别看 L1 执行、底层绑定、L2 目标和桥接定理，不把 sparse/dense 表示不同本身判为缺口。

## Pass 8 与 Strict 的手动对照

以下对照仓库已检入的 [Pass 8 Corpus](../../proof/lean/CLPoly/Generated/Corpus.lean)
与迁移前的 strict 执行定义。判定“骨架对齐”只表示正常执行下的分支和状态更新
对得上，不假定两边实际底层调用已经证明等价。

| 路径 | 手动判定与证据 |
| --- | --- |
| DDF | **主循环骨架对齐。** [Pass 8](../../proof/lean/CLPoly/Generated/Corpus.lean#L397) 与 [Strict](../../proof/lean/CLPoly/Generated/StrictDDF.lean#L123) 都从 `d=1, h=x` 开始，用同一停止和分裂条件；未分裂只更新 `h,d`，分裂则首一化、求商并规范化、重取模、追加结果，末尾收集剩余因子。Strict 在取模成功后才把因子写入递归状态，正常完成时得到同一更新；失败语义不由此覆盖。实际幂模、GCD、精确商和余式的绑定不是照搬，仍需相同契约下的表示／结果对应。 |
| EDF | **正常执行骨架对齐。** [Pass 8](../../proof/lean/CLPoly/Generated/Corpus.lean#L452) 与 [Strict](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L128) 都含特征 2 trace、奇特征半幂、空候选或非真分裂时重试、两支顺序递归并传递 RNG。Strict 的[有限重试轨迹](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L209)替代直接执行无限重试结构；须关联候选执行、RNG、实际绑定及轨迹存在性，不能由骨架相同推出终止。 |
| 有限域顶层 | **分解流程骨架对齐，但不是无条件执行等价。** [Pass 8](../../proof/lean/CLPoly/Generated/Corpus.lean#L856) 固定 `Rng.mk 42` 并按次数排序；[Strict](../../proof/lean/CLPoly/Generated/StrictFactorZp.lean#L76) 接收初始状态与排序操作，[公开排序前提](../../proof/lean/CLPoly/Refinement/FactorZp.lean#L437)只保证置换，不能推出顺序一致。 |
| SQF、Hensel 提升入口 | **主阶段顺序相符，未核完全部边界。** SQF 的导数零／非零分支、提根及 Yun 循环均在两边出现，Pass 8 的降阶检查失败返回空列表，Strict 在调用处使用下降证据；需要证明该失败分支不可达。Hensel 两边都有精度目标、首因子调整、建树、提升、抽取及规范化；[Strict 入口](../../proof/lean/CLPoly/Generated/StrictHensel.lean#L795)额外显式判错，不能仅按阶段名字通过内部循环及失败语义。 |
| ZZ 顶层重组 | **已确认控制流不同，不是单纯改成终止递归。** [Corpus 的 `__lll_factorize`](../../proof/lean/CLPoly/Generated/Corpus.lean#L1733)先做启发式精度重组，再按因子数量及精度条件最多做一次全精度后备；[Strict 重试](../../proof/lean/CLPoly/Generated/StrictVanHoeijRetry.lean#L76)按证书是否完成反复提高精度，跟随[当前 C++ 控制器](../../clpoly/polynomial_factorize_univar.hh#L1639)。不能以该检入 Corpus 为同控制流的一端来证明通用的循环对应；应先确定与当前源码同版的 Pass 8 执行。 |

结论：DDF、EDF 是适合做 Pass 8→Strict 局部对应检查的入口；已检入的 Corpus
和 Strict 并非全体只有终止形式不同。上表是定向手读，不是全库调用闭包审核，
也没有建立 Lean 形式化桥。

## 统一的终止性模板

目标是从**同一版 MIR、同一循环体、同一调用绑定**生成普通执行版本和带
终止证明的版本。模板只描述递归状态、度量与下降义务；证明独立提供。
例如模板可以登记 `loop ID + 递归切边 + 状态投影 + measure + 每条边的证明名`。
对互递归按调用图的强连通分量登记共同的良基关系，而不只检查单个函数的
自调用。优先复用 [Pass 8 已有的度量识别](../../proof/cpp2lean_v2/passes/pass8_codegen.py#L1123)，
但不把匹配到度量表达式当成已证明下降。

| 递归或循环族 | 度量模板 | 另证的事实或限制 |
| --- | --- | --- |
| 数组遍历、有限区间、合并、随机多项式的定长采样 | 剩余长度，或多个游标剩余长度之和 | 游标前进、容器界，有限字不回绕。有限域顶层的三层遍历均属此类。 |
| 幂模、域上除法和 Euclid/HGCD | 剩余指数、次数／长度、阶段与子问题大小的字典序 | 指数折半或实际余式严格降阶；互相调用时检查每条递归边。 |
| SQF、DDF、EDF 的分裂递归 | 次数，或与进度组合的度量 | 证明实际提根、精确商或分裂结果满足下降条件；不得靠新增返回空结果的分支。 |
| EDF 候选重试 | 有限可达轨迹的剩余部分，或独立的可终止性证据 | 失败时多项式次数不变。轨迹必须由实际 RNG 与候选执行约束；提供度量模板不证明轨迹存在。 |
| 选素数 | 剩余有效尝试数与素数枚举剩余秩的字典序 | 被拒候选也必须使枚举前进，不能只用接受次数。现有 [Strict 选素数](../../proof/lean/CLPoly/Generated/StrictSelectPrime.lean#L145)采用这一组合。 |
| Hensel 建树、抽取和递归提升 | 子区间长度、树结构、到提升目标的剩余量 | 子区间变小、每次提升提高模数；长除及 EEA 子循环单独证明。 |
| van Hoeij 重试 | 可表示精度到上界的距离 | 下一次精度严格增加；有限字上界只保证执行最终停止或失败，不保证取得证书。使用当前证书控制器，不把旧 Corpus 的后备分支当作同一个循环。 |

验收应把**同一程序的终止性证据**与**程序变更**分开：生成前后核对正常分支、
失败分支、状态更新和 callee 不变，允许只增加擦除的证明或等价控制流表示；
不得通过新增运行时退路、替换底层实现或静默缩小输入域来让下降证明成立；
原有前提可显式传入，新增前提须单独登记并核对调用方是否建立。
无法给出下降证据的循环单列为未关闭义务，不宣称已生成无条件终止版本。
此表覆盖已审的因式分解链所涉及的主要递归族，不是 Corpus 全部循环的清单，
也不是已实现的通用生成器。

## 按四项检查精化

这里假定翻译所交付的执行模型正确，并允许它使用既定的底层抽象。以下检查不判断 C++ 的 VHC 等实现是否满足这些抽象。**不把普通 Pass 8 Corpus 自动当作 strict 精化的交付基准，也不把实际绑定自动当作已经获准的交付绑定。**

1. **L1 端点**：核对公开定理中真正求值的定义，展开 wrapper；区分直接执行 strict 生成定义与仅引用同名文件。表中“是”以相应 strict 生成定义为交付基准；它不证明整个操作闭包已经交付。
2. **底层绑定**：把真正决定执行的字段与翻译侧既定绑定比对。字段若由精化代码填写，而未找到独立的交付基准，记“待核”，不推断未经授权。若交付契约明确允许任选满足契约的实现，且有契约满足证明，则不是换绑。相对普通 Corpus 的 DDF 差异单独记录。
3. **L2 目标**：按既定目标区分算法定义、阶段关系和结果规约；不能拿同名或更弱结论替代目标。
4. **桥接关系**：核对定理建立的是输出等式、阶段轨迹、成功运行的正确性，还是带前提的成功保证。判断只覆盖定理陈述中的输入域和关系。

| 入口 | ① 使用的 L1 | ② 实际绑定核对 | ③ L2 目标 | ④ 已建立的桥 |
| --- | --- | --- | --- | --- |
| `__squarefree_Zp` | 是：strict SQF | `strictSQFRawOps`；交付绑定待核 | 已有 `sqfZp` | 条件成功，解码因子等于 `sqfZp` |
| `__ddf_Zp` | 是：strict DDF；不是普通 Corpus DDF | [`strictDDFRawOps`](../../proof/lean/CLPoly/Refinement/DDF.lean#L1942) 使用 dense；与 Corpus 的 sparse 绑定不同，strict 既定绑定待核 | 已有 `ddf` | 条件成功，解码结果等于 `ddf` |
| `__edf_Zp` | 是：strict EDF | `strictEDFRawOps`、随机引擎及终止参数；交付绑定待核 | 实际目标 `EDFCorrect`，不是 [`edf`](../../proof/lean/CLPoly/Algorithm/EDF.lean#L50) | 条件成功，追加因子满足规约；若目标是 `edf` 的算法关系，则未建立 |
| `__factor_Zp` | 是：strict 有限域入口 | SQF/DDF/EDF 调用及排序 provider；沿用子入口的待核项 | `FactorZpCorrect` | 条件成功与因子正确；SQF/DDF 阶段使用算法等式，EDF 使用结果规约 |
| `__select_prime` | 是：strict 选素数入口 | 具体候选 wrapper 使用 DDF/EDF；绑定待核 | `SelectionCorrect` 和 `SelectionPhysical` | 成功运行推出选素数规约及表示条件 |
| Zp 扩展 `polynomial_GCD` | 是：strict EEA | 手写五参 VHC 模型；独立交付绑定待核 | 首一 gcd 与 Bézout 规约 | 条件成功，建立 gcd 等式、Bézout 和整除性 |
| `__hensel_step` | 是：strict Hensel step | 实际加减乘、长除及终止参数；绑定待核 | 二次提升关系 | 条件成功，建立 `HenselStepCorrect` |
| `__hensel_lift_recursive` | 是：strict 递归提升 | 沿用 step 绑定 | 递归提升关系 | 条件成功，具体节点更新满足提升关系 |
| `__hensel_extract_factors` | 是：strict 抽取 | 此入口没有外部 RawOps 参数 | 抽取关系 | 条件成功，给出实际追加叶子的证书 |
| `__hensel_tree_build` | 是：strict 建树 | 乘法及 EEA；绑定待核 | 拓扑与初始节点关系 | 条件成功，给出拓扑、语义及表示证书 |
| `__hensel_lift_upoly` | 是：strict 提升入口 | 沿用建树和单步绑定 | 提升入口阶段关系 | 条件成功，给出提升阶段证书 |
| `__factor_squarefree_primitive_ZZ` | 是：展开 wrapper 后执行 strict ZZ 外壳 | 具体选素数与证书重试；沿用子入口待核项 | `FactorZZCorrect` | 成功运行推出因子正确；不是整个入口总会返回 |

以上 L2 目标和桥从[公开定理签名](../../proof/lean/CLPoly/Refinement/Generated.lean)及实际 wrapper 核对，可用页末的 Lean 检查方法复查。**最明确需要处理的是两件事**：为 strict 入口登记并核对独立的既定绑定；明确 EDF 的既定 L2 目标是 `EDFCorrect`，还是必须连接 `edf`。后者不能靠强化最终因子正确性来代替。

## EDF：执行端点、规约精化和算法桥

- **执行端点已核对。** [入口精化定理](../../proof/lean/CLPoly/Refinement/EDF.lean#L1184)
  的运行等式以 `Generated.StrictEDF.__edf_Zp_raw_ir` 为端点，固定传入
  `strictEDFRawOps` 和 `strictEDFSplitLaw`，并显式接收 `EDFTermination`。
  这是实际执行定义，不是另造一个满足规约的输出。运行绑定是否与独立的
  strict 交付基准一致仍按②登记。
- **已有带前提的规约精化。** 定理证明存在成功输出，并证明解码后为原
  累加器追加一组满足 `EDFCorrect` 的因子。终止参数提供每次重试的
  [有限执行轨迹](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L230)，
  轨迹中的候选与 RNG 更新受实际执行等式约束；定理没有无条件构造该参数。
- **没有与旧 L2 算法的执行桥，原因不只是随机性。**
  [旧 L2 `edf`](../../proof/lean/CLPoly/Algorithm/EDF.lean#L50)
  取有限候选列表，用半幂公式，耗尽就返回 `[f]`，分裂后两支使用同一个
  剩余列表。strict 模型有[特征 2 的 trace 分支](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L129)，
  失败后沿真实 RNG 继续重试，并将[左递归返回的 RNG](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L262)
  交给右递归。固定 RNG 或给出有限终止轨迹，并不能消除这些模型差异。
  若目标是算法精化，需明确建立与旧算法的适用范围和关系，或先确认一个
  包含这两条特征分支及候选流的 L2 目标；证明成功运行的对应关系与证明
  重试终止是两项独立义务。

## 基线与判定

审计 [issue #1](https://github.com/Godalin/CLPoly/issues/1) 下当前分支基线
`f84a7afef039c4655f10a8ae7809690f8690bc22` 的
[公开精化声明](../../proof/lean/CLPoly/Refinement/Generated.lean) 中全部 12 个入口。
先核对 Lean 展开后的定理执行端点、实际绑定和 L2 结论，再追踪下表所列执行依赖。
已有未提交的 [DDF 桥](../../proof/lean/CLPoly/Refinement/DDFMod.lean)
作为候选证据单列，不计入基线。正式开发分支的提交
`9fc2f432cc0d1067af5ee762f46732f66e49b0dd` 与该基线在 C++、
strict 生成执行体和相应精化实现上相同；公开包装及 Pass 9 有差异，
因此不混用包装指纹。

基线 Git 对象可用 `git rev-parse <commit>:<path>` 复核：

| 固定内容 | Git 对象 |
| --- | --- |
| `clpoly` | `eac272478fd30e1cb512defb94882c96aab54445` |
| `proof/cpp2lean_v2` | `fddf0d6cee23462692465d198300fb0e84c09819` |
| `proof/lean/CLPoly/Generated` | `cb42a2ebe5acfa0a0e6869a4f0509f4cfe416451` |
| `proof/lean/CLPoly/Refinement` | `c20abc18c731ce7bbb0d4a76a70c82a0134fc70d` |
| `proof/lean/CLPoly/Algorithm` | `32b3c79b07b958c1dd09609e276d644c79752feb` |
| `proof/lean/CLPoly/Model.lean` | `cb2b8c87e60da7913fe7e2e0ac2c501e912aba57` |
| `proof/lean/lake-manifest.json` | `65bf9a3ade4149ae858e9637669a0e236bedc74e` |

**Blocked** 表示已有明确执行差异或未交付依赖；**Open** 表示已核对端点，
但未闭合完整交付和传递对齐。二者都不表示 Lean 定理为假。未把任何入口
仅凭构建、生成一致性、手写模板文件名或数学结果正确性标记为完整通过。

## 早期源码对应审计：交付需求

以下保留的是对 Source→L1 的独立核查，不用于假定翻译正确时的四项判定。若既定底层契约已经授权抽象，算法差异不要求翻译侧重写实现。

1. **T1：五参 sparse 商余式。** [C++ 取模包装](../../clpoly/polynomial_factorize_zp.hh#L39)
   调用 [五参模板](../../clpoly/basic.hh#L698) 的 `umonomial/Zp/uless`
   实例，输出为局部 fresh `q, r`，只观察余式。DDF 的
   [实际绑定](../../proof/lean/CLPoly/Refinement/DDF.lean#L1942) 和 EDF 的
   [实际绑定](../../proof/lean/CLPoly/Refinement/EDF.lean#L446) 都使用 dense
   `strictModIR`。交付该 sparse 实例、实际调用包装及表示和分支契约，
   包括空被除式、单项式除数、一般 VHC 路径、可达失败行为；将非别名和
   非零除数证据接回调用点。可审查并正式接纳现有 Hensel 的
   [VHC 模型](../../proof/lean/CLPoly/Refinement/Hensel/DivmodVHC.lean#L541)，而非要求
   重写算法。四参 exact-div 不是该交付物。已有桥未以正式交付的 sparse L1
   为端点，不能关闭 T1。
2. **T2：单变量 sparse 乘法。** [幂模](../../clpoly/polynomial_factorize_zp.hh#L59)、
   [EDF trace](../../clpoly/polynomial_factorize_zp.hh#L324) 和
   [Hensel 建树](../../clpoly/polynomial_factorize_univar.hh#L352) 使用
   [多项式乘法](../../clpoly/basic_polynomial.hh#L272) 的
   [sparse 分派](../../clpoly/basic.hh#L452)；相应 Lean 的 Zp 运算绑定到
   [稠密转换和乘法](../../proof/lean/CLPoly/Refinement/DDF.lean#L549)。
   Hensel 整数单步也有独立差异：C++ 乘法按 VHC 游标逐步生成贡献，而
   [L1 整数乘法](../../proof/lean/CLPoly/Generated/StrictHensel.lean#L108)
   预先枚举全部项对，再按次数分组。交付 Zp 和 ZZ 两个具体实例的语义，
   或由翻译器侧明确接纳相应抽象并提供从实际分支到抽象的可组合证据
   （表示、正常返回、终止和调用者观察到的状态）。不能用乘积解码相同
   直接关闭此义务。两参 Zp GCD 本来就
   [调用 dense GCD](../../clpoly/polynomial_gcd.hh#L1093)，不按这个理由报缺口。
3. **T3：Hensel 执行扩展的交付来源。** [生成检查](../../proof/cpp2lean_v2/tests/build_strict_hensel.py#L378)
   从现有 Lean 文件回读并保留 EEA、树遍历、抽取和提升等扩展；检查通过
   不证明这些执行定义由固定输入重新交付。翻译器侧需交付可重现的扩展
   或明确维护的可信 lowering，固定依赖和模型来源。尤其
   [EEA 的实际 divmod](../../proof/lean/CLPoly/Refinement/Hensel/DivmodVHC.lean#L594)
   已用 sparse VHC，而不是 dense 替换；缺的是交付归属和绑定证据。
4. **T4：固定外部执行语义。** [EDF 随机接口](../../proof/lean/CLPoly/Generated/StrictEDF.lean#L12)
   只保证取样上界，不固定 C++ 引擎与分布的状态转换；
   [排序 provider](../../proof/lean/CLPoly/Refinement/FactorZp.lean#L437)
   只保证置换，连原样返回输入也满足，不保证 C++ 比较器的排序结果。
   请交付引擎与排序语义的固定绑定，或声明并举证经认可的观察抽象：
   例如只验证置换等价下的因子正确性时，不宣称输出顺序忠实，也不把
   依赖随机重试终止性的条件藏在 provider 中。
5. **T5：固定模板交付与来源。** SQF、DDF、EDF、有限域入口、选素数和最终
   ZZ 外壳均含生成脚本中的显式执行模板。模板本身允许，但翻译器侧须
   标识其维护责任、实际 callee/adapter 的批准绑定和 C++ 对应证据。
   特别是 [ZZ 外壳脚本](../../proof/cpp2lean_v2/tests/build_strict_vanhoeij_factor_zz.py)
   明确不是 AST 等价证明。此项为 Open，不是发现所有模板都与 C++ 不同。

## 早期源码对应审计：逐入口结果

以下 Blocked/Open 是较严格源码覆盖口径的历史判断，不是上方四项检查的结论。

| 公共执行入口 | L1 对齐与依赖 | 定理实际连接的 L2 端点 |
| --- | --- | --- |
| `__squarefree_Zp` | **Open**。生成 Yun shell 实际绑定导数、提根、首一化、raw GCD、四参 exact-div；需固定模板与物理 provider（T5）。 | 直接等于已有 `sqfZp`。 |
| `__ddf_Zp` | **Blocked**。实际 `mod/powmod` 使用 T1、T2；模板来源 T5。 | 直接等于已有 `ddf`；规范性和次数另列。 |
| `__edf_Zp` | **Blocked**。实际 `modPoly/squareAddMod/powmod` 使用 T1、T2；引擎/终止性条件 T4。 | 追加部分满足 `EDFCorrect`；不声称输出或随机轨迹等于已有 `edf` 执行。 |
| `__factor_Zp` | **Blocked**。真实 ops 组合 SQF、DDF、EDF，传播 T1、T2；排序 T4，模板 T5。 | `FactorZpCorrect`；阶段有 SQF/DDF 算法等式与 EDF 正确性，不是与一个 L2 调用结果逐项相等。 |
| `__select_prime` | **Blocked**。候选实际进入 [DDF、EDF](../../proof/lean/CLPoly/Refinement/SelectPrime.lean#L94)，传播 T1、T2、T4；输入/provider 前提及 T5 单列。 | 成功运行满足 `SelectionCorrect` / `SelectionPhysical`。 |
| `__polynomial_GCD` 扩展 Zp 重载 | **Open**。实际是五参 VHC 商余式；T3 未闭合，不能误报为 dense 替换。 | 首一 gcd 等式及 Bézout/整除规约，不要求与某个 L2 EEA 循环逐步相等。 |
| `__hensel_step` | **Blocked**。实际加减、整数长除及乘法取自 strict 定义，乘法差异见 T2。 | `HenselStepCorrect` 二次提升不变量；输入 readiness 显式。 |
| `__hensel_lift_recursive` | **Blocked**。实际遍历使用上述单步，传播 T2；扩展 T3。 | `HenselLiftRecursiveCorrect` 记录具体提升步骤。 |
| `__hensel_extract_factors` | **Open**。直接运行生成抽取，无上述乘法依赖；树与表示前提、扩展 T3。 | `HenselExtractCorrect` 抽取轨迹。 |
| `__hensel_tree_build` | **Blocked**。实际建树调用 dense Zp 乘法及 sparse EEA，受 T2、T3 影响。 | 拓扑、建树证书和初始节点不变量。 |
| `__hensel_lift_upoly` | **Blocked**。实际建树、单步、抽取的依赖传播 T2、T3。 | `HenselLiftEntryCorrect` 的完整阶段证书。 |
| `__factor_squarefree_primitive_ZZ` | **Blocked**。[执行包装](../../proof/lean/CLPoly/Refinement/VanHoeijFactorZZ.lean#L45) 绑定实际选素数及证书重试，传播 T1–T5。 | 成功运行推出 `FactorZZCorrect`；另有条件重试定理，不等同于原生入口无条件终止。 |

## 复核与剩余范围

- Lean 4.29.0：通过 `lake env lean` 导入公开精化模块，`#check` 全部
  12 个定理，并用 `#print` 核对 DDF、EDF、SQF、Hensel step/EEA/tree、
  候选和 ZZ 入口的八个实际绑定。
- Apple Clang 17：用包含 `clpoly/clpoly.hh` 的翻译单元检查
  `__upoly_mod` 与 Zp EEA 的五参调用对应；对应命令见
  [源码核查](../fixes/ddf-fix-sparse-mod-refinement.md)。
- 七组 strict 生成脚本的 `--check` 通过：SQF、DDF、EDF、有限域入口、
  选素数、Hensel、van Hoeij ZZ 外壳。对 Hensel，此结果只检查由脚本
  拥有的前缀和扩展的回读保留，不验证扩展来源。
- 另直接运行 [Pass 8 corpus 生成器](../../proof/cpp2lean_v2/tests/build_pass8_corpus.py)
  （`--output <临时文件> --skip-refinement`）：68 个顶层函数均进入输出，
  但输出与仓库里的 Corpus 不逐字节相同，且含未解析调用的 `sorry`。
  用 [AST 提取器](../../proof/cpp2lean_v2/scripts/survey_ast.py) 在临时
  cache 刷新 `__ddf_Zp`、`__edf_Zp`、`__upoly_mod` 和
  `__upoly_powmod`，其余函数仍用仓库 cache，再跑同一翻译管线：新
  `__upoly_mod_ir` 仍调用 `pair_vec_div5` 并取 `.snd`。Lean
  `#synth` 和 `rfl` 确认该调用通过实例绑定到手写
  `SparsePolyZp.divmod`，而不是原生 VHC 循环模型。
  同一轮重新生成的 `StrictDDF` 则与仓库逐字节相同：
  [脚本](../../proof/cpp2lean_v2/tests/build_strict_ddf.py#L182)
  只从 MIR 选择 `__make_zp` 和 `__upoly_subtract_x`，其余追加
  adapter，取模再由精化层绑定到 dense。故 strict 生成可复现不意味着
  其运行了 Pass 8 翻译得到的取模调用。

本轮覆盖 12 个公开入口，不是对每个底层 callee 的自动闭包认证。独立算术、
未公开入口、多变量、未知间接依赖及 CI 的通用证据传播不标为通过。是否
扩展 Source→L1 核查或更换既定 L1 不属于本轮四项检查。

## 后续迁移对以上结果的修订

- 以上 DDF 稠密余式是迁移前的执行绑定。现在 DDF 分裂后和幂模中的
  余式、EDF 特征 2 trace 中的余式都执行
  [Pass 8 生成的取模](../../proof/lean/CLPoly/Generated/StrictDDF.lean)。
  [稀疏长除精化](../../proof/lean/CLPoly/Refinement/Pass8SparseDivision.lean)
  证明它在规范、非空除式的输入域上不走默认返回分支。两者的分裂求商、
  幂模和 GCD 都使用 Pass 8 的实际绑定。DDF 现在直接执行
  [完整的 Pass 8 入口](../../proof/lean/CLPoly/Generated/StrictDDF.lean#L169)；
  精化证明在有效输入上不会命中下降守卫的默认返回，结果对应既有 L2
  算法。公开 DDF 定理不再要求外部算术 provider；DDF 减 `X` 和 EDF
  减 `1` 的证明也不再要求 `2p` 能放进一个机器字。
- SQF 的外层和 Yun 现都从 Pass 8 的主体生成。Yun 的尾调用改成
  返回同一组下一轮参数；外层两个自身调用改成返回同一子问题和原后续
  代码。良基驱动层只提供下降和执行这些续段，不选算术实现。公开定理
  仍把实际结果连接到既有 `sqfZp`。翻译侧已修复限定名 `clpoly::Zp`
  的数组类型识别，以及导数绑定的 64 位截断：对
  `p=18446744073709551557`、`(p-1)X²`，原输出系数为
  `18446744073709551496`，C++ 输出为 `18446744073709551555`。
  现调用修复后的同一导数绑定，并用数学模乘连接原 SQF 证明。
- Hensel 的首因子缩放、显式精度累乘和最终缩放使用
  [Pass 8 生成循环](../../proof/lean/CLPoly/Generated/StrictHensel.lean)；
  不是对整个 Hensel 入口的判定。原翻译将 `factors_adj = factors` 发成
  按数量构造的 `Array.replicate … default`；修复后重新生成的定义保留
  `factors` 本身。建树的八字段聚合现发出保留全部字段的
  `HenselNode.mk`，不再走数组到默认节点的转换。建树与递归提升
  的整个执行仍需与同版 Pass 8 建立衔接。另有一个源码边界：
  `int mid = (start + end) / 2` 的加法可以超出有符号 `int`，
  仅检查因子总数能装入 `int` 不足以排除这条路径。例如右子区间
  `[800000000, 1600000000)` 的端点和超过 `INT_MAX`。这是 C++
  算术问题，不是翻译器把安全加法翻错；全域衔接需要源码安全的中点
  算法，或由调用端证明当前源码的每个递归区间都不溢出。
- EDF 的现有 [L2 算法](../../proof/lean/CLPoly/Algorithm/EDF.lean#L50)
  不含特征 2 的 trace 分支。两者不是仅缺一个等式：取
  `p=2, d=1, f=X(X+1), r=X`，实际 trace 取到 `X`，与 `f`
  的 GCD 是真因子；现有 L2 则算 `r^0 - 1 = 0`，得到整个
  `f` 并拒绝该候选。新的 `EDFRun` 用同一候选定义覆盖两种特征，
  显式表达逐次采样重试、先左后右及返回 RNG。公开入口定理同时给出
  `EDFRun` 与 `EDFCorrect`，其中执行关系依赖有限成功重试证书，
  不把它解读成任意 RNG 都会成功，也不把旧 `edf` 当成等价模型。
  奇特征候选的减一入口现在直接执行 Pass 8 遍历和返回分支，原来的
  稀疏规范性与数学减一证明通过生成循环的一步等式复用。
- 仍不把有限域顶层判为 Pass 8 原样执行：Pass 8 的 RNG 绑定为
  `UInt64` 状态的 xorshift 模型，Strict/对拍用参数化引擎或 MT19937
  实例；种子和序列未与 Pass 8 同一绑定。更具体地说，Pass 8 调用的
  `UniformIntDist.mk` 仍是恒零占位，导致随后 `Rng.next_advance` 的
  样本恒为零。这需要翻译侧交付正确的状态与分布绑定；不能通过给
  零采样循环补下降证明解决。顶层排序契约仍只证明
  置换，不能推出 C++ 比较器的结果有序。
- ZZ 的缓存刷新复现了当前证书重试结构。翻译器现在不会再为
  循环体返回值的 `for (;;)` 添加不可达的单位值返回。试将三个证书
  相关函数加入临时翻译范围后，仍缺 `__vanhoeij_result` 的
  正确记录类型与字段、证书构造和验证子调用、下一精度及其溢出路径；
  新生成文件还显示 `LLLMatrix` 构造和 norms 指针未绑定，
  `std::numeric_limits<int>::max()` 与普通 `max` 未区分，`throw`
  仍产生占位。单纯添加循环下降证明不能补齐这些缺口。

验证：重新生成的 Pass 8 与 Strict DDF 共 12 个同名定义逐一相同；
SQF 的提根入口和循环在移除入口 `partial` 修饰后也逐一相同。有限域
主证明目标 `CLPoly.Refinement.FactorZp` 构建通过。C++/Lean 导数回归
通过 4 例（含大素数溢出反例）；SQF 和 EDF 减一切换后的有限域
因式分解对拍通过 7 例，有限域 14 条定理只依赖 Lean 标准公理。
Pass 1 和 Pass 7 测试分别通过 13 与 6 例。单独运行最新
Pass 8 Hensel 建树子图及 C++ 对应入口，四个一次因子的节点位置、
区间与左右乘积检查均通过；这次运行仍是原 Pass 8 的 partial 定义，
不作 Strict 终止证明。

## 当前结论

上文的待办和失败描述是迁移中间状态，并非当前结果。现有
[12 条公开精化定理](../../proof/lean/CLPoly/Refinement/Generated.lean)
在各自前提下使用 Pass 8 派生的 Strict 执行，或通过 Lean 检查的运行对应接入 Strict。
两条最终定理分别给出有限域因式分解和整数平方自由本原因式分解的 L2 正确性。

- 有限域入口使用参数化、有状态的有界采样接口，不使用旧的恒零采样占位；
  排序使用源码生成的比较器，证明结果是按次数排序的置换，不约束同次数因子的顺序。
- Hensel 的 EEA、建树、二次提升和辅助计算接入
  [Pass 8 / Strict 运行对应](../../proof/lean/CLPoly/Refinement/HenselPass8Pipeline.lean)。
  C++ 建树中点改用不溢出的区间计算；负精度不属于精化契约。
- 整数入口的外层分支、精度计算和证书重试接入
  [van Hoeij 运行对应](../../proof/lean/CLPoly/Refinement/VanHoeijPass8Pipeline.lean)，
  与已有 Strict 定理组合。

这不验证 MT19937、整个翻译器或全库；输入域、EDF 有限重试证据及选定原语
绑定见[精化索引](../../proof/lean/CLPoly/Refinement/README.md)。
本批补齐的是公开精化链，不包含 issue 提议的通用覆盖清单与 CI 检查器。
