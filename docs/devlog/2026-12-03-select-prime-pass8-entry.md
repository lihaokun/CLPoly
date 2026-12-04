# 选素数接入 Pass 8 生成体

日期：2026-12-03

[Strict 生成器](../../proof/cpp2lean_v2/tests/build_strict_select_prime.py)从同一份 Pass 8 输出接入候选筛选、两层因子收集循环、最佳候选更新和入口。失败过滤保留原随机状态；只有通过过滤的素数计入有效尝试数，同因子数不替换最佳候选。保留原有不可约早返。公开精化定理仍以实际 Strict 入口为端点，连接既有 `SelectionCorrect` 和 `SelectionPhysical`。

两层遍历按数组剩余长度下降。外层不能用通用启发式给出的 `f.size - tried`：被拒候选只推进素数。移除此处误判的度量，Strict 使用 `(maxTries - tried, 素数枚举秩)`；没有重写翻译器的候选或搜索规则。

求导和 GCD 直接使用 Pass 8 绑定。首一化使用生成的入口，并证明它与原首一化证明使用的执行结果相同。素数枚举保留原有 Strict 异常：纯 Pass 8 兼容绑定在越界时原样返回，不能当作有效推进；新定理证明该纯绑定恰等于 Strict 成功值、失败时回填旧素数。未修改普通 Corpus 的异常接口，也未验证 GMP 实现或 MT19937。

涉及 [Pass 8 codegen](../../proof/cpp2lean_v2/passes/pass8_codegen.py)、[Strict 生成物](../../proof/lean/CLPoly/Generated/StrictSelectPrime.lean)、[精化](../../proof/lean/CLPoly/Refinement/SelectPrime.lean)、[回归](../../proof/lean/B2B/TestSelectPrimeGenerated.lean)。没有 C++ 改动。

验证：新提取 Clang AST 的五个生成定义与缓存一致；`lake build CLPoly.Refinement.SelectPrime` 和生成一致性检查通过。公开定理和整数顶层的选素数包装独立类型检查通过，公理审计只列出 `propext`、`Classical.choice` 和 `Quot.sound`。回归覆盖拒绝不计数、同分保留、不可约早返及上下界异常；六组 C++/Lean 对拍覆盖正反向枚举，所选素数、因子数和不可约标志均一致。

## 度量

- 耗时：约半小时，含源码对照、生成、证明和对拍。
- 迭代：先迁移控制流和下降证明，再补实际算术绑定及素数枚举边界等式。
- C++ 修改：0 行。
- 放弃的方案：用数组长度度量搜索、直接沿用拒绝不前进的纯枚举绑定。
