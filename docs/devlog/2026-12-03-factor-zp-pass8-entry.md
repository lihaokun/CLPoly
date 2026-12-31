# 有限域分解顶层接入 Pass 8

日期：2026-12-03

从同一份 Clang AST/Pass 8 输出接入顶层入口、两个外层 range-for 和比较器，保留既有的最内层循环。Strict 适配只传播下层 `RawExec` 失败、投影不再被观察的生成返回字段，并给循环加下降证据。原数组读写保留；Lean 证明各次同位写回不改变遍历数组。实际 DDF/EDF 调用和随机状态传递仍由生成代码决定。初始 RNG 是已约定的抽象边界，MT19937 不在验证范围。

在翻译器侧把此处 `std::sort` 的实际比较器绑定到 Lean 的 `mergeSort`，用 `¬ less b a` 表示非降序。`FactorZpRawOps` 不再接收可更换的排序操作；证明在运行所得的实际数组上给出置换和非降序，不约束同次数因子的次序。公开定理仍接原来的 `FactorZpCorrect`，并且补齐了非空常数的直接返回分支。

相关文件：[Pass 8 codegen](../../proof/cpp2lean_v2/passes/pass8_codegen.py)、[Strict 生成器](../../proof/cpp2lean_v2/tests/build_strict_factor_zp.py)、[精化](../../proof/lean/CLPoly/Refinement/FactorZp.lean)、[公开包装](../../proof/lean/CLPoly/Refinement/Generated.lean)、[回归](../../proof/lean/B2B/TestFactorZpGeneratedOrder.lean)。没有修改 C++。

重新用 Clang 提取顶层 AST，五个 Pass 8 定义与缓存一致。生成检查对照已检入的五个片段，并在独立模块检查这些片段可编译。有限域精化目标构建通过；公开包装和 pipeline 包装单独检查，公理仅为 `propext`、`Classical.choice`、`Quot.sound`。有限域 C++/Lean 对拍 7/7，常数分支和两层 RNG 串接回归通过；原样返回的排序负例被回归拒绝。通用 Pass 8 两组旧测试的四个失败在基线同样存在，不在本次改动中修复。

## 度量

- 耗时：约二十分钟，含源码对照、生成、证明迭代及运行检查。
- 迭代：先处理生成循环的写回尺寸和两层证明，再补常数分支和排序验收。
- C++ 改动：0 行。
- 放弃的方案：继续保留可注入的排序 provider；改在翻译器侧固定可证明的排序绑定。
