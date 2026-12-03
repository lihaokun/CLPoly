# EDF：从 Pass 8 生成体到有状态精化

日期：2026-12-03

原有 Pass 8 已正确传递 `rng&`，但随机多项式把分布构造器的占位返回值 `0` 当作取样上界，导致每个系数为零。本次只给 `__upoly_random` 的 `uniform_int_distribution<uint64_t>(0,p-1)` 增加窄规则。在正素数 `p` 的领域内，调用降为独占上界 `p` 的 `edfDrawBelow`，仍由 Pass 2b 拆出样本和新的 RNG 状态。旧的其它 STL 分布规则不变。

[Strict 生成器](../../proof/cpp2lean_v2/tests/build_strict_edf.py)读取同一 Pass 8 随机循环、候选分裂、重试和 EDF 入口。随机循环保留生成的有符号索引和零系数分支，添加下降度量；候选与入口用既有余式、GCD、整除和 monic 接口运输证明；重试按精确有限轨迹下降，递归按多项式度数下降。`--check` 对照提交的 Pass 8 EDF 片段。完整 Corpus 重生成不属于本次范围，只更新其中的取样片段。

[EDFRandom.lean](../../proof/lean/CLPoly/Refinement/EDFRandom.lean)直接证明生成随机循环的规范性和度数界；[EDF.lean](../../proof/lean/CLPoly/Refinement/EDF.lean)建立 Strict 重试与 Pass 8 单步的有限执行对应，并沿用既有有状态 L2 关系。明确不验证 MT19937 实现及其概率分布：验证边界是抽象有界取样及其状态推进，仍要求精确的有限重试证据，不声明任意流都会成功或无条件终止。

源码核对：用 Clang 重新提取随机多项式、EDF 和减一的 AST，三组 Pass 8 输出与缓存一致。修改前后分别完整生成 Pass 8，输出只变动取样的三行。取样回归覆盖 `p = 2` 的非零端点，完整 EDF 用例覆盖三类重试及左右子问题的状态和因子顺序。

`lake build CLPoly.Refinement.EDF B2B.EDFRuntime`、Strict 生成一致性检查、Pass 5 回归（8/8）、固定随机流回归和有限域 C++／Lean 对拍（7/7）均通过。重试对应和 EDF 入口精化的公理检查只得到 `propext`、`Classical.choice`、`Quot.sound`。奇特征候选保留原指数运算，显式把无损的机器字面量和指数转换到对应的 Lean 整数类型。

涉及文件：Pass 5 的范围匹配和引用输出表、Pass 8 corpus 生成器、Strict EDF 生成器、Corpus/StrictEDF 生成物、Model 的默认取样原语、EDFRandom/EDF 精化、B2B 的 EDF 执行器及回归。

## 度量

- 耗时：约半小时，含生成、证明和回归。
- 迭代：主要分为取样循环的 Int64 下降、重试源语义对应和奇特征指数的类型归一三轮。
- Lean 改动：当前 EDF 工作树约新增 330 行、移除 206 行（含生成物与可执行回归）。
- C++ 改动：0 行。
- 放弃的方案：保留独立的 Nat 取样循环并事后证明它与生成体等价；改为直接证明生成的 Int64 循环。
