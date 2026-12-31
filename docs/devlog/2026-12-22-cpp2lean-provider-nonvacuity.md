# 2026-12-22　修复 EDF 和稠密乘法提供者的空真前提

## 背景与决策

从 `374fe1c6` 分出 `fix/cpp2lean-nonvacuity`。PR #28 的复审给出两个空类型反例，分别是一次多项式被要求再分裂，以及任意自然数次数被要求能放进机器字。两个反例都会使依赖相应参数的精化定理无法实例化。详细论证见[修复方案](../fixes/cpp2lean-fix-provider-nonvacuity.md)。

- 在 Strict EDF 生成时将叶子判断和次数判断的证据传给重试接口。递归精化直接复用同一条轨迹。用真实候选计算证明每个非叶输入都有成功样本，再构造一个按重试边界覆盖所有有限系数序列的自然数流，证明真实采样循环能命中它。由此获得对所有机器素数同时有效的 EDF 终止见证和选素数运行时提供者。
- 对非零乘法，检查较长输入的稠密长度后才申请四个互不重叠的区域。超界返回 `arithmeticOverflow`。B2B 直接使用经过证明的工作区构造，移除了这一分配器原有的证明擦除占位。
- 独立建树阶段显式接收 `TreeProductFits`。独立提升的不变式增加调整后乘积的界。由区间积的整除关系控制中间结果，在选素数成功后的辅助定理传入已有的输入次数界。两条公开分解入口的前提不变。首次默认构建发现 L1 导出也要同步转交乘积界，已经修正。
- 见证证明了上述提供者类型可满足。它不证明 MT19937 对所有种子都终止、物理分配必然成功，或其余 Hensel 就绪条件自动成立。未改 C++ 算法、随机数发生器或上游 PR。

## 回归

- Lean 在独立的负例探针中拒绝了缺少分支证据的旧 `retryTrace` 调用和缺少长度证据的旧 `workspace` 调用。永久回归包括超界单项式定理、生成器接口测试和一用采样器就报错的叶子运行测试。对次数 $2^{64}-1$ 和 $2^{64}$ 分别测试交换左右、相等长度与任一侧为零的分支。
- Python 的 Pass 8、受检算术和义务清单测试分别为 28、10 和 12 项。另有发射基础与控制流、模幂、精度计数和原始控制流测试 44 项，共 94 项通过。17 个生成器、Pass 9 契约和 68 个 Corpus 根的生成复现通过，义务清单、严格精化边界与 B2B 隔离检查通过。
- `lake build` 默认构建 3637 项、扩展构建 3721 项通过。用 `scripts/check_axiom_audit.py` 分别核对 Final、Retry、Separation 三份报告，451、53、215 条，按定理名去重 704 条。依赖仅限 `propext`、`Classical.choice`、`Quot.sound`。
- C++ 与 Lean 的 B2B 向量 3310/3310 通过。13 个 Lean 运行测试文件通过。另起进程注入 EDF 采样故障，进程按预期以状态 1 退出，报告 `RawFault.arithmeticDomain`。

## 涉及文件

- `proof/cpp2lean_v2` 下的 `tests/build_strict_edf.py`、`tests/test_pass8_review.py` 和 `passes/pass9_refine_gen.py`。
- `proof/lean/CLPoly` 下的 `Generated/StrictEDF.lean`、`Pipeline/L1.lean` 和以下 Refinement 文件。
  - `DDF.lean`、`EDF.lean`、`EDFFairEngine.lean`、`EDFSplitExistence.lean`、`ProviderWitness.lean`。
  - `Hensel/Tree.lean`、`Hensel/TreeBuild.lean`、`Hensel/Entry.lean`、`HenselPass8Pipeline.lean`、`VanHoeijRetryHensel.lean` 和 `FactorZZ.lean`。
  - `Generated.lean`、`FinalAxiomAudit.lean` 和 `README.md`。
- `proof/lean/B2B/StrictRuntime.lean`、`proof/lean/B2B/TestEDFIdealRandom.lean`、`proof/lean/B2B/TestWordGuards.lean` 和上文链接的修复方案。

## 度量

- 耗时约 25 分钟，从 22:58 开始，包括设计、调试和本地验证。
- 迭代按独立编译后修改统计。分裂样本 3 轮，采样流 5 轮，完整提供者 2 轮。其余生成、工作区与 L1 各修正 1 轮。未计入只查询类型的探针。
- Lean 相对基线共增加 719 行、删除 80 行。其中手写证明和管线增加 674 行、删除 42 行，生成文件增加 11 行、删除 6 行，B2B 增加 34 行、删除 32 行。
- C++ 修改 0 行。对应原有采样及 EDF 主体为 `polynomial_factorize_zp.hh` 第 88–104、297–356 行，建树为 `polynomial_factorize_univar.hh` 第 358–428 行，共 148 行，含空行与注释。
- 放弃只在叶子特例上造终止证书的方案，因为它无法实例化公开接口。分裂样本证明也省掉了第二个不可约因子的选取，直接使用整个余因子。
