# 2026-12-28 单变量翻译和精化第四轮复审

基线为 PR #28 的 `c6cb9f1f`。本次只处理[复审指出的三项问题和两项可选回归](https://github.com/lihaokun/CLPoly/pull/28#pullrequestreview-6528525220)。单独的 require 证明分支和后续实验没有并入。

## 变更与取舍

1. GCD 按实际顺序分派。原先两个方向都要求就绪，导致短操作数走 Euclid 时还要提供反向 HGCD 工作区。现在只给选中的方向传递就绪证明。递归供给按父调用的高位切片及中间除法结果索引，子调用携带严格递减证据。长度 $(340,2)$ 的两个公开分派实例和独立的 HGCD 基本分支实例进入公理审计。一般递归分配仍没有构造，旧的全局 Yun 接口不能用来声称所有调用都非空。
2. 稠密长度严格小于 $2^{63}$。非空乘法先检查输出长度再分配。Hensel 树用前缀整除完整非零乘积及次数可加性证明每步都符合要求。直接实例化整数入口的成功或退出定理，没有增加公开分解前提。
3. 修正生成后文本检查中的正则表达式转义，分别注入三种违规表达式。更新 MIR 计数、UB 清单说明和 Hensel 前提说明。给 C++ 构造器增加负次数测试。

## 验证

- 刷新 66 个 AST，运行 Pass 1–8 测试、UB 清单、17 个生成器和精化边界检查，68 个 Corpus 根逐字节一致。Lean 算术与 CFG 差分 24,576 例通过。
- macOS 本地 Clang UBSan 下 Hensel 82、重组 399、有限域分解 245 项通过。普通调试构建下整数分解 256 项和回归 2 项通过。
- 扩展检查发现独立问题。对 `test_factorize` 和 `test_factorize_bugfix` 额外启用 `-fsanitize=undefined -fno-sanitize-recover=undefined`，两者都在 `clpoly/monomial_order.hh:461` 中止。单变量时 `64 / vars.size()` 等于 64，移位宽度达到操作数位数。相关源码、测试和 Makefile 与基线一致。未在本次精化修正中改动此通用压缩函数。
- 最终 Lean 构建完成 3,729 项任务。三份审计分别覆盖 466、53 和 215 个定理，依赖限于 `propext`、`Classical.choice`、`Quot.sound`。审计脚本自测 5 项通过。B2B 的 13 个 Lean 测试、EDF 确定性异常退出检查及 C++ 和 Lean 对拍 3,310 例全部通过。

## 文件

- `proof/lean/CLPoly/Impl/` 下的 `StrictGCDHGCDRefinement.lean`、`StrictPolynomialGCDRefinement.lean`。
- `proof/lean/CLPoly/Refinement/` 下的 `DDF.lean`、`Pass8Dispatch.lean`、`Pass8GCD.lean`、`SquarefreeZp.lean`、`SquarefreeZpEntry.lean`、`FactorZp.lean`、`Hensel/Tree.lean`、`HenselPass8Pipeline.lean`、`ProviderWitness.lean`、`IntegerEntryWitness.lean`、`Generated.lean`、`FinalAxiomAudit.lean`、`README.md`。
- `proof/lean/CLPoly/Pipeline/L1.lean`、`proof/lean/scripts/check_axiom_audit.py`。
- `proof/cpp2lean_v2/` 下的 `passes/pass8_raw.py`、`passes/pass9_refine_gen.py`、`tests/test_raw_cfg.py`。
- `test/test_hensel.cc`、`docs/design/l1-translation-validation/ub-catalog.md`、`docs/fixes/cpp2lean-fix-round4.md` 和本日志。

## 度量

- 耗时 约 28 分钟，含本地验证，不计远端 CI。
- 迭代 按本轮记录共 10 次有效的单文件或依赖构建检查（HGCD、GCD、两次 SQF、DDF、三次实例及两次整体构建），不计重复构建同一文件和依赖未就绪的调用。
- Lean 相对基线增加 378 行，删除 181 行。C++ 只增加 3 行测试，生产代码未改。
- 放弃单纯修改证明前提而继续允许构造器成功返回的方案。通过执行检查和临界值回归保留对异常路径的约束。
