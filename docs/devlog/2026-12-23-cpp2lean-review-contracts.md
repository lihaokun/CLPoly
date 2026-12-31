# 2026-12-23　PR #28 复审的调用约定、分派与验证

从 `9574afa8` 继续，独立分支为 `fix/cpp2lean-review`。具体问题和证明思路见[修复记录](../fixes/cpp2lean-fix-review-contracts.md)。

## 主要决策与验证边界

- C1 和 C2 涉及翻译器能否忠实表达原始调用。可选输出的地址、显式空指针和默认空参数通过同一条调用约定连接到实际生成的 `__lll_reduce_ir`。拒绝未识别指针、别名、提前返回和额外写入。比较器在局部形参作用域外求值。现有模型不能表达的运行期 RNG 种子直接拒绝。
- C3 已由真实 MIR 生成，保留除数及乘法变异回归。C4 对应 C++ 的公共 GCD 包装。双方非空时复用稠密和 Yun 实现定理，零输入路径只使用实际所需的首一化运算。DDF 和 EDF 可达的左零调用无需物理工作区，其他调用的工作区尚需外部提供。
- C5 在声明内部核对 DDF 的三个分派。对同名函数要求唯一实现。Zp 和稠密多项式的同名方法甚至具有相同的参数类型，因此在所属类内选取。Hensel 断言绑定到所选函数的文件和字节区间。
- C6 从 Clang 记录声明传递聚合字段，在 Pass 5 确定 Zp 投影类型。可变结构化绑定在当前循环的跳转前重建，break 额外写回容器。重新生成 Corpus 时，Wang 中读取可变引用的两个循环也获得了写回，部分局部变量随 SSA 重新编号。
- C7 复用已有的生成器枚举。用相同的 C++ 样例执行原生与翻译结果。对高次数 GCD 单独传入有限的测试堆，避免默认工作区按次数平方放大。RNG 对照以自然数按位运算和截断重算模型状态，未建立与 C++ MT19937 的分布等价。错误注入按逻辑区域分类，不代表每条生成语句都可到达或已证明安全。
- W1 锁定分派和成功性审计项，重复报告拒绝。W2 的负数守卫和有符号整数范围断言在基线上已有，补充其余精度助手的随机测试。W3 消除常真循环的虚假出口。W4 检查项目源码摘要，补 UInt64 到 Nat 转换。W5 更新公开定理和审计说明。W6 把交换 mu 行的失败区域改为 4，主矩阵仍用 0。

## 验证

- 严格刷新 66 个 AST 目标，Pass 5 的 68 个实例无未解析项，Corpus 逐字节可复现。21 个 Python 测试文件、17 个生成器、5 项清单及边界检查通过。一次 Clang 抽取在高负载下超时，重跑通过。
- 默认与扩展 Lake 构建分别通过 3637 和 3722 个任务。对最终构建中的三份 Lean 公理报告分别运行检查，456、53 和 215 项只使用标准公理。另有 3 组脚本反例。
- 可选输出合编执行、25 个捕获比较器样本、30 个结构化绑定对照、24576 个算术及控制流结果、247 个精度样本通过。UBSan 下 Hensel 76 项、重组 399 项通过。检查过清单的四个变化，均为编号或路径改变。
- 修改常真循环后重新生成了 DDF 和 Newton 路径，按最终源码重建依赖，并对最终构建日志按审计文件分别取出完整报告。未把重建期间重复运行的旧版审计作为最终结果。
- 最终版本通过 13 个 Lean 执行测试、EDF 预期失败用例和 3310 组 C++ / Lean 背靠背向量。

## 度量

- 耗时约 1 小时 52 分钟，含设计、编码、两轮依赖重建及等待。高负载时改用低并发验证。
- 迭代按模块计，公共 GCD 桥 3 轮，可选输出执行样例 2 轮，控制流与生成路径在去除常真分支后另做一次完整重建。
- 相对基线，Lean 生成目录新增 182 行、删除 205 行。证明、公开定理及管线新增 156 行、删除 14 行，其中公共 GCD 桥 138 行。B2B 新增 129 行、删除 17 行。
- 公共 GCD 对应 `clpoly/polynomial_gcd.hh` 第 1124–1150 行的 27 行包装代码，复用已有内核证明。无生产 C++ 改动，`test/test_hensel.cc` 增加 16 行随机对照。
- 放弃按方法名全局选最后一个 Clang 结果，同名重载无法区分。放弃只在循环体末重建结构化绑定，提前退出会丢写回。放弃在 DDF 和 Newton 生成器中保留旧的双出口形状，直接消费唯一的真实出口。

## 涉及文件

- `.github/workflows/` 下的 `cpp2lean-v2.yml`、`lean-proofs.yml`
- `docs/design/l1-translation-validation/survey/` 下的 `pass5-smoke.md`
- `docs/fixes/` 下的 `cpp2lean-fix-review-contracts.md`
- `proof/cpp2lean_v2/` 下的 `cast_table.py`、`class_map.py`
- `proof/cpp2lean_v2/passes/` 下的 `pass1_parse.py`、`pass2b_callsite_ref_elim.py`、`pass4_iter_recognize.py`、`pass5_operator_resolve.py`、`pass6_ssa_build.py`、`pass8_codegen.py`、`pass9_refine_gen.py`
- `proof/cpp2lean_v2/scripts/` 下的 `survey_ast.py`
- `proof/cpp2lean_v2/tests/` 下的 `build_pass8_corpus.py`、`build_strict_ddf.py`、`build_strict_gcd.py`、`build_strict_recombine.py`、`checked_ddf.py`、`lower_hensel_pipeline.py`、`test_optional_output.py`、`test_pass1_parse.py`、`test_pass6_ssa.py`、`test_pass8_review.py`、`test_range_writeback.py`、`test_raw_cfg.py`、`test_ub_inventory.py`
- `proof/cpp2lean_v2/tests/fixtures/` 下的 `hensel_pipeline.pass8`、`ub-sites.txt`、`vanhoeij_pipeline.pass8`
- `proof/cpp2lean_v2/tests/fixtures/recombine/` 下的 `__extract_candidates.pass8`、`__lll_reduce.pass8`、`__vanhoeij_validate_partition.pass8`
- `proof/lean/B2B/` 下的 `StrictRuntime.lean`、`TestPass8Dispatch.lean`、`TestPass8Properties.lean`
- `proof/lean/CLPoly/Generated/` 下的 `Corpus.lean`、`Pass8HenselPipeline.lean`、`StrictDDF.lean`、`StrictFactorZp.lean`、`StrictRecombine.lean`
- `proof/lean/CLPoly/Pipeline/` 下的 `L1.lean`
- `proof/lean/CLPoly/Refinement/` 下的 `DDF.lean`、`FactorZp.lean`、`FinalAxiomAudit.lean`、`Generated.lean`、`Pass8GCD.lean`、`README.md`
- `proof/lean/scripts/` 下的 `check_axiom_audit.py`、`test_axiom_audit.py`
- `test/` 下的 `test_hensel.cc`
