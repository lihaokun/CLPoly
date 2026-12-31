# PR #28 第二轮 · 受检算术与 van Hoeij 精度增长

2026-12-22，基于 `7b418eb1` 的[修正方案和自然语言证明](../fixes/cpp2lean-fix-ub-compensation.md)。本轮落实第一个生产函数，对应 W2 和第一项 P0 的标量部分。分支 `fix/pass8-require-obligations` 未合并。

## 修改及依据

- `proof/cpp2lean_v2/class_map.py` 登记 `__vanhoeij_next_precision`。`ir_types.py` 与 Pass 1、5、6 在操作节点上保留计算类型、函数和站点编号。Pass 5 按当前函数存放旧转换条件，避免并发翻译相互消费。Clang 原始树的操作种类、类型和顺序与 Pass 5 清单独立核对。
- `passes/pass8_checked.py` 从 MIR 分支生成受检执行。只有执行到的分支求值。纯输出路径拒收带标记的函数。静态算术用 Lean 的成功证明提取值，动态计算经 RawExec 传播错误。当前仅支持受限无环标量控制流，无法处理的控制流和残留条件均报错。`scripts/survey_ast.py` 拒收编译失败或截断的 JSON。
- `tests/build_pass8_corpus.py`、两个 van Hoeij 生成器、快照及其对应 Lean 文件接通受检路径。新生成的精度函数中有 5 个站点，4 个是上下限表达式中的闭合运算，另一个是精度乘二。未把整个函数归约为一份手写模板。
- `clpoly/polynomial_factorize_univar.hh` 在乘二之前排除小于 `INT_MIN / 2` 的输入。保留原有最大值异常和饱和次序。C++ 有定义的负输入仍与宽整数规格一致。
- `proof/lean/CLPoly/CheckedInt.lean` 定义 Int32 和 Int64 算子。`Refinement/VanHoeijRetryArithmetic.lean` 给出错误的充要条件和正常值规格。`VanHoeijPass8Support.lean` 的 `Refinement.VanHoeijPass8Pipeline.precisionStep_spec`对所有输入成立。`VanHoeijRetryTotal.lean` 从已有正精度和未完成分支导出安全界。`VanHoeijRetryAudit.lean` 增加 5 条审计。
- `test/test_hensel.cc`、两个 B2B 注册表、向量及其生成脚本覆盖负边界。`test_checked_arithmetic.py` 从独立无守卫 C++ 表达式生成 Lean 检查。`test_pass8_review.py` 增加输出变异。三个 CI 工作流增加 UBSan、自动枚举生成器与 Lean 表达式测试，未改变分支触发范围。

## 本地验证

在 macOS 上使用 Apple Clang 21、Python 3.12 和 Lean 4.29.0，复用 Mathlib 构建缓存。

| 项目 | 结果 |
|---|---|
| Pass 1–7 smoke、翻译器测试 | 7 轮 smoke 无失败，15 个测试脚本通过，含 10 组受检算术测试与 19 组复审回归 |
| 生成对照 | 68 个 Corpus 根逐字节一致，17 个生成器通过，精化边界、运行时隔离及公开声明核对通过 |
| 受检表达式 | 31 个生成的 Lean 检查通过，含短路、条件分支、取负、复合赋值和除法取余 |
| Lean | 默认构建 3634 个任务，扩展构建 3709 个任务。三份审计分别为 397、45、212 条，只依赖三条标准公理 |
| 原生与 B2B | UBSan 下 Hensel 63/63、重组 399/399，含 2048 组固定种子精度比较。9 个 Lean 执行程序与 EDF 故障反例通过。跨语言 3310/3310，含 247 组精度向量 |

## 未覆盖范围

对同一批 AST 复跑基线，Pass 1 的 3 项警告和 Pass 5 的 24 个 uint64 到 Nat 映射缺口报告均与本轮逐字节一致。新生成路径以外的算术、循环、数组与跨函数条件仍需迁移。站点核对和快照也无法单独证明前端语义保持。EDF 终止性与乘法 Provider 的空真问题另行处理。可信范围更新在 `Refinement/README.md` 和设计目录的 blueprint、ub-catalog、tech-debt 中。

## 度量

- 实现与本地测试约 17 分钟。Lean 编译修正两轮，分别处理位宽展开和 Int32 不等式的类型推断。并行预编译曾缺少中间产物，随后统一构建通过。
- Lean 文件新增 199 行、删除 27 行，包含生成物及 B2B 注册表。C++ 生产代码对应 8 行辅助函数和 1 行平台断言，修改 2 行。
- 放弃全局上提检查与正则提取精度运算。前者会拒绝未执行分支，后者不能保证中间算术受到检查。
