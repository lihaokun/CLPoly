# 从 Pass 8 直接接入 SQF 重数循环

- Strict SQF 现在复用 Pass 8 对第一个重数复制循环的 MIR lowering 和
  Lean emitter。删掉原先在 strict 生成脚本里另写的递归实现；入口仍返回
  结果数组，新增的非递归包装只投影 Pass 8 的三元组。
- 直接修改原有精化引理的证明，使其展开实际生成的循环。关键一步是证明
  将刚读出的元素写回同一位置不改变源数组；拆除控制流标签后，证明直接
  接回已有的重数和 SQF 数学定理，不依赖旧 strict 循环。
- 将原样的 AST→MIR 步骤提成可共享函数，避免 SQF 检查为了这一段循环
  重新生成整个 corpus 或依赖无关 C++ 实例。重跑的 Pass 8 输出和迁移前
  的实验输出逐字节相同；Strict 中接入的循环声明与 Pass 8 声明也逐字节相同。
- 涉及 [Pass 8 驱动](../../proof/cpp2lean_v2/tests/build_pass8_corpus.py)、
  [Strict SQF 生成脚本](../../proof/cpp2lean_v2/tests/build_strict_squarefree.py)、
  [生成模型](../../proof/lean/CLPoly/Generated/StrictSquarefreeZp.lean) 和
  [SQF 精化](../../proof/lean/CLPoly/Refinement/SquarefreeZpEntry.lean)。
- Strict SQF 生成一致性、公开生成定理一致性、strict 边界及 B2B runtime
  隔离检查均通过；新提取的 SQF Clang AST 也产生同一循环。SQF 和有限域
  顶层精化模块已重新构建，其定理与迁移引理的定向公理审计仅有标准公理。

## 度量

- 范围：一类重数复制循环及其精化；未迁移完整 SQF、DDF、EDF 或 ZZ 重组。
- 耗时：约 10 分钟（含编译和下游验证）；SQF 证明首轮构建通过。
- C++ 改动：0 行；Lean 修改只涉及生成的循环、结果投影和原有对应引理。
