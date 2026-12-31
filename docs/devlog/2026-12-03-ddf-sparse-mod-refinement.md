# DDF 五参 sparse 取模的精化桥

- 从 `research/cav-2027-assessment` 的 `f84a7afe` 创建
  `fix/ddf-sparse-mod-refinement`，处理 [issue #1](https://github.com/Godalin/CLPoly/issues/1)
  的五参取模义务，不开展全库核查。
- Clang AST 确认 DDF 取模和 Zp 扩展 GCD 引用同一个五参
  `pair_vec_div` 实例。复用 Hensel 的 fresh-output sparse VHC 执行和
  商余式证明；数学余式唯一性与规范表示唯一性给出相同的输出数组。
- 保留 dense 执行和原先的 workspace 前提。桥接定理显式引用 DDF 的实际
  `mod` 字段；幂模内的取模复用同一 dense 操作。未改变 C++、生成器、
  DDF 外壳或 provider，也不把源码绑定核查当作二进制验证。
- 涉及 [修正方案](../fixes/ddf-fix-sparse-mod-refinement.md)、
  [DDFMod.lean](../../proof/lean/CLPoly/Refinement/DDFMod.lean)、
  [默认构建入口](../../proof/lean/CLPoly.lean)、
  [公理审计](../../proof/lean/CLPoly/Refinement/FinalAxiomAudit.lean) 和
  [精化说明](../../proof/lean/CLPoly/Refinement/README.md)。
- 定向构建、Clang 调用绑定检查、strict 边界与 B2B runtime 隔离检查均通过。
  默认目标与最终公理审计目标构建成功；审计检查器确认 343 条定理
  （含 3 条新增定理）只依赖
  `propext`、`Classical.choice` 和 `Quot.sound`。

## 度量

- 耗时：约 10 分钟（含源码核查、证明草稿、形式化和验证）。
- 迭代：核心桥接、实际字段绑定两轮编译，未发生 tactic 修复循环。
- Lean 新增：100 行（桥接、构建入口和公理审计）；C++ 修改：0 行。
