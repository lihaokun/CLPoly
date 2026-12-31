# cpp2lean 第二轮复审第一项 P0 验收

基线为 896bb3cd，独立分支为 fix/cpp2lean-ub-compensation。[设计、复现和证明草稿](../fixes/cpp2lean-fix-ub-compensation.md)保留各阶段决策，本文汇总本机验证。此次只处理翻译器 UB 补偿，未改上游 PR 或旧证明分支。

## 执行与证明

- Pass 5 记录受支持的 Clang 内建有符号计算，Pass 6 和 7 保存站点，Pass 8 在原分支、循环条件、回边和跨调用位置绑定结果。缺类型、缺站点、不支持的带值自增等情况拒绝生成。最终 Lean 禁止残余条件标记或条件注释。
- [CheckedArithmetic](../../proof/lean/CLPoly/Refinement/CheckedArithmetic.lean) 对两种位宽的窄化和六种运算给出全输入规格。窄化越界必须报错，零除和最小值除以负一分别返回不同错误。取余同样排除后者。证明不需要分解入口的运行假设。
- [SelectPrime](../../proof/lean/CLPoly/Refinement/SelectPrime.lean) 在任意素数和随机状态下证明候选调用返回 skip 或 factored，原有因子正确性从这个结论导出。[IntegerEntrySafety](../../proof/lean/CLPoly/Refinement/IntegerEntrySafety.lean) 在重试成功的条件下证明整数入口成功或给出从真实初始状态到素数枚举异常的完整尝试轨迹。因子数上界来自首一不可约因子的次数和。未把最终成功当前提。
- 公开整数精化仍表述成功时的正确性。新结果另需正首项、精度可达和相应的提升运行条件。有限域入口在原假设下给出成功运行。两者都保留已有 EDF 与工作区提供者的可满足性问题，不能声称对所有原生输入无条件成立。诊断聚合允许部分递归和故障返回。外部稀疏运算、Clang 类型映射和表示变换的边界见 [README](../../proof/lean/CLPoly/Refinement/README.md)。

## 覆盖与复现

| 翻译路径 | 根或实例 | 独立 MIR 条件 |
|---|---:|---:|
| 诊断 Corpus | 68 | 另列 807 条内联前的参考记录 |
| 有限域和选素数 | 13 | 27，含幂模 2 条 |
| Hensel | 15 | 89 |
| van Hoeij 主流程 | 8 | 11 |
| 重组辅助函数 | 12 | 140 |
| 稠密字运算 | 7 | 11 |

独立路径的 55 个根中，39 个产生 278 条条件。重组的 12 个 CFG 模板包括 LLL 中两个 lambda 的嵌套循环。除数比较使用真实类型的零。228 条有符号运算按路径计数，166 条 raw、10 条 checked、6 条 proved-step、46 条 proved。条件数和运算数有交叠，不能相加或当作独立 C++ 表达式数量。原分支 114 处访问和 25 个命题的迁移对照见修正方案第 30 节。保留旧的声明摘要检查思路，放弃从注释重建待证谓词。

从 proof/cpp2lean_v2 运行以下命令。其余各阶段命令见 [.github/workflows](../../.github/workflows)。

```sh
python3 scripts/survey_ast.py --strict --refresh
python3 tests/check_corpus_reproducible.py
python3 tests/check_ub_inventory.py
python3 tests/test_ub_inventory.py
python3 tests/test_pass8_review.py
for t in tests/build_pass8_vanhoeij_pipeline.py tests/build_strict_*.py; do
  python3 "$t" --check || exit 1
done
(cd ../lean && lake build CLPoly.Generated.Corpus CLPoly.Refinement.FinalAxiomAudit)
python3 tests/differential_arithmetic.py
```

## 验证结果

- macOS 本地重新提取 AST，Pass 1–8 全量烟测 68/68，零占位。Corpus 逐字一致，17 个生成器和 19 个 Python 测试文件通过。最后一次修改清单后单独重跑 12 组清单测试、全量清单和三项边界检查。测试含删除、复制、改写、移动条件、去掉计算标签与登记、修改调用方保护及未知访问。
- 两条发射路径对任意精度整数参考实现共 24,576 次比较全部通过。每种位宽用 32 个边界或固定种子值作笛卡尔积。另有 31 个标量和 33 个控制流与运行时断言。临时拼接受检定义与证明，原版编译通过，恢复 Int32 加法回绕或去除 Int64 取余特殊分支均被 Lean 拒绝。
- 默认与扩展构建完成 3637、3718 个任务。三份公理清单分别通过 440、53、215 项，允许依赖仅为 Classical.choice、propext、Quot.sound。各清单有重叠。首次并发复核时重编移除了 FactorZZ 的旧对象，完成重编后重新执行了整套构建与审计。13 个 Lean 执行文件和 EDF 故障退出负例通过。
- Clang UBSan 强制重编两个原生测试，Hensel 76/76，重组 399/399。既有 variable.hh 连续比较警告仍在。B2B 3310/3310，精度向量复现 247 组。工作流加入差分测试，保留原触发分支。尚未在 GitHub Linux CI 验证此分支。
- C++ 行为变化包括在精度乘二前拒绝极小负数，EDF 非正次数跳过抽样。内部统计字段 retained_rows 使用 size_t，依赖该布局的目标需重新编译。

## 度量

约 21:28–21:50，含与上一批并行的模板复核。算术证明 2 轮，候选证明 1 轮，入口证明 3 次有效编译和 1 次依赖重编期间的失败尝试。4 个 Lean 文件增加 458 行、删除 40 行，其中生成 Lean 增删均为 0 行。重组中间模板 12 个共 842 行。对应 polynomial_factorize_univar.hh 的 1545–1627 行选素数（83 行）、1647–1717 行重试和整数控制器（71 行）。通用运算规格跨头文件使用，无单一 C++ 函数与之逐行对应。本批没有修改 C++。
