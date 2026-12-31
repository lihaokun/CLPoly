# PR #28 第三阶段 · 两个精度循环的有符号自增

2026-12-22，基线 `42ba4456`，分支 `fix/cpp2lean-ub-compensation`。动机、边界和自然语言证明见[修正方案第六节](../fixes/cpp2lean-fix-ub-compensation.md)。范围限于 Hensel 指定精度和 van Hoeij 完整精度两个计数器。

## 变更

- `proof/cpp2lean_v2/class_map.py` 和 `passes/pass5_operator_resolve.py` 登记循环与计数器，对照 Clang 的运算类型和前缀自增变量，给展开的加法标记所属循环、操作、序号和位宽。旧路径给常量 1 标 Int64 再在输出阶段改写，两个新站点在 Pass 5 即使用正确的 Int32。
- `passes/pass8_counters.py` 按 MIR 跳转遍历分支，核对计数器、步长、乘数、回边参数、返回值和异常位置。`passes/pass8_codegen.py` 直接生成可证明终止的 Hensel 循环，拒绝将完整精度定义交给旧纯表达式输出。
- `tests/build_pass8_corpus.py`、`build_strict_hensel.py`、`build_pass8_vanhoeij_pipeline.py` 和 `build_strict_vanhoeij_heuristic.py` 复用受检路径。Hensel 的 Strict 与 Pipeline 使用相同的循环定义。完整精度的两条路径都从当前 C++ 经 MIR 生成，移除了正则提取和手写自增。两份定义共享翻译器，等式证明本身不足以核对前端。
- `proof/lean/CLPoly/CheckedInt.lean` 的 `increment32` 要求计数器不是最大值，返回值携带整数结果恰好加一的证明。Hensel 使用实际的严格上界，完整精度使用溢出异常分支的否定。生成文件为 `Generated/{Corpus,StrictHensel,StrictVanHoeijHeuristic,Pass8VanHoeijPipeline}.lean`。
- `Refinement/Hensel/Normalize.lean` 以返回值的证明说明递归距离恰好少一。`Refinement/VanHoeijHeuristicLoop.lean` 匹配保留类型转换的源初值及依赖条件分支。`VanHoeijRetryAudit.lean` 新增四条审计。公开定理没有增加前提。
- `tests/check_ub_inventory.py`、`fixtures/{ub-sites.txt,hensel_pipeline.pass8,vanhoeij_pipeline.pass8}`、`Refinement/README.md` 与设计目录下的 blueprint、ub-catalog、tech-debt 同步更新。216 条有符号运算记录中，5 条经受检算术执行，3 条由分支证明自增安全，208 条仍待迁移。Hensel 在两条翻译路径各计一次。

## 测试

- `tests/mutate_header.py`、`test_powmod_mir.py`、`test_precision_counters.py` 和 `.github/workflows/cpp2lean-v2.yml`。临时头文件将步长改为 2、重复自增、放宽 Hensel 入口或反转异常守卫，均被拒绝。另覆盖丢失站点、换操作数、错误回边、初值漂移和绕过受检生成器。
- `proof/lean/B2B/TestPrecisionCounters.lean` 直接从边界状态调用两个生成的完整精度循环，覆盖最大值不继续时返回、需要继续时溢出、最后一步和最小值。对 4 个底数、33 个指数的幂与幂减一，分别调用两个生成入口。Hensel 覆盖 4 组带符号边界和 32 个正精度。另在临时 Lean 文件强行证明最大值可自增、以非严格上界提供严格上界证据，均编译失败。
- `test/test_hensel.cc` 增加 264 组幂边界、1024 组固定种子随机除法对照和 17 组指定精度提升。UBSan 下 Hensel 66/66、重组 399/399。沿用现有构建参数和缓存，编译器仍提示 `variable.hh` 中链式比较的既有警告。
- 最终在 macOS、Apple Clang 21、Python 3.12、Lean 4.29.0 上刷新 AST 后，18 个 Python 测试脚本、68 根 Corpus 逐字节核对、17 个生成器、清单、边界和隔离检查、公开声明核对及 31 个受检表达式均通过。跨语言 B2B 3310/3310。
- Lean 构建复用缓存，默认 3634 个任务，扩展 3709 个任务。三份审计 397、49、212 条，只依赖标准三公理。10 个 Lean 执行程序和 EDF 故障负例通过。未运行远端 Linux CI，工作流的触发分支未改动。

## 度量

- 耗时约 29 分钟，含编译、测试和排队。Lean 证明调整两轮。首轮修正完整精度的初值转换和 Hensel 递归调用中的后继表达式。第二轮用已证明的距离等式显式消解终止性目标，避免依赖自动展开。高负载期间错开部分编译任务，耗时不宜作性能基准。
- Lean 文件新增 116 行、删除 51 行，含生成物和测试。对应 `clpoly/polynomial_factorize_univar.hh` 第 585–588、644–657 行共 18 行。未修改 C++ 生产代码。
- 放弃在入口统一添加 `counter < INT_MAX`。当循环停止时最大值合法，须等到实际自增的分支再要求证明。此次未迁移其他有符号运算、数组访问、无符号转换或跨函数安全条件。旧安全性分支未合并，EDF 和工作区的可满足性问题仍待处理。
