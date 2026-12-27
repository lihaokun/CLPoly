# 2026-12-27 单变量精化第三轮复审

从 PR #28 的 `2ea2a05f` 开始，按[修复方案](../fixes/cpp2lean-fix-round3.md)处理四项合入前反馈。

## 改动和理由

- 整数分解入口将就绪性限制在实际选中的合格候选上。把成功精化与异常轨迹合成 `concreteFactorSquarefree_correct_or_exit`。用首个候选已不可约的二次多项式验证公开定理，再单独给出一个两因子 Hensel 就绪见证。
- DDF 与 Yun 工作区携带布局保持证据，按阈值要求 HGCD 工作区。为模 7 的非零输入分别构造两条物理路径。删除未使用的 DDFRawProviders。
- 用基线代码在 UBSan 下复现三处有符号溢出。修复原生次数相加和稠密长度，Lean 侧检查相消前的乘积贡献，并统一截断除法和 Mignotte 次数边界。
- 恢复循环测试、复合赋值和断言中的检查，区分短路条件和实际求值。新增 119 条 Pass 5 记录及对应 MIR 记录。检查算术位置的归属、编号、操作数和类型，锁定关键证明根。翻译器拒绝未支持的写回、机器移位、弹出和窄化。MTSHL 对 groups 的遍历只读，使用 const 引用避免不必要的写回。

## 验证

- macOS 本地构建 3,724 个 Lake 任务，复用了依赖缓存。三份审计分别为 461、53、215 条，均仅依赖标准三公理。公理检查脚本 5 组测试通过。
- Pass 1 的 66 个扫描对象有 3 个警告，涉及异常和 libc++ 位引用。Pass 2 至 7 均为 68/68，Pass 5 无残余缺口。17 个生成器通过校验，68 个入口的 Corpus 逐字节一致。翻译边界、算术清单和测试运行时隔离检查通过。
- 原生测试 27 个文件通过。UBSan 下 Hensel、重组与有限域分解分别通过 81、399、245 项。13 个 B2B 模型测试、故障退出检查、3,310 组对拍、24,576 组算术差分和 247 组精度向量通过。

## 主要文件

- 原生层涉及 `clpoly/{dense_upoly_zp,upolynomial,polynomial_factorize_wang}.hh`、`test/test_hensel.cc` 及两个 CI 工作流。
- 翻译器涉及 `ir_types.py`、Pass 1、5、6、8、9，`tests/check_ub_inventory.py`、EDF、平方自由和 Hensel 生成器、回归测试及对应清单。
- Lean 侧涉及 `Impl/Strict{GCDHGCD,PolynomialGCD}Refinement`、`Pipeline/L1`、`Refinement/{DDF,SquarefreeZp,FactorZZ,VanHoeijFactorZZ,VanHoeijRetryHensel,IntegerEntrySafety,IntegerEntryWitness,ProviderWitness,Recombine,Generated,FinalAxiomAudit}`、`Hensel/{Step,Tree,Normalize,Entry}`、`CheckedBinomial`、生成模块、审计脚本和 `B2B/TestPass8Properties`。

## 度量

- 耗时约 0.65 小时，含调研、复现、证明、调试和本地验证。
- 可从构建日志核对的整体验证有 3 轮，包括一次 Hensel 命名空间修正和两次全量构建。另有局部 Lean 试编译，未逐次计数。
- Lean 增加 720 行、删除 170 行，含生成代码和测试。
- C++ 头文件增加 12 行、删除 3 行，回归用例增加 26 行。
- 放弃仅凭单因子早退说明一般 Hensel 前提可满足的方案，另行验证两因子实例。未采用按函数豁免计数器的方案，额外算术必须独立核对。
