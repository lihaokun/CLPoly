# EDF 理想随机接口执行验收

日期：2026-12-03

在不改翻译器的情况下，给现有 Strict EDF 注入可重放的有界取样流。测试沿用 B2B 的底层运算和重试轨迹构造，直接运行 Strict 入口，不另写 EDF 循环，也不为这个有限样例新增终止公理。运行器保留原有 B2B 中擦除证明的做法；这不是对任意随机流的终止性证明。

在 F₅ 上让顶层依次走零多项式重试、无效分裂重试、有效分裂，再让左右子问题分别消费不同的样本。核对有序因子和剩余的哨兵值；若右支复用左支之前的状态，因子顺序及剩余流均不符。已有 Strict→L2 定理保持不变；本次未建立 Pass 8 随机调用和 Strict 取样的对应关系。

涉及文件：[B2B/EDFRuntime.lean](../../proof/lean/B2B/EDFRuntime.lean)、[B2B/StrictRuntime.lean](../../proof/lean/B2B/StrictRuntime.lean)、[B2B/TestEDFIdealRandom.lean](../../proof/lean/B2B/TestEDFIdealRandom.lean)。从 `proof/lean` 执行 `lake env lean --run B2B/TestEDFIdealRandom.lean`。

## 度量

- 耗时：约半小时（含检查接口与回归验证）。
- 迭代：一次编译修复，之后一次增强取样用例。
- Lean 新增 111 行、删除 37 行；既有执行模型及 L2 证明无改动。
- C++ 改动：0 行；本阶段不新增 C++ 对应证明。
- 放弃的方案：直接修改翻译器，留到确定生成接口后再做。
