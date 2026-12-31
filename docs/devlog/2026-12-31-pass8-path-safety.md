# 2026-12-31 单项式移位边界与 Pass 8 路径证明

## 动机和变更

PR #28 在 `e64e5d95` 合入。原来的 `20843469` 建立在旧翻译结果上，直接合并会把已经替换的实现带回。本次仅移植证明和复核机制，保留当前生成代码与已有精化定理。

扩大 Clang UBSan 覆盖后，整数分解在旧版 `clpoly/monomial_order.hh` 第 461 行报告 64 位移位。单变量 lex 改成直接复制。多变量掩码由低位全一的字段左移得到，避免中间计算 $1\ll 64$。统一按实际字段数检查容量，区分乘法和需要预留借位位的除法，无法编码时退回原非压缩算法。单变量 grlex 的借位掩码也按一个字段计算。

路径设计见 [复核说明](../fixes/pass8-postmerge-safety.md)。迁移的 74 条公开定理中有 11 条类型随生成器及其调用接口调整。DDF 以真实循环返回值为索引，选素数保留每轮候选的 RNG，HGCD 递归沿父调用的工作区条件传递。另补一个字段移位量上界引理。CI 对公开定理检查完整类型和公理依赖，另外锁定路径定义和相应生成文件的摘要。路径与源码仍需人工核对。

## 验证

- 原生脚本通过全部 27 个程序。Clang UBSan 六个程序合计 1,085 项断言通过，包括两个整数分解程序。
- B2B 的 13 个 Lean 测试程序及故障模式探针通过，C++ 与 Lean 对照通过 3,310 条向量。
- 公开定理的 75 个类型标注通过。路径清单、定理覆盖、隐藏前提和新公理共 4 个回归测试通过。

## 文件

- `clpoly/monomial_order.hh`、`test/test_monomial.cc`、`.github/workflows/{ci,lean-proofs}.yml`。
- `proof/lean/CLPoly/Refinement/` 下的 `Pass8{Packing,Requirements,RequirementTypes}.lean`、`Pass8{DDF,SQF,FactorZp,Selection,Candidate,Hensel,Lift,FactorZZ,Word,Divrem,HGCD,GCD}Path.lean` 和 `FinalAxiomAudit.lean`。
- `proof/lean/scripts/{check_axiom_audit.py,test_pass8_audit.py,pass8_paths.sha256}`、`docs/fixes/pass8-postmerge-safety.md` 和本日志。

## 度量

- 从调研到单文件验证及对照测试约 19 分钟，另有全量构建、审计与 CI 等待时间。
- 22 轮单文件或分组 Lean 编译命令，合计 32 次模块编译尝试，含依赖路径调试。完整 Lake 构建另计。
- 新增 Lean 证明、谓词与类型清单 2,881 行，含从旧分支移植的内容。另加审计文件 78 行。
- C++ 头文件增加 39 行、删除 21 行，测试增加 54 行。路径证明复用已有模型，未重新计量原 C++ 分解实现。
- 放弃直接合并旧分支和对旧纯返回值取投影的写法。新版接口带有依赖参数与显式故障，证明需区分分支并传递实际结果。
