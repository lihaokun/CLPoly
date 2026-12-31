# PR #28 复核与再生成

## 范围

在 32f7bd48 上复核送审反馈。先恢复 Linux 生成检查和公理审计，再处理翻译器、回归测试和公开契约。C1、C3、C4 采用的[证明方案和实现说明](../fixes/pass8-pr28-refinement.md)列出了等式的适用范围。

## 生成与验收

- 在 Ubuntu 24.04 和 macOS 上强制刷新 66 份 AST。单变量生成器使用同一批 Strict 产物。Hensel 的阶段与辅助循环在一次生成中共用实时 AST。所有经该路径处理的函数都核对断言来源文件和完整列表。
- 纠正断言、向量构造和种子类型的跨平台差异。排序在 Call 节点处理。可选引用输出保留 C++ 名称，按真实指针参数回写。Hensel 聚合按头文件字段名映射。区间转换携带正上界要求。无条件 while 和 for 的值返回使用相同的控制流规则。
- 对 DDF 所有声明做敏感调用行的多重集检查。任何增加、重复、丢失或替换的敏感行均导致失败。
- C2 从当前 AST 重新生成完整的 [Corpus.lean](../../proof/lean/CLPoly/Generated/Corpus.lean)。两平台共用同一份文件，按字节核对并单独编译。构造函数的拷贝识别核对源和目标类型，兼容嵌套模板中省略命名空间的拼法。引用的 const 判断区分只读键和只读键值对。临时变量在每个函数中单独编号。
- C5 在构造半开区间前检查 $0 < p$。Strict EDF 在零上界时返回 arithmeticDomain，非正次数也必须通过该检查。测试覆盖次数 −1、0、1 和 10，另核对有效上界下的空结果和引擎状态。
- 数组越界使用逻辑区域号和访问偏移。Hensel 中节点或输入为区域 0，因子为 1。重组中 0–6 分别为矩阵、行、变换矩阵、变换行、Gram–Schmidt 系数矩阵、系数行与范数。7–20 依次为 groups、lifted、active、consumed、activeLifted、right、sourceM、targetM、sourceU、targetU、classes、result、candidate、fStar。
- EDF 对拍发生执行故障时退出测试驱动，不再用原状态重试。测试驱动的行为与 Lean 内核证明隔离。

## 公开契约和执行路径

- C1 在 Pass8Dispatch 中分别证明稠密 GCD 返回值、Yun 最终输出以及四参除法商与 Pass 8 稀疏数组相等。工作区的有效性仍是两条物理 GCD 等式的前提。Yun 的初始商和循环内两个商都用四参除法等式改写。
- C3 去掉 FactorZp、SQF 和 EDF 的通用物理工作区参数。SQF 直接用稀疏结果建立初始不变量。按候选素数提供的算术配置和 Hensel 乘法工作区仍保留。W3 将 DDF 绑定到生成入口，选素数和 FactorZp 共用 makeMonic，Pipeline/L1 直接暴露建树和提升的 Pass 8 端点。
- C4 的起始精度执行 Pass 8 Mignotte 界。每轮重试执行 liftBody。VanHoeijPass8Support 提供可擦除的证明，包含矩阵构造、计数转换、首项、非负精度及重试度量。VanHoeijPass8Total 在原有表示范围及运行就绪前提下证明生成入口一定成功并给出正确因子。CLD、LLL 和分区检查仍调用 Strict 模板。
- B2B 的 FactorZp、整数分解、精度、重组与重试入口改为调用相应的 Pass 8 绑定。另用四个素数检查稠密 GCD 和 Yun 的具体输出，覆盖交换输入、相同输入、特征 2 下的重根及空被除式。

## 度量

- 最终公理审计从 366 条扩展到 397 条。重试审计 40 条，分离审计 212 条。三份审计均仅依赖标准三公理。默认构建和包含 Pipeline/L1 的扩展构建均通过，未发现 sorry 警告。额外检查公开定理清单，漏项直接失败。
- Hensel 原生回归从 45 项扩展到 52 项，另有三条编译期中点检查。
- 新增 19 组翻译与变异测试，更新 21 项 Pass 8 基础和控制流单测，另有 1052 次求导差分和 1024 次有界采样状态对比。9 个 B2B 测试程序通过，仓库 vectors 目录 3263 组对拍全部一致。单独注入 EDF 算术域错误，确认驱动报告故障并以状态码 1 退出。
- 原生 C++ 全套 27 个测试文件通过。macOS 和 Ubuntu 24.04 ARM64（Clang 18.1.3）各通过 9 个生成器检查和 3 个边界检查。Linux 在空缓存下重新提取 AST。GitHub 托管的 x86_64 作业仍需在推送后执行。
- 首轮修订与验证约 0.6 小时。后续等式、接口和重试证明分三阶段验证，其中 van Hoeij 辅助证明经过两轮编译修正，重试入口经过一轮依赖等式改写修正。相对 32f7bd48，Lean 源码增加 2109 行、删除 2266 行（含重新生成的 Corpus），C++ 头文件增加 9 行、删除 2 行，原生测试增加 17 行。
- 放弃历史文件哈希、分平台快照和差分文件。它们无法发现历史产物与当前生成器的偏离。完整再生成与编译复核约 0.4 小时，经过三轮主要修正，分别处理混合递归块、指针及异常出口、跨平台绑定类型。6562 行聚合文件包含 339 个翻译声明，其中 322 个仍使用 partial def。
- W8 的 Hensel 拆分见[模块依赖、接口检查与构建度量](2026-12-16-hensel-split.md)。

## 涉及文件

- .github/workflows 下的 cpp2lean-v2.yml 与 lean-proofs.yml。
- clpoly/polynomial_factorize_univar.hh 和 test/test_hensel.cc。
- proof/cpp2lean_v2 下的 class_map.py、Pass 1、2b、4、5、6、7、8、9，以及 tests 下的生成器、快照与检查脚本。
- proof/lean 下的 Generated、Refinement、B2B 与 scripts/check_axiom_audit.py。
- 两篇 12 月 4 日开发日志、DDF 修正记录和本次证明草稿。
