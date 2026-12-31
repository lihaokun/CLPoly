# 2026-12-23　复现并修复 Clang 18 下的两处构造解析差异

PR #28 的 `9322f6aa` 在 Ubuntu 上未能复现无平方分解的末尾返回。用 Ubuntu 24.04、Clang 18.1.3 和 libstdc++ 重新提取 66 个 AST 目标，还发现诊断语料使用随机设备初始化引擎时有额外的整数拓宽。

- 在 `proof/cpp2lean_v2/passes/pass1_parse.py` 比较 vector 构造函数的引用参数时，补全嵌套的未限定 vector 和 pair。来源与目标的类型仍须一致，显式的其他命名空间不会被改写。
- 在同一文件只消去 `std::mt19937` 从 `std::random_device::operator()` 接收的隐式 UInt32 到 UInt64 拓宽。保持原有确定性诊断模型，不对真实随机源作等价性声明。
- 在 `proof/cpp2lean_v2/tests/test_pass8_review.py` 增加跨平台签名、元素类型不匹配、显式转换和其他引擎等回归。设计说明见 `docs/fixes/cpp2lean-fix-review-contracts.md`。

## 验证

macOS 与 Ubuntu 上的 38 个复审测试均通过。使用 Ubuntu 新提取的 AST 逐字节复现了 `Corpus.lean` 的 68 个入口。未修改生成文件或放宽检查。

## 度量

- 耗时约 10 分钟，包含 Linux 复现和回归。
- 两轮 Python 修复与复测，Lean 编译修复迭代 0 轮。
- Lean 和 C++ 的修改量均为 0 行。
- 放弃在 Pass 8 统一剥离随机数转换的方案。到该阶段接收者已经映射到同一个 `Rng` 类型，无法再区分随机设备与其他引擎。
