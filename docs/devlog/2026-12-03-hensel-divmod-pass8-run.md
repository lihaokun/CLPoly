# Hensel 模长除：Pass 8 与 Strict 的有限运行对应

[生成器](../../proof/cpp2lean_v2/tests/build_strict_hensel.py)把原 Pass 8 的归并回边、外层回边及嵌套调用开放为延续，生成[可用于证明的一步语义](../../proof/lean/CLPoly/Generated/Pass8HenselDivmod.lean)。索引、分支和实际回边参数仍来自 Pass 8；没有重写生产执行路径，Strict 执行文件逐字不变。

[运行对应证明](../../proof/lean/CLPoly/Refinement/HenselPass8Divmod.lean)先将 Pass 8 的有符号索引转换到 Strict 的自然数索引，证明每个归并分支的更新相同，再对已有 Strict 轨迹归纳，构造原外层的有限运行。证明了源有限运行的唯一性，因此在规范稀疏输入、机器可表示长度和原有断言成立的域上，两个入口返回同一商数组和余式数组。未声称在断言失败或超出源表示域时也等价，也没有新设燃料上限。

当前 C++ 的 Clang 输出能重现新增生成文件。C++、原 Pass 8 partial 和现有 Strict 对同一组三个样例返回相同商余式，覆盖多轮归并、被除式次数偏低和空被除式，且源调用以非空商余数组起步。公开精化汇总构建和新增定理的公理审计通过。

## 度量

- 耗时：约 0.5 小时（含调研、生成、证明和验证）。
- 迭代：约 5 轮局部构建与修正。
- Lean 新增行数：约 560 行（含生成的原始 CFG 语义）。
- 对应 C++：模长除入口及内外两层循环，不含单步提升调用者。
- 放弃的方案：直接展开 Lean 的 opaque partial 入口；改用同一生成主体的有限运行关系。
