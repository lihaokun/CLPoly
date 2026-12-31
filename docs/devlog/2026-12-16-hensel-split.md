# PR #28 W8 拆分 Hensel 精化证明

## 目标和依赖

审核指出，修改一处入口证明也要重新编译 15,002 行的 Hensel.lean。保留 `import CLPoly.Refinement.Hensel` 和 `Refinement.StrictHensel` 命名空间，把证明按依赖分为十个模块。[依赖表](../../proof/lean/CLPoly/Refinement/README.md#hensel-proof-dependencies)列出了每个模块的职责。

- Basic 收纳模解释、节点和数组不变量。ModularDivision、Step 和 Lift 依次给出整数模除法、单步提升和递归提升及提取证明。Normalize 也依赖 Step，可与 Lift 分开编译。
- DivmodVHC 给出素域五参数除法契约。EEA 和 Tree 在这条分支上证明扩展欧几里得算法及树节点构造。DDFMod 直接导入 DDF 和 DivmodVHC，避免经由整个 Hensel 导入除法证明。
- TreeBuild 汇合两条分支，证明建树证书与提升结果的关系。Entry 组合建树、提升、提取和归一化。原有 Pass 9 包装继续导入兼容入口。

首次拆分时，树的物理首项证书引用了递归提升的私有数组引理。把按下标写回和不相交子树的证书放回 Lift，将建树语义证书到物理证书的转换移到 TreeBuild。Normalize 显式导入 DDFSubtractX 中的规范化引理。这些调整都保留了私有声明的可见范围。

## 验证

- 对照原文件，按空行分出的 506 个声明和证明块逐块完全一致，包括 14,467 个非空行。导入和命名空间单独核对。
- 用 Lean 读取原模块的 olean，并在导入新入口后的环境中逐名查找 835 个非私有、非内部声明（含 Lean 自动生成的辅助声明）。其中 822 个类型表达式直接相等，另 13 个在按来源模块对应私有名称后通过类型核对。
- 严格边界脚本改为递归扫描 Refinement。向十个子模块的内存副本各添加一条被禁止的 Corpus 导入，十处均被检出。未修改的文件通过严格边界、B2B 隔离和公开入口检查。
- 默认构建和含 Pipeline/L1 的扩展构建分别通过 3632 和 3708 个作业。FinalAxiomAudit、VanHoeijRetryAudit、VanHoeijSeparationAudit 分别复核 397、40 和 212 个定理，均只依赖 propext、Classical.choice、Quot.sound。
- 在 proof/lean 下运行 `lake build CLPoly.Refinement.Hensel`。单独检查一个模块可以使用 `lake build CLPoly.Refinement.Hensel.Lift`。

## 度量

- 拆分、依赖修正和验证合计约 0.5 小时。时间以本地 Lean 4.29 实测为准，复用上游依赖。拆分前使用 `lake env lean` 输出 olean、ilean 和 C 文件，实测 341.36 秒。拆分后用 Lake 重建十个子模块和兼容入口，实测 317.44 秒。最慢的 Step 用时 248 秒。两次都只重建 Hensel 部分，不包含 Mathlib 全量冷构建。编译器执行期间机器负载有变化，不能用单次数据推断稳定的加速比例。
- 单独撤下 Entry 和兼容入口的构建记录，两次重建分别用时 68.76 和 13.63 秒。第一次有其他检查同时运行，第二次在审计结束后单独运行。两次日志均确认其余九个子模块复用了缓存。
- 两轮依赖修正，第三轮通过聚合入口构建。Lean 源码相对拆分前增加 15,082 行，删除 15,001 行，净增 81 行（含文件头和导入）。没有改动 C++ 实现或数学陈述。
- 放弃按原文件顺序直接切成串行依赖的方案。提取共享定义可以让建树和提升分别编译，避免把共享私有引理改成公开接口。

## 涉及文件

- proof/lean/CLPoly/Refinement 下的 Hensel.lean、Hensel 目录、DDFMod.lean 和 README.md。
- proof/cpp2lean_v2/tests/check_strict_refinement_boundary.py。
- 两篇 2026-12-03 Hensel 入口开发记录、同日精化对齐报告和 2026-12-16 PR 复核记录中的链接。
