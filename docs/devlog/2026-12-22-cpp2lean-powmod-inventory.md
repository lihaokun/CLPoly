# PR #28 第二阶段 · 幂模生成和未迁移条件清单

2026-12-22，基线 `f37198b6`。对应复审 C3、第一项 P0 的回归检查及 C5 的部分提取问题。依据[修正方案第五节与自然语言证明](../fixes/cpp2lean-fix-ub-compensation.md)。

## 幂模

先前 `emit_mirfunc` 用固定文本覆盖了已生成的幂模循环。现在 `proof/cpp2lean_v2/passes/pass8_codegen.py` 沿实际 CFG 读取入口、退出、两组分支和汇合、尾递归。两个 phi 按实际前驱选择输入。入口正性在递归处可见，原来的终止性引理仍然适用。仅支持当前二分结构，变化超出支持范围会报错。

两条 `UB-1` 必须各自绑定到同一块的实际除数。将该值放入 Lean 非零子类型，使用其投影求余或相除。生成物为 `proof/lean/CLPoly/Generated/{Corpus,StrictDDF}.lean`。DDF 直接执行，EDF 的 `strictEDFRawOps` 通过 `strictPowmodIR` 使用同一定义。精化定理和递归量保持不变。

`tests/test_powmod_mir.py` 编译临时目录中的变异头文件，并核对 Clang 实际读取的路径。除三被拒绝，改变乘数会改变输出。删除或错配非零条件、破坏 phi、改动递归参数也会被检测。`proof/lean/B2B/TestPass8Dispatch.lean` 用 $x^2=3$ 在 $\mathbb F_7[x]/(x^2-3)$ 中独立核对 67 个指数及一个空模错误。其中 $3^6=1$，仅需计算 $3^{\lfloor e/2\rfloor\bmod 6}x^{e\bmod 2}$。

## 清单与复核

`passes/pass5_operator_resolve.py` 共享 Clang 内建计算节点的遍历，按提升后的计算类型分类。以下路径均相对 `proof/cpp2lean_v2/`。

- `tests/build_pass8_corpus.py`、`tests/build_pass8_vanhoeij_pipeline.py`、`tests/build_strict_gcd.py` 暴露与生成器一致的处理阶段。
- `tests/check_ub_inventory.py` 按翻译路径核对运算符、类型、操作数摘要、Pass 5 条件路径、MIR 块及语句、生成文件中的注释及所属定义。基准为 [ub-sites.txt](../../proof/cpp2lean_v2/tests/fixtures/ub-sites.txt)，对应 68 个 Corpus 根、10 个 Hensel、8 个 van Hoeij、7 个 GCD 翻译入口。同一 C++ 函数可出现在多条路径中。
- `tests/test_ub_inventory.py` 覆盖增删、换操作数、换位宽、改变前提、移动条件和提取失败。`.github/workflows/cpp2lean-v2.yml` 在全量刷新 AST 后运行检查和变异测试。
- `scripts/survey_ast.py` 严格模式缺目标时退出失败。`tests/smoke_pass2_full.py` 对三个 factorize 实例拒收非零退出码和截断 JSON。原先这条路径在 Apple Clang 21 遇到 `variable.hh` 的链式比较诊断后仍取部分输出。改为与主提取器使用相同的 `-Wno-parentheses`，另行保留全部其他失败检查。

| 观察层 | 本轮清单 |
|---|---|
| Clang 内建有符号运算 | 216 次，5 次在精度函数受检，211 次待迁移 |
| Pass 5 与 MIR | 各 904 条条件，MIR 中 2 条标为幂模除数已证明，902 条保守记为待复核 |
| Lean 输出中的 `-- require` | Corpus 786 处，Strict 与 Pass8 合计 29 处 |

这三层不能相加。清单变化要求复核，数量相同也会检查各条内容。它不能证明翻译保持语义，不能识别所有漏生成的条件，也不表示每条待复核条件都缺少其他手写保护。尚未迁入 `fix/pass8-require-obligations` 的局部证明，未处理 EDF 终止和乘法工作区的空真问题。范围已同步到 `Refinement/README.md` 和设计目录的 blueprint、ub-catalog、tech-debt。

在 `proof/cpp2lean_v2` 下复现。候选基准只打印，审核差异后方可更新受版本控制的文件。

```sh
python3 scripts/survey_ast.py --strict --refresh
python3 tests/check_ub_inventory.py
python3 tests/check_ub_inventory.py --print > /tmp/clpoly-ub-sites.txt
diff -u tests/fixtures/ub-sites.txt /tmp/clpoly-ub-sites.txt
```

## 回归

- 本地 macOS，Apple Clang 21、Python 3.12、Lean 4.29.0，复用构建缓存。严格刷新 AST 后 68 根 Corpus、清单和两个 Strict 生成器可复现。全部 17 个生成器、17 个 Python 测试脚本、边界与隔离检查、公开精化声明核对、31 个生成的受检算术表达式均通过。
- Lean 默认构建 3634 个任务，扩展构建 3709 个任务。三份公理审计分别为 397、45、212 条，仅依赖标准三公理。9 个 Lean 执行程序与 EDF 故障反例通过。跨语言 B2B 3310/3310。幂模的 67 个指数与空模测试在 Lean 执行程序内另计。
- 本轮没有修改 C++ 生产文件，未重跑原生 UBSan 套件。CI 仅修改翻译器工作流的测试步骤，未修改触发分支，未在 Linux 上验证。

## 度量

- 耗时约 16 分钟，含调查、实现和验证。Lean 生成定义首次构建通过。执行测试一次编译修正，为指数列表及系数补充 Nat 类型。
- Lean 文件新增 31 行、删除 8 行，含两个生成物和执行测试。对应 `clpoly/polynomial_factorize_zp.hh` 第 70–83 行共 14 行循环，生产代码未改。
- 放弃仅用文本摘要锁住旧模板。摘要无法保证实际操作数进入 Lean。采用分支汇合处逐块生成，并由原有精化证明核对实际运算。
