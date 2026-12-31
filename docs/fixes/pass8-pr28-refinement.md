# PR #28 的执行对象与证明草稿

## 范围

审查基准为 32f7bd48。公开入口仍消费 Pass 8 交付的 L1。以下等式只在列明的输入域和资源条件下成立。审计需要同时检查公开入口、实际执行绑定和等式的端点。

## C1 与 C3

1. 对规范且非零的两个输入，给定满足物理前提的工作区，应用 StrictDDF.strictGCDIR_refines 及 Pass8SparseDivision.gcd_refines。两边解码后均为归一化 gcd。用 Math/Univariate.lean 的 SparsePolyZp.toPoly_inj_canonical 从规范性和解码等式推出数组相等。对 Yun 的工作区改用 yunRawGCDWorkspace_succeeds，保留长度界及 final.output 投影。Yun 两个输入分别要求 sparseDenseLength ≤ $2^{63}$。若左、右结果为 $x,y$，解码等式分别为 $D(x)=g$ 和 $D(y)=g$，用传递性得 $D(x)=D(y)$，再传入两个规范性证明。DDF 重写为相同的 .ok，Yun 保留返回的堆状态并只比较 final.output。非零前提排除了空数组，不能据此对任意空输入断言物理执行成功。
2. 四参除法还要求除数非空、首一、整除被除式及预逆配置。对 pairVecDivIR_refines_divByMonic 和 strictExactDivIR_refines 给出的具体商应用同一单射引理。该结论不适用于任意非首一除法。两条定理都给出 divByMonic 的同一解码值。空被除式已由前一条定理的空分支覆盖，不需额外要求商非空。
3. 公开入口仅携带真正决定运行结果或证明可行性的前提。将物理工作区放在需要具体堆执行的等式上，逐层移除从未读取的参数，检查 Pipeline/L1、Pass 9 和选素数调用方。检查 Generated.lean 中 FactorZp、SquarefreeZp 与 EDF 三个签名，分别沿 FactorZp.lean、SquarefreeZpEntry.lean、EDF.lean 追踪。DDFRawProviders 中 hcfg 和 mul 若仍由 Hensel 消费，须保留给该调用方。不得把物理输入的存在性视为已证。

## C4

1. 对有首项的输入调用 HenselPass8Helpers.bound_eq。由 strictLift_eq_source 在非负精度下改写提升调用。为每一轮保留输入非空及精度非负的证据，沿既有精度度量归纳，核对重组成功与重试两个分支。由 VanHoeijHeuristicComplete.lean 的 startingPrecision_succeeds_positive 得初始精度为正。仿 VanHoeijPass8Pipeline.retry_eq 展开一轮，用提升等式将成功见证传回 liftedCountFits。提升、重组或精度更新返回错误时原样返回该错误。重组完成时返回当前结果。否则用 nextPrecision_increases 得后继精度更大，再用 Int32.toInt_lt 得上界，故 $(2147483647-\mathrm{precision.toInt}).\mathrm{toNat}$ 严格下降。只在这个分支使用归纳假设。
2. 在 van Hoeij 入口先改写起始精度，再组合重试运行等式和 concrete_lllFactorize_succeeds。保留可表示性、精度可行性、选素数和 Hensel 运行就绪前提。审计目标须直接出现 Pass8VanHoeijPipeline.lllFactorize。
3. 将矩阵初始化引理独立到 Refinement。先拆出不依赖证明的矩阵构造定义，再向依赖执行证明的构造器提供所需等式，防止循环导入。保留 CLD、LLL 与分区模板的显式边界。

## 实现与复核

- [Pass8Dispatch](../../proof/lean/CLPoly/Refinement/Pass8Dispatch.lean) 给出 gcd_eq_dense、gcd_eq_yun 和 quotient_eq_pairVecDivIR。Yun 入口从稀疏 GCD 及规范性定理直接构造初始状态。三个商使用物理除法定理和等式桥，因此无需向所有调用者索取通用 GCD 分配器。
- [VanHoeijPass8Support](../../proof/lean/CLPoly/Refinement/VanHoeijPass8Support.lean) 对任意成功的起始精度计算证明较弱且足够的条件 $0 \leq a$。对 fullPrecisionLoop 应用 fullPrecisionLoop_output_ge，并与正的 clampPrecision 取最小值。这覆盖无需乘法就达到目标的情况。空数组无法成功读取首项。
- [VanHoeijPass8Pipeline](../../proof/lean/CLPoly/Refinement/VanHoeijPass8Pipeline.lean) 在每次递归时携带首项及非负精度。生成模块只声明 Prop 类型的 Evidence，Refinement 提供完整实例。该实例只包含证明，不参与运行时计算。
- [VanHoeijPass8Total](../../proof/lean/CLPoly/Refinement/VanHoeijPass8Total.lean) 在公开成功性推论中保留两个精度可表示性条件，使用 lllFactorize_eq 将生成入口改写到既有的具体执行成功定理。重试及最终公理审计均覆盖该推论。

## C2 全量再生成

先用 survey_ast.py 的严格刷新模式重建缓存，再运行 build_pass8_corpus.py --skip-refinement。生成前核对 factorize 的 upoly、lex 和 grlex 三个实例。任一入口缺失、翻译失败或输出含占位时，保留工作区原文件并退出。检查脚本比较完整 UTF-8 字节，包括行尾。CI 另用 lake build CLPoly.Generated.Corpus 编译该文件。

聚合文件的 17 个全定义按依赖顺序生成，所需的部分递归定义先在独立的 mutual 块中声明。可选输出只接受非空分支单次写入且两支共用相同后继的控制流。前导模板显式接入 Hensel 和 van Hoeij 接口，C++ 异常与失败出口在诊断文件中使用 panic!。这项检查只保证再生成与编译。终止性和返回值的保证仍以 Strict 入口及其精化定理为准。

## C5 采样入口的定义域

生成器读取由分布构造产生的正上界要求。进入循环前先检验 $0 < p$。若 $p = 0$，入口返回 arithmeticDomain，既不创建采样结果，也不推进 RNG。若 $0 < p$，由 if_pos 消去该检查，继续使用 EDFRandom 中原有的两个证明。非正次数直接返回空数组和原状态，正次数按原循环的下降度量执行。原先声称无条件成功的终止定理须和规范性定理使用同一个正模数前提。EDF 的调用方已有由素性得到的 hpWord。
