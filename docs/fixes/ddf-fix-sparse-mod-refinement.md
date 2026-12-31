# DDF：五参 sparse 取模的精化桥

## 2026-12-16 复核

下文记录迁移前的方案。PR #28 的 DDF 已执行 Pass 8 的稀疏取模和幂模。
当前的四参商与 GCD 由 Model.lean 的实例提供。将其与已有原始执行联系起来
仍需分别证明具体数组相等。五参 VHC 与稀疏乘法的原生实现仍在可信边界。

## 定位与根因

[Issue #1](https://github.com/Godalin/CLPoly/issues/1) 中的差异可在
`f84a7afe` 的源码和 Lean 定义中复现：`__upoly_mod` 创建两个独立输出，
调用五参 `pair_vec_div`，只返回余式；`strictDDFRawOps` 的直接取模以及
幂模内部的取模都走 `strictModIR`，其执行路径是 dense divrem。
这里没有已知的数值错误；缺失的是把两个具体模型接到同一个可组合结论。

Hensel EEA 使用同一个五参模板实例（单变量、系数 `Zp`、比较器
`uless`）。其已有 `henselDivmodVHCIR_refines`，无需修改生产算法，
也不应拿 DDF 的四参精确商定理替代它。源码绑定与手写模型的对应是
独立证据，不等于对编译后的二进制做了精化证明。

在同一次 Clang AST dump 中，[DDF wrapper](../../clpoly/polynomial_factorize_zp.hh#L39)
和 [Zp EEA](../../clpoly/polynomial_gcd.hh#L715) 引用了同一个五参
`FunctionDecl`，而 DDF 的精确商引用不同的四参声明。DDF 的输出是
局部 `q, r`，不与输入别名；规约要求除数非空。其余可达分支分别为
空被除式、单项式除数和一般 VHC 循环。该实例的五参 compression
hook 返回 false；单项式分支的 `Zp` 系数除法把系数余量设为零。
这些是把 Hensel 的 fresh-output 模型用于此调用点的源码核查项。

本次使用 Apple Clang 17，从仓库根目录执行（依赖头位于
`/opt/homebrew/include`）：

```sh
printf '#include "clpoly/clpoly.hh"\n' |
  clang++ -w -std=c++17 -I. -I/opt/homebrew/include -x c++ -fsyntax-only \
    -Xclang -ast-dump -Xclang -ast-dump-filter=clpoly -
```

## 证明草稿

1. 在素域、模数配置正确、输入规范且除数非空的前提下，套用
   `henselDivmodVHCIR_refines`。实际 sparse 模型成功，得到规范商、规范
   余式、商余恒等式和余式每项次数严格小于除数首项次数。
2. 以 `sparsePolyZp_toPoly_degree_eq_head` 将首项次数转成数学次数。
   如果余式为空，数学次数为底，仍严格小于非空除数的次数；
   否则对余式首项使用第一步的次数界。此处不要求除数次数为正，因此也
   包含首一常数除数。
3. 交换恒等式的乘法和加法顺序，应用 `Polynomial.div_modByMonic_unique`，
   得到 sparse 余式解码为 `%ₘ`。再用 `strictModIR_refines_modByMonic`
   得到实际 dense 模型成功并返回同一数学余式。两边均规范，用
   `SparsePolyZp.toPoly_inj_canonical` 得到同一个具体 sparse 数组。
4. 把结论加入默认 Lean 构建及公理审计。该阶段曾保留原来的 dense 执行绑定，
   dense workspace 仍是显式前提，桥不建立该前提的原生满足性，也不宣称
   覆盖 DDF 外壳、其他运算或两个完整因式分解入口。
