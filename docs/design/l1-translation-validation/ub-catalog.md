# UB 证明目标目录

> 本文列出设计分类及逻辑条件。当前实现见 Pass 5、Pass 8 和独立适配器。
> 实际覆盖范围以[修正方案](../../fixes/cpp2lean-fix-ub-compensation.md)及[精化边界](../../../proof/lean/CLPoly/Refinement/README.md)为准。

---

## 检测的 UB

### UB-1: 整数除以零

| 项目 | 内容 |
|------|------|
| C++ 标准 | [expr.mul]/4: "If the second operand of / or % is zero, the behavior is undefined" |
| 触发 | `a / b`, `a % b`（signed 和 unsigned 均适用） |
| 检测规则 | `BinOp("/", lhs, rhs)` 或 `BinOp("%", lhs, rhs)` → 对 `rhs` 生成目标 |
| Lean 证明目标 | `rhs ≠ 0` |
| 当前幂模循环 | 在 `__upoly_powmod` 中，Pass 8 将求余和除法各自的实际除数投影自 Lean 非零子类型，`by decide` 检查常量。二分递归依赖除二，其他除数须重新验证。 |
| 示例 | `uint64_t q = a / p;` → `require hp : p ≠ 0` |

### UB-2: 数组越界访问

| 项目 | 内容 |
|------|------|
| C++ 标准 | [expr.sub]/1 + [dcl.ref]: 指针/引用超出对象范围为 UB |
| 触发 | `arr[i]`（包括 `vector::operator[]`，无边界检查） |
| 检测规则 | `ArrayAccess(arr, idx)` → 对 `idx` 和 `arr` 生成目标 |
| Lean 证明目标 | `idx < arr.size` |
| 示例 | `poly[i].coeff` → `require hi : i < poly.size` |

### UB-3: 空容器 front/back

| 项目 | 内容 |
|------|------|
| C++ 标准 | [sequence.reqmts]/2: "The expression a.front() is well-defined only if a is not empty" |
| 触发 | `v.front()`, `v.back()` 当容器为空时 |
| 检测规则 | `FieldAccess(obj, "front!")` 或 `FieldAccess(obj, "back!")` → 对 `obj` 生成目标 |
| Lean 证明目标 | `¬ obj.isEmpty` |
| 示例 | `f.front().second.prime()` → `require hf : ¬ f.isEmpty` |

### UB-4: 移位量越界

| 项目 | 内容 |
|------|------|
| C++ 标准 | [expr.shift]/1: "If the value of the right operand is negative or is greater than or equal to the width of the promoted left operand, the behavior is undefined" |
| 触发 | `a << n`, `a >> n`（signed 和 unsigned 均适用） |
| 当前处理 | CheckedEmitter 与通用 RawExec 都拒绝内建移位。任意精度 ZZ 的左移使用 Nat 位数，单独处理。 |
| 后续支持要求 | 检查位数非负且小于提升后左操作数的实际位宽，并按 C++ 版本处理有符号左移的值域。 |

### UB-6: 有符号整数溢出

| 项目 | 内容 |
|------|------|
| C++ 标准 | [expr]/4: "If during the evaluation of an expression, the result is not mathematically defined or not in the range of representable values for its type, the behavior is undefined" |
| 触发 | 内建有符号加、减、乘、一元负号，含展开后产生的运算。除法与取余还须排除最小值和 -1 的组合。 |
| 检测规则 | 采用提升与通常算术转换后的计算类型，核对操作数。无符号按模运算，大整数和重载运算另行处理。 |
| Lean 证明目标 | 在实际执行分支，数学整数结果属于目标位宽的有符号范围。检查失败返回 arithmeticOverflow，除数为零返回 arithmeticDomain。 |
| 状态 | [精度乘二、列数增长、三处源码自增、EDF 两次减一、Mignotte 上界计算、提升树、模除法及选素数取负](../../fixes/cpp2lean-fix-ub-compensation.md)已接入。诊断聚合中的 167 个内建有符号运算均由 Pass 5 登记，除已证明的后继外，其他运算在原分支绑定受检结果。12 个重组辅助函数的独立路径增加 23 条记录，涵盖列宽、螺旋列序、分组和累加次数。独立路径按 MIR 和模板核对，外部辅助函数仍需各自的契约。Hensel 指定精度和 van Hoeij 完整精度的自增使用当前计数器非最大值证明，结果携带整数精确性等式。其余站点见[清单](../../../proof/cpp2lean_v2/tests/fixtures/ub-sites.txt)。 |

### UB-7: unsigned → signed 类型转换溢出

| 项目 | 内容 |
|------|------|
| C++ 标准 | [conv.integral]/3: 本项目按 C++17 将目标有符号类型不可表示的结果视为实现定义，保守要求可表示。 |
| 触发 | `(int64_t)x` 当 `x` 是 `uint64_t` 且值 > `INT64_MAX` |
| 检测规则 | `Cast(expr, INT64, UINT64)` 或 `Cast(expr, INT64, UINT128)` |
| Lean 证明目标 | `expr.val ≤ Int64.max` |
| 示例 | `int64_t y = (int64_t)big_uint;` → `require h : big_uint.val ≤ Int64.max` |
| 背景 | CLPoly DDF/EDF 的 64 位溢出 bug 就是此类问题（p^d 接近 2^64 时） |

### UB-8: assert 失败

| 项目 | 内容 |
|------|------|
| C++ 标准 | assert 宏在条件为 false 时调用 abort()。非标准意义的 UB，但我们要求证明条件成立。 |
| 触发 | `assert(cond)` |
| 检测规则 | 在 SSA 变换阶段（ssa_transform.py）检测，提升为函数签名的 `require` 参数。不在 ub_collector 中重复。 |
| Lean 证明目标 | `cond`（由 require 参数表示） |
| 示例 | `assert(p != 0)` → `(h_p_ne : p ≠ 0)` |

---

## 不检测的（及原因）

### 不检测-1: 无符号整数溢出/下溢

| 项目 | 内容 |
|------|------|
| C++ 标准 | [basic.fundamental]/4: "Unsigned integers shall obey the laws of arithmetic modulo 2^N" |
| 原因 | **不是 UB。** C++ 标准明确规定 unsigned 运算是 mod 2^N。Lean `UInt64` 有相同语义。 |
| 涉及运算 | `uint64_t` 的 `+`, `-`, `*` |

### ~~不检测-2: 有符号整数溢出~~ → 已改为检测（UB-6）

**已补充为 UB-6。**

### 不检测-3: 空指针解引用

| 项目 | 内容 |
|------|------|
| C++ 标准 | [expr.unary.op]/1 |
| 原因 | CLPoly 因式分解代码**不使用裸指针**（参数为值传递或引用）。翻译器已将 `.data()` 等指针返回方法映射为 no-op。 |

### 不检测-4: 悬垂引用/迭代器失效

| 项目 | 内容 |
|------|------|
| 原因 | 纯函数式翻译中不存在此问题。每次修改数组都生成新 SSA 版本。 |

### 不检测-5: 数据竞争

| 项目 | 内容 |
|------|------|
| 原因 | CLPoly 因式分解代码**无多线程**。 |

### 不检测-6: throw（显式异常）

| 项目 | 内容 |
|------|------|
| 处理方式 | 翻译为 `Except.error`，不生成证明目标。正确性定理条件化为 `.ok`。 |

---

## 覆盖性论证

CLPoly C++ 子集（blueprint §5a.1）的全部 UB 源：

| UB 源 | 检测？ | 编号 |
|-------|-------|------|
| 整数除以零 | ✅ | UB-1 |
| 数组越界 | ✅ | UB-2 |
| 空容器 front/back | ✅ | UB-3 |
| 移位越界 | ✅ | UB-4 |
| assert 失败 | ✅ | UB-8 |
| 有符号溢出 | ✅ | UB-6 |
| unsigned→signed 转换溢出 | ✅ | UB-7 |
| unsigned 溢出 | 不需要 | 不检测-1 |
| 空指针 | 不适用 | 不检测-3 |
| 悬垂引用 | 不适用 | 不检测-4 |
| 数据竞争 | 不适用 | 不检测-5 |
| throw | Except 处理 | 不检测-6 |

**完整性声明**：对于 CLPoly 因式分解代码子集（无裸指针、无多线程、无 signed 密集运算），上述 4 种检测 + 6 种不检测覆盖了 C++ 标准中的全部 UB 来源。

---

## 统计（polynomial_factorize_zp.hh）

自动提取结果（13 个函数）：

| UB 类型 | 数量 | 典型来源 |
|--------|------|---------|
| ARRAY_OOB | 8 | range-for 循环的 `__coll[__idx]!` |
| DIV_BY_ZERO | 1 | `extract_pth_root` 的 `deg / p` |
| SHIFT_OOB | 0 | （nmod_mul 不在此文件中） |
| **总计** | **9** | |
