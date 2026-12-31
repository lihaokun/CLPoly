"""
Pass 8: codegen — MIR₁ → Lean 4 源码字符串

输入：MIRFunc（含 cfg + aux_defs，无 back edge，所有循环已 lower 为 partial def）
输出：完整 .lean 源代码（含 import + namespace）

阶段（按工作流细化方案）：
  S1（本提交）：emit_type / emit_expr / emit_stmt + 单测
  S2: emit_cfg + 终止子 + merge BB lambda
  S3: emit_mirfunc + codegen_pass + 全 67 函数 smoke
  S4: lake build 端到端

设计决策（已确认）：
  (a) 命名      — MIRFunc.lean_name（既存）
  (b) 类型      — emit_type 扩展 v1 gen_type 4 个新分支
  (c) loop      — aux_defs 顶层 partial def，TailCallTerm → 普通调用
  (d-A2) merge  — 局部 `let bb_N := fun phi_targets => ...`
  (e-B2) phi    — merge BB lambda params
  (f) tailcall  — `target_func_ir args...`
  (g) 关键字    — Lean 4 «$name» 包裹保险
  (h) 解构      — `let (a, b, c) := tmp`

Sorry 降级（残留容错，不阻塞 Pass 8）：
  RefType            → sorry /- ref residual: <inner> -/
  UnknownType("")    → sorry /- unknown -/
  UnknownType(raw)   → sorry /- unknown: raw -/
  Lambda/LambdaRef   → sorry /- lambda residual -/
  UnknownExpr        → sorry /- unknown expr: kind -/
"""

from __future__ import annotations
import sys
import re
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Optional

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from class_map import CHECKED_COUNTERS, OPTIONAL_OUTPUT_TYPES
from ir_types import (
    BaseType, NamedType, UnknownType, TypeIR, PairType, TupleType,
    OptionType, StdMapType, ArrayType, RefType, PtrType,
    Var, Lit, BinOp, UnaryOp, CondExpr, UnresolvedOp, Call,
    ArrayAccess, FieldAccess, Cast, Capture, LambdaExpr,
    BlockExpr, TupleExpr, ArrayLit, UnknownExpr, ExprIR,
    LetStmt, RequireStmt, PhiStmt, MIRStmt,
    JumpTerm, CondJumpTerm, ReturnTerm, TailCallTerm,
    BasicBlock, CFG, HIRParam, MIRFunc,
)


# ============================================================
# 常量表（与 v1 lean_codegen 对齐 + v2 新增）
# ============================================================

HENSEL_COUNTER = CHECKED_COUNTERS["__hensel_lift"][1]
FULL_COUNTER = CHECKED_COUNTERS["__vanhoeij_full_precision"][1]

# Lean 4 关键字（不全，只列 SSA 名常见冲突；如撞需 «»）
LEAN_KEYWORDS = frozenset({
    "let", "fun", "match", "with", "do", "if", "then", "else",
    "where", "by", "and", "or", "not", "in", "of", "from",
    "structure", "inductive", "class", "instance", "def", "theorem",
    "axiom", "variable", "namespace", "section", "end", "open",
    "import", "private", "protected", "partial", "noncomputable",
    "mutual", "deriving", "syntax", "macro", "elab", "set_option",
    "abbrev", "example", "Type", "Prop", "Sort",
})

BINOP_MAP = {
    "+": "+", "-": "-", "*": "*", "/": "/", "%": "%",
    "<<": "<<<", ">>": ">>>",
    "<": "<", ">": ">", "<=": "<=", ">=": ">=",
    "==": "==", "!=": "!=",
    "&&": "&&", "||": "||",
    "&": "&&&", "|": "|||", "^": "^^^",  # bitwise（Lean 4 BitVec/UInt 用三字符）
}

CAST_TABLE = {
    # 截断
    (BaseType.UINT128, BaseType.UINT64): "(uint128_lo {e})",
    (BaseType.UINT64, BaseType.UINT32):  "({e}).toUInt32",
    (BaseType.UINT64, BaseType.INT32):   "({e}).toUInt32.toInt32",
    (BaseType.INT64, BaseType.UINT32):   "({e}).toUInt64.toUInt32",
    (BaseType.INT64, BaseType.INT32):    "({e}).toInt32",
    (BaseType.INT32, BaseType.INT64):    "({e}).toInt64",
    (BaseType.INT32, BaseType.UINT64):   "({e}).toInt64.toUInt64",
    (BaseType.INT32, BaseType.NAT):      "({e}).toNatClampNeg",
    (BaseType.INT64, BaseType.NAT):      "({e}).toNatClampNeg",
    (BaseType.UINT32, BaseType.INT64):   "({e}).toUInt64.toInt64",
    # 扩展
    (BaseType.UINT64, BaseType.UINT128): "(uint128_of_uint64 {e})",
    (BaseType.UINT32, BaseType.UINT64):  "({e}).toUInt64",
    (BaseType.UINT32, BaseType.UINT128): "(uint128_of_uint64 ({e}).toUInt64)",
    (BaseType.NAT,    BaseType.UINT64):  "({e}).toUInt64",
    (BaseType.NAT,    BaseType.INT64):   "(({e} : Int))",
    (BaseType.UINT64, BaseType.NAT):     "({e}).toNat",
    # 有符号 ↔ 无符号
    (BaseType.INT64, BaseType.UINT64):   "({e}).toUInt64",
    (BaseType.UINT64, BaseType.INT64):   "({e}).toInt64",
    (BaseType.INT64, BaseType.UINT128):  "(uint128_of_uint64 ({e}).toUInt64)",
    # (UINT32, INT64) 已在上面定义为 toUInt64.toInt64
    (BaseType.UINT128, BaseType.INT64):  "((uint128_lo {e}).toNat : Int)",
    # Bool
    (BaseType.BOOL, BaseType.UINT64):    "(if {e} then (1 : UInt64) else 0)",
    (BaseType.BOOL, BaseType.INT64):     "(if {e} then (1 : Int) else 0)",
    (BaseType.UINT64, BaseType.BOOL):    "({e} != 0)",
    (BaseType.INT64, BaseType.BOOL):     "({e} != 0)",
}


# ============================================================
# EmitCtx — emit 阶段共享状态
# ============================================================

@dataclass
class EmitCtx:
    """共享 emit 状态。

    indent           — 当前 emit 缩进层级（每级 2 空格）
    cfg / merge_bbs  — S2 emit_cfg 注入；emit_jump_to 在 ctx 内查询
    caller_instance  — caller MIRFunc.instance_suffix（lex/grlex/grevlex/upoly/""）
                       用于 Call 解析模板实例：caller 是 lex 实例时 callee
                       `__polynomial_to_zp` 也应是 lex 实例 → `__polynomial_to_zp_lex_ir`
    func_instances   — {base_name → {instance_suffix, ...}}：codegen_corpus 构造，
                       用于查 callee 是否为模板函数
    """
    indent: int = 0
    cfg: Optional[CFG] = None
    merge_bbs: set[int] = field(default_factory=set)
    caller_instance: str = ""
    func_instances: dict[str, set[str]] = field(default_factory=dict)
    # B1 续修：merge_free_vars[bb_id] = list[Var]，emit_merge_lambda 时计算，
    # emit_jump_to 时调用 bb_<id> 加这些 args（在 phi_args 之前）
    merge_free_vars: dict[int, list[Var]] = field(default_factory=dict)
    # 阶段 D 续修：lifted lambda 名 → cap names（前 N 个 params；codegen_corpus
    # 时收集；emit_var_name / emit_call 用作自动 partial-app）
    lifted_caps: dict[str, list[str]] = field(default_factory=dict)
    # 阶段 G 收尾：当前函数 body 中所有被引用的 (var_name, version) 集合
    # emit_stmt 看 LetStmt 的 var 是否在此集合，否则加 `_` 前缀避免 unused 警告
    used_vars: set[tuple[str, int]] = field(default_factory=set)
    aggregate: bool = False
    optional_output: Optional[str] = None
    raw: bool = False
    template: bool = False
    arities: dict[str, int] = field(default_factory=dict)


# ============================================================
# 工具：Sorry 降级 + 名字保护
# ============================================================

def _sorry(reason: str) -> str:
    return f"sorry /- {reason} -/"


def _safe_ident(name: str) -> str:
    """Lean 关键字撞名 → 用 «» 包裹。"""
    if name in LEAN_KEYWORDS:
        return f"«{name}»"
    return name


def emit_var_name(v: Var, ctx: Optional['EmitCtx'] = None) -> str:
    """SSA Var → Lean 标识符（含版本 + «» 保护）。

    `_lambda_*` / `_loop_*` 前缀的 Var 指向 lifted/extracted MIRFunc，对应
    Lean 端 lean_name 形如 `_lambda_<host>_<n>_ir` —— 加 `_ir` 后缀。

    NOTE：lifted lambda 的 partial-app（cap 注入）需要 Pass 7 把 caps 也加进
    loop func 的 cap_params；否则 emit `(_lambda_..._ir cap1)` 时 cap1 不在
    scope。当前不 partial-app（known issue 见 docs/fixes）。
    """
    # 阶段 G+ 修复：Pass 7 对 find-loop missing reaching-def 的 sentinel
    # `__default_init__` → emit Lean `default` 关键字（Inhabited.default）
    if v.name == "__default_init__" and v.version == 0:
        return "default"
    name = v.lean_name()
    if (name.startswith("_lambda_") or name.startswith("_loop_")) \
            and not name.endswith("_ir"):
        return _safe_ident(f"{name}_ir")
    return _safe_ident(name)


# ============================================================
# 类型 emit
# ============================================================

def emit_type(ty: Optional[TypeIR]) -> str:
    """TypeIR → Lean 类型表达式。"""
    if ty is None:
        return _sorry("type is None")
    if isinstance(ty, BaseType):
        return ty.value
    if isinstance(ty, NamedType):
        # Lambda/LambdaRef 残留：Pass 3 lambda_lift 没保留具体签名 → 用通用
        # callable placeholder（Lean 端用 LambdaRef 替代，定义在 Model）
        if ty.name in ("Lambda", "LambdaRef"):
            return "LambdaRef"
        # Option 单名（无 type arg）—— Pass 4 上游漏指定 inner type；
        # 降级为 Option Unit 占位（语义不重要，B2B 测试时再细化）
        if ty.name == "Option":
            return "Option Unit"
        return ty.name
    if isinstance(ty, ArrayType):
        return f"Array {_paren(emit_type(ty.elem))}"
    if isinstance(ty, PairType):
        return f"({emit_type(ty.fst)} × {emit_type(ty.snd)})"
    if isinstance(ty, TupleType):
        if len(ty.elems) == 0:
            return "Unit"
        if len(ty.elems) == 1:
            return emit_type(ty.elems[0])
        # Lean 4 元组 = 嵌套 Prod，糖语法 (T1 × T2 × T3) 右结合
        return "(" + " × ".join(emit_type(e) for e in ty.elems) + ")"
    if isinstance(ty, OptionType):
        return f"Option {_paren(emit_type(ty.inner))}"
    if isinstance(ty, StdMapType):
        return f"StdMap {_paren(emit_type(ty.key))} {_paren(emit_type(ty.value))}"
    if isinstance(ty, RefType):
        # MIR 阶段不应有 RefType 残留——降级为 inner 类型 + 注释
        return f"{emit_type(ty.inner)} /- ref residual -/"
    if isinstance(ty, PtrType):
        # The model's immutable polynomial order is a value tag, not a heap slice.
        if ty.elem == NamedType("MonomialOrder") and ty.is_const:
            return "MonomialOrder"
        return f"RawPtr {_paren(emit_type(ty.elem))}"
    # FuncType: Pass 3 lifted lambda 的具体签名（阶段 F #3）
    from ir_types import FuncType
    if isinstance(ty, FuncType):
        parts = [_paren(emit_type(p)) for p in ty.params] + [emit_type(ty.ret)]
        return " → ".join(parts)
    if isinstance(ty, UnknownType):
        if ty.raw:
            return _sorry(f"unknown type: {ty.raw}")
        return _sorry("unknown")
    return _sorry(f"unhandled type: {type(ty).__name__}")


def _paren(s: str) -> str:
    """若 s 包含空格且未被包裹，加圆括号。用于嵌套 Lean 类型表达式。"""
    s = s.strip()
    if not s:
        return s
    if " " in s and not (s.startswith("(") and s.endswith(")")):
        return f"({s})"
    return s


# ============================================================
# 字面量 emit
# ============================================================

def emit_lit(l: Lit) -> str:
    """Lit → Lean 字面量（含类型标注）。

    保留 Lit.ty 作为类型标注——Pass 1 的 Lit.ty 已规整（C++ 隐式 cast 已经在
    AST 阶段被标注为 ImplicitCastExpr），所以 Lit.ty 即上下文期望类型。
    BinOp(i_2:Int64, Lit(1, Int64)) → 输出 `i_2 + (1 : Int64)`，HAdd Int64
    Int64 解析正确。

    若上游 Pass 1/5 错地把 Lit.ty 标为不期望类型（如 LetStmt(:Nat) 内
    Lit(0, Int32) 不一致），那是上游 bug — Pass 8 不掩盖。
    """
    if l.ty == BaseType.BOOL:
        return "true" if l.value else "false"
    if l.ty == BaseType.UNIT:
        return "()"
    if l.ty == BaseType.FLOAT:
        return f"({l.value} : Float)"
    if isinstance(l.value, str):
        return f"\"{l.value}\""
    # 整数字面量：带 Lit.ty 标注
    if isinstance(l.ty, BaseType):
        return f"({l.value} : {l.ty.value})"
    return f"{l.value}"


# ============================================================
# 表达式 emit
# ============================================================

def emit_expr(e: ExprIR, ctx: EmitCtx) -> str:
    """ExprIR → Lean 表达式字符串。"""
    if ctx.raw:
        from pass8_raw import checked_expr
        result = checked_expr(e, ctx)
        if result is not None:
            return result
    if isinstance(e, (BinOp, UnaryOp)):
        from pass5_operator_resolve import verify_operation
        verify_operation(e)
        if e.site is not None and not ctx.template:
            raise ValueError(f"checked operation in pure emitter: {e.site}")
    if isinstance(e, Var):
        return emit_var_name(e, ctx)

    if isinstance(e, Lit):
        return emit_lit(e)

    if isinstance(e, BinOp):
        lean_op = BINOP_MAP.get(e.op, None)
        if lean_op is None:
            return _sorry(f"unmapped binop: {e.op}")
        # 上下文对齐：lhs/rhs 类型不一致时，若一边是 Lit 且 ty 是 BaseType，强制
        # 重标 Lit.ty 与另一边对齐（修上游 Pass 5 cast 缺失的 silent bug）。
        lhs, rhs = e.lhs, e.rhs
        lhs_ty = getattr(lhs, 'ty', None)
        rhs_ty = getattr(rhs, 'ty', None)
        if isinstance(lhs_ty, BaseType) and isinstance(rhs_ty, BaseType) \
                and lhs_ty != rhs_ty:
            if isinstance(rhs, Lit):
                rhs = Lit(value=rhs.value, ty=lhs_ty)
            elif isinstance(lhs, Lit):
                lhs = Lit(value=lhs.value, ty=rhs_ty)
        return f"({emit_expr(lhs, ctx)} {lean_op} {emit_expr(rhs, ctx)})"

    if isinstance(e, UnaryOp):
        if e.op == "!":
            return f"(! {emit_expr(e.operand, ctx)})"
        if e.op == "-":
            return f"(- {emit_expr(e.operand, ctx)})"
        if e.op == "~":
            return f"(~~~ {emit_expr(e.operand, ctx)})"
        if e.op == "bool":
            # operator bool conversion: receiver != 0 / != default
            inner = emit_expr(e.operand, ctx)
            return f"({inner} != 0)"
        # ++ / -- / * / -> 在 MIR 中不应残留——Pass 5 已展开
        return _sorry(f"unmapped unary: {e.op}")

    if isinstance(e, CondExpr):
        return (f"(if {emit_expr(e.cond, ctx)} "
                f"then {emit_expr(e.then_e, ctx)} "
                f"else {emit_expr(e.else_e, ctx)})")

    if isinstance(e, Call):
        return emit_call(e, ctx)

    if isinstance(e, ArrayAccess):
        idx = emit_expr(e.idx, ctx)
        arr = emit_expr(e.arr, ctx)
        # Lean Array.get! 需 Nat。按 idx 类型分派：
        #   Nat                → 直接用
        #   UInt32/64/128 / Int → .toNat
        #   Int32/Int64        → .toNatClampNeg（无 .toNat 方法；负数夹零）
        # idx 强制 (...)  包裹（即使是裸字面量），避免 `0.toNat` 被解析 decimal。
        idx_p = idx if (idx.startswith("(") and idx.endswith(")")) else f"({idx})"
        idx_ty = getattr(e.idx, 'ty', None)
        if idx_ty == BaseType.NAT:
            return f"({arr}[{idx_p}]!)"
        if idx_ty in (BaseType.INT32, BaseType.INT64):
            return f"({arr}[{idx_p}.toNatClampNeg]!)"
        return f"({arr}[{idx_p}.toNat]!)"

    if isinstance(e, FieldAccess):
        obj = emit_expr(e.obj, ctx)
        # C++ std::pair 字段名 first/second → Lean Prod fst/snd
        # Pass 7 生成 elem0/elem1/.../elemN → Lean 嵌套 Prod 投影 .1 .2.1 .2.2 ...
        field = e.field_name
        if field == "first": return f"{obj}.fst"
        if field == "second": return f"{obj}.snd"
        if field.startswith("elem"):
            try:
                k = int(field[4:])
                # n-tuple = (e0, (e1, (e2, ...)))；elem<k> 投影路径：
                #   elem0 → .1
                #   elemN (N>=1) → .2 (N-1 次) + .1 + tail
                # 简化：用 .2 链 (k 次) 然后取 .1 (除非到末尾)
                if k == 0:
                    return f"{obj}.1"
                return f"{obj}{'.2' * k}"  # 末位是 .2 直接拿，n-tuple 末尾即整体
            except ValueError:
                pass
        return f"{obj}.{field}"

    if isinstance(e, Cast):
        return emit_cast(e, ctx)

    if isinstance(e, TupleExpr):
        if len(e.elems) == 0:
            return "()"
        if len(e.elems) == 1:
            return emit_expr(e.elems[0], ctx)
        return "(" + ", ".join(emit_expr(x, ctx) for x in e.elems) + ")"

    if isinstance(e, ArrayLit):
        elems = ", ".join(emit_expr(x, ctx) for x in e.elems)
        return f"#[{elems}]"

    if isinstance(e, BlockExpr):
        # Pass 6+ 不应有 BlockExpr 残留，但容错
        lines = []
        for s in e.stmts:
            lines.append(emit_stmt(s, ctx))
        lines.append(emit_expr(e.value, ctx))
        return "\n".join(lines)

    if isinstance(e, LambdaExpr):
        # Pass 3 lambda_lift 应已消除——降级
        return _sorry("lambda residual in expr")

    if isinstance(e, UnknownExpr):
        return _sorry(f"unknown expr: {e.kind}")

    if isinstance(e, UnresolvedOp):
        # Pass 5 operator_resolve 应已替换——降级
        return _sorry(f"unresolved op: {e.op_name}")

    return _sorry(f"unhandled expr: {type(e).__name__}")


def emit_call(e: Call, ctx: EmitCtx) -> str:
    """Call → Lean 调用表达式。callee 解析顺序：FUNC_MAP / LEAN_BUILTINS /
    LEAN_STDLIB / NOOP_FUNCS / TRANSLATION_SCOPE（加 _ir）/ 显式带 . 方法 /
    _lambda_/_loop_/已 _ir 后缀 / 兜底 sorry。"""
    def apply(name, args):
        call = f"({name} {args})" if args else name
        if ctx.raw:
            from pass8_raw import bind_call
            return bind_call(e, ctx, name, call)
        return call

    callee = e.callee
    if isinstance(callee, UnresolvedOp):
        return _sorry(f"unresolved call: {callee.op_name}")
    # 阶段 G-A：callee 是 Var（local var lambda 调用）→ 直 emit `(var args...)`
    if isinstance(callee, Var):
        callee_str = emit_var_name(callee, ctx)
        args_str = " ".join(_paren(emit_expr(a, ctx)) for a in e.args)
        return apply(callee_str, args_str)
    if not isinstance(callee, str):
        return _sorry(f"non-str callee: {type(callee).__name__}")

    if any(name == callee for name, _ in OPTIONAL_OUTPUT_TYPES):
        output = OPTIONAL_OUTPUT_TYPES.get((callee, len(e.args)))
        if (output is None or not isinstance(e.args[-1], Lit)
                or e.args[-1].ty != BaseType.BOOL or type(e.args[-1].value) is not bool
                or not isinstance(e.ty, PairType) or e.ty.snd != OptionType(output)):
            raise ValueError(f"{callee}: unlowered optional output call")
    args_str = " ".join(_paren(emit_expr(a, ctx)) for a in e.args)

    if callee == "__iterator_succ":
        if not ctx.template or len(e.args) != 1:
            raise ValueError("iterator step requires checked emission")
        return f"({args_str} + (1 : Int64))"

    if callee == "Array.sort" and len(e.args) == 2:
        array, cmp = (emit_expr(a, ctx) for a in e.args)
        # std::sort uses a strict comparator, List.mergeSort needs a weak one.
        # Bind the comparator outside the two arguments' scope. This also
        # gives partial applications and lambdas the same precedence.
        return (f"({_paren(array)}.toList.mergeSort "
                f"(let cmp := ({cmp}); fun a b => !(cmp b a))).toArray")

    # 查表（顺序与 v1 一致）
    try:
        from class_map import (
            LEAN_BUILTINS, TRANSLATION_SCOPE, FUNC_MAP,
            ASSERT_FAIL_NAMES,
        )
    except ImportError:
        LEAN_BUILTINS = set(); TRANSLATION_SCOPE = set()
        FUNC_MAP = {}; ASSERT_FAIL_NAMES = set()

    LEAN_STDLIB = {
        "Prod.mk": "Prod.mk",
        "Array.empty": "#[]",
        "Array.mk": "Array.mk",
        "Array.set!": "Array.set!",
        "List.set": "List.set",
        "Array.size_u64": "Array.size_u64",
        "Array.filter": "Array.filter",
        "Array.filterMap": "Array.filterMap",
        "Zp.mk": "Zp.mk",
        "UMonomial.mk": "UMonomial.mk",
        "Option.some": "Option.some",
        "Option.none": "Option.none",
    }
    NOOP_FUNCS = {"reserve"}

    if callee in ASSERT_FAIL_NAMES or callee == "unknown_func":
        raise ValueError(f"unlowered call: {callee}")

    # `__builtin_expect` is a compiler branch-prediction hint and has exactly
    # the operational value of its first argument.
    if callee == "__builtin_expect":
        if not e.args:
            return "true"
        return emit_expr(e.args[0], ctx)

    # __ctor__<template> — Pass 5 constructor 解析后形式
    # 模板含 {a0}/{a1}/... 占位符，按位置 args 替换为实际表达式
    if callee.startswith("__ctor__"):
        template = callee[len("__ctor__"):]
        if template == "Rng.mk {a0}":
            if len(e.args) != 1:
                raise ValueError("unexpected Rng.mk arity")
            seed = e.args[0]
            while isinstance(seed, Cast) and seed.target_ty in (BaseType.UINT32, BaseType.UINT64):
                seed = seed.expr
            if (isinstance(seed, Call) and seed.callee == "__cast__({x}).toUInt64"
                    and len(seed.args) == 1):
                seed = seed.args[0]
            if seed is e.args[0] and getattr(seed, "ty", None) == NamedType("Rng"):
                return emit_expr(seed, ctx)
            if (isinstance(seed, Lit) and type(seed.value) is int
                    and seed.ty in (BaseType.INT32, BaseType.INT64, BaseType.UINT32,
                                    BaseType.UINT64, BaseType.NAT)
                    and 0 <= seed.value < 2**31):
                return f"(Rng.mk ({seed.value} : Int32))"
            raise ValueError("unsupported Rng.mk seed: expected a nonnegative Int32 literal")
        # vector(n, T()) 特判：模板 `Array.replicate (({a0}).toNat) {a1}` 中
        # {a1} 若是 Unit literal（来自 C++ 默认构造的 fallback），改用 `default`
        # 让 Lean 按上下文 Inhabited 实例推断 element 默认值。
        if template.startswith("Array.replicate") and len(e.args) >= 2:
            a0 = e.args[0]
            a1 = e.args[1]
            # 阶段 F #7 修复：vector ctor with InitListExpr arg（C++ `return {f};`）
            # → ArrayLit at a0 + 默认 a1。Pass 1 把 InitList 当 a0 传入 2-arg
            # vector 构造，但语义上是 1-arg copy ctor。直 emit ArrayLit。
            if isinstance(a0, ArrayLit):
                return emit_expr(a0, ctx)
            # Lit(0, BaseType.UNIT) / TupleExpr([]) / Call("__ctor__()", []) (default ctor)
            is_unit_default = (
                (isinstance(a1, Lit) and a1.ty == BaseType.UNIT) or
                (isinstance(a1, TupleExpr) and len(a1.elems) == 0) or
                (isinstance(a1, Call) and isinstance(a1.callee, str)
                  and a1.callee.startswith("__ctor__") and len(a1.args) == 0)
            )
            if is_unit_default:
                inner = emit_expr(e.args[0], ctx)
                return f"(Array.replicate (({inner}).toNat) default)"
        # ZZ:1 特判：模板 `(({a0}) : Int)` 是类型 ascription 不实际转换。
        # 按 a0 实际类型选 .toInt / .toNat → Int 等。
        if template == "(({a0}) : Int)" and len(e.args) == 1:
            arg = e.args[0]
            if isinstance(arg, Call) and arg.callee == "__cast__{x}":
                arg = arg.args[0]
            inner = emit_expr(arg, ctx)
            arg_ty = getattr(arg, "ty", None)
            if arg_ty in (BaseType.INT64, BaseType.INT32):
                return f"({inner}).toInt"
            if arg_ty in (BaseType.UINT64, BaseType.UINT32):
                return f"(({inner}).toNat : Int)"
            if arg_ty == BaseType.NAT:
                return f"(({inner}) : Int)"
            # NamedType("ZZ"/"Int") 等已是 Int — 直接 inner
            if isinstance(arg_ty, NamedType) and arg_ty.name in ("ZZ", "Int"):
                return inner
            return f"(({inner}) : Int) /- ZZ ctor fallback -/"
        arg_strs = [emit_expr(a, ctx) for a in e.args]
        formatted = template
        for i, s in enumerate(arg_strs):
            formatted = formatted.replace(f"{{a{i}}}", s)
        # 模板可能是 `Zp.mk {a0} {a1}` 这种空格分隔形式，包圆括号
        return f"({formatted})"

    # __cast__<template> — Pass 5 cast 解析后形式
    # 模板含 {x} 占位符（仅 1 个 arg = inner expr）
    if callee.startswith("__cast__"):
        template = callee[len("__cast__"):]
        if len(e.args) == 1:
            inner = emit_expr(e.args[0], ctx)
            formatted = template.replace("{x}", inner)
            return f"({formatted})"
        # 多 arg 退化：保留 callee 名（不应发生）
        return _sorry(f"__cast__ with !=1 arg: {len(e.args)}")

    # _mutate_ 前缀 → 去掉（v1 兼容）
    raw = callee
    if callee.startswith("_mutate_"):
        callee = callee[len("_mutate_"):]

    # functional update {obj with field := value}
    if callee == "_with" and len(e.args) == 3:
        obj = emit_expr(e.args[0], ctx)
        field_arg = e.args[1]
        # 优先 Lit(string) 取 raw（Pass 6 _build_record_update 用此形式），
        # fall-back 到 Var.name（兼容旧 emit）
        if isinstance(field_arg, Lit) and isinstance(field_arg.value, str):
            field = field_arg.value
        elif isinstance(field_arg, Var):
            field = field_arg.name
        else:
            field = emit_expr(field_arg, ctx)
        # std::pair 的 first/second 在 Lean 端是 fst/snd（Prod 投影）
        if field == "first":
            field = "fst"
        elif field == "second":
            field = "snd"
        val = emit_expr(e.args[2], ctx)
        return f"{{ {obj} with {field} := {val} }}"

    if callee in LEAN_BUILTINS:
        return apply(callee, args_str)
    if callee in FUNC_MAP:
        lean_name = FUNC_MAP[callee][0]
        # 阶段 G7：poly_convert 3-arg overload 派生（Pass 2b 仅处理顶层 Call，
        # 嵌套形态如 `Array.set! a i (poly_convert ...)` 需在 emit 时按 arity 派发）
        if callee == "poly_convert" and len(e.args) == 3:
            lean_name = "poly_convert3"
        # assign 2-arg: poly + eval_point map（vs 3-arg: poly + var + val）
        if callee == "assign" and len(e.args) == 2:
            lean_name = "assign2"
        # degree 2-arg: poly + main_var (vs 1-arg: poly only)
        if callee == "degree" and len(e.args) == 2:
            lean_name = "degree2"
        return apply(lean_name, args_str)
    _func_map_targets = {v[0] for v in FUNC_MAP.values()}
    if callee in _func_map_targets:
        return apply(callee, args_str)
    if callee in LEAN_STDLIB:
        lean_name = LEAN_STDLIB[callee]
        return apply(lean_name, args_str)
    if callee in NOOP_FUNCS:
        return args_str.split()[0] if args_str else "()"
    if callee in TRANSLATION_SCOPE:
        # 模板实例化：优先按 args[0] 类型匹配 callee 实例（caller_instance
        # 仅当无类型信息时回退）。
        # C++ 模板单态化按 arg 类型分派，caller 自身实例不一定 == callee 实例
        # （如 caller=__wang_leading_coeff_upoly 调 factorize(L)，L 是 MvPolyZZ
        # → 应 dispatch factorize_lex_ir 而非 factorize_upoly_ir）。
        suffixes = ctx.func_instances.get(callee, set())
        # arg-based 类型推断 → 实例后缀
        arg_suffix = None
        if e.args:
            arg_ty = getattr(e.args[0], 'ty', None)
            if isinstance(arg_ty, NamedType):
                if arg_ty.name in ("MvPolyZZ", "MvPolyZp", "Poly", "PolyZZ", "PolyZp"):
                    arg_suffix = "lex" if "lex" in suffixes else "grlex" if "grlex" in suffixes else None
                elif arg_ty.name in ("SparsePolyZZ", "SparsePolyZp", "UPZZ", "UPZp"):
                    arg_suffix = "upoly" if "upoly" in suffixes else None
        if arg_suffix and arg_suffix in suffixes:
            ir_name = f"{callee}_{arg_suffix}_ir"
        elif ctx.caller_instance and ctx.caller_instance in suffixes:
            ir_name = f"{callee}_{ctx.caller_instance}_ir"
        elif suffixes and "" not in suffixes:
            picked = sorted(suffixes)[0]
            ir_name = f"{callee}_{picked}_ir"
        else:
            ir_name = f"{callee}_ir"
        return apply(ir_name, args_str)
    # 已带 _ir 后缀（loop / lifted lambda）
    if callee.endswith("_ir"):
        return apply(callee, args_str)
    # _lambda_<host>_N / _loop_<host>_<id> — Call.callee 来自 base_name（无 _ir），
    # MIRFunc.lean_name 给它加了 _ir，所以这里也要加。
    if callee.startswith(("_lambda_", "_loop_")):
        ir_name = f"{callee}_ir"
        return apply(ir_name, args_str)
    # 含 "." 的方法名（CLASS_MAP 已映射）
    if "." in callee:
        return apply(callee, args_str)
    # 普通 ident
    if callee.isidentifier():
        return apply(callee, args_str)
    return _sorry(f"unknown callee: {raw}")


def emit_cast(e: Cast, ctx: EmitCtx) -> str:
    """Cast → Lean 类型转换表达式（查 CAST_TABLE，否则兜底 (e : T) 标注）。"""
    src, tgt = e.source_ty, e.target_ty
    inner = emit_expr(e.expr, ctx)
    # 同类型 / NoOp
    if src == tgt:
        return inner
    # 字面量 cast → 直接生成目标类型的字面量
    if isinstance(e.expr, Lit) and isinstance(tgt, BaseType):
        return f"({e.expr.value} : {tgt.value})"
    # BaseType → BaseType 查表
    if isinstance(src, BaseType) and isinstance(tgt, BaseType):
        tmpl = CAST_TABLE.get((src, tgt))
        if tmpl is not None:
            return tmpl.format(e=inner)
    # BaseType → NamedType("Int" / "ZZ"): 用 .toInt（Lean 4 Int64.toInt 等）
    # ZZ 是 abbrev := Int，等价。
    if isinstance(src, BaseType) and isinstance(tgt, NamedType) \
            and tgt.name in ("Int", "ZZ"):
        if src in (BaseType.INT64, BaseType.INT32):
            return f"({inner}).toInt"
        if src in (BaseType.UINT64, BaseType.UINT32):
            return f"(({inner}).toNat : Int)"
        if src == BaseType.NAT:
            return f"({inner} : Int)"
    # NamedType("Int" / "ZZ") → BaseType
    if isinstance(src, NamedType) and src.name in ("Int", "ZZ") \
            and isinstance(tgt, BaseType):
        if tgt == BaseType.INT64:
            return f"({inner}).toInt64"
        if tgt == BaseType.INT32:
            return f"({inner}).toInt32"
        if tgt in (BaseType.UINT64, BaseType.UINT32):
            return f"({inner}).toNat.{tgt.value.replace('UInt', 'toUInt')}"
        if tgt == BaseType.NAT:
            return f"({inner}).toNat"
    # NamedType ↔ BaseType: 兜底类型标注（Lean Coe 实例自动处理）
    if isinstance(tgt, (BaseType, NamedType)):
        return f"({inner} : {emit_type(tgt)})"
    # 其他兜底
    return f"({inner} : {emit_type(tgt)})"


# ============================================================
# 语句 emit（仅 LetStmt / RequireStmt / PhiStmt——MIR 唯一允许）
# ============================================================

def emit_stmt(s: MIRStmt, ctx: EmitCtx) -> str:
    """MIRStmt → Lean let-binding 行（含 indent）。"""
    pad = "  " * ctx.indent

    if isinstance(s, LetStmt):
        # An assert must already be an explicit RequireStmt by this point.
        if s.var.name.startswith("__sideeff") \
                and isinstance(s.value, CondExpr):
            branches = (s.value.then_e, s.value.else_e)
            if any(isinstance(x, Call) and isinstance(x.callee, str)
                   and x.callee in {"__assert_fail", "__assert_rtn", "__assert"}
                   for x in branches):
                raise ValueError("unlowered assert side effect")
        from pass8_raw import result_type
        ty_str = result_type(s.ty) if ctx.raw else emit_type(s.ty)
        # 上下文对齐：RHS 是 Lit 且 ty 与 LetStmt.ty 不一致 → 重标 Lit 类型对齐
        # （修上游 Pass 5 cast 缺失的 silent bug，如 RangeFor i 索引 Nat 但
        # Lit 标 Int32）
        value = s.value
        if isinstance(value, Lit) and isinstance(s.ty, BaseType) \
                and isinstance(value.ty, BaseType) and value.ty != s.ty:
            value = Lit(value=value.value, ty=s.ty)
        val_str = emit_expr(value, ctx)
        var_str = emit_var_name(s.var)
        # 阶段 G 收尾：unused var 加 `_` 前缀（Lean 4 unused linter 约定）
        # SSA 命名两态：(name, version) 与 lean_name `"name_version"` 都查
        is_used = (
            (s.var.name, s.var.version) in ctx.used_vars
            or (s.var.lean_name(), 0) in ctx.used_vars
        )
        if not is_used and not var_str.startswith("_"):
            var_str = f"_{var_str}"
        # 若类型是 sorry 或 unknown 残留，省略类型标注让 Lean 推断
        if "sorry" in ty_str:
            return f"{pad}let {var_str} := {val_str}"
        return f"{pad}let {var_str} : {ty_str} := {val_str}"

    if isinstance(s, RequireStmt):
        if ctx.raw:
            faults = {"assert": "RawFault.assertionFailure", "uniform_int_distribution": "RawFault.arithmeticDomain",
                      "UB-3 empty_container": "(RawFault.outOfBounds 0 0)"}
            if s.source not in faults:
                raise ValueError(f"unexpected detached obligation {s.source}")
            return f"{pad}if !({emit_expr(s.cond, ctx)}) then throw {faults[s.source]}"
        if not ctx.template:
            raise ValueError(f"obligation {s.source} requires RawExec or a proof emitter")
        if s.source not in {"UB-1 div_by_zero", "UB-2 array_oob", "UB-3 empty_container",
                            "UB cast: nonneg", "UB cast: fits_int32", "UB cast: fits_int64",
                            "assert", "uniform_int_distribution"}:
            raise ValueError(f"unsupported template condition: {s.source}")
        # Unconsumed template conditions must never form valid Lean.
        cond = emit_expr(s.cond, ctx)
        if s.source == "assert":
            return f"{pad}@cpp2lean_assert {cond}"
        return f"{pad}@cpp2lean_require ({s.name}): {cond}"

    if isinstance(s, PhiStmt):
        # PhiStmt 在 emit_cfg 中通过 merge BB lambda params 处理；
        # 不应单独 emit（S2 实现）。容错：注释占位
        var_str = emit_var_name(s.target)
        return f"{pad}-- phi {var_str} (handled at merge BB lambda)"

    return f"{pad}-- unhandled MIRStmt: {type(s).__name__}"


# ============================================================
# Param emit（用于 S3 emit_mirfunc）
# ============================================================

_anon_param_counter = [0]


def emit_param(p: HIRParam) -> str:
    """HIRParam → Lean 函数参数 `(name : T)`。空名给匿名占位（防 parse 错误）。"""
    name = p.name if p.name else f"_anon_{_anon_param_counter[0]}"
    if not p.name:
        _anon_param_counter[0] += 1
    return f"({_safe_ident(name)} : {emit_type(p.ty)})"


def emit_params(params: list[HIRParam], used_names: Optional[set[str]] = None, *, raw=False) -> str:
    """params → Lean 参数列表（空格分隔）。
    阶段 G 收尾：若提供 used_names（函数体中读到的 Var.name 集合），未读 param 加 `_` 前缀。"""
    if not params:
        return ""
    parts: list[str] = []
    for p in params:
        name = p.name if p.name else f"_anon_{_anon_param_counter[0]}"
        if not p.name:
            _anon_param_counter[0] += 1
        if used_names is not None and name and name not in used_names \
                and not name.startswith("_"):
            name = f"_{name}"
        from pass8_raw import result_type
        parts.append(f"({_safe_ident(name)} : {result_type(p.ty) if raw else emit_type(p.ty)})")
    return " ".join(parts)


# ============================================================
# S2: CFG / 终止子 emit
# ============================================================

def _emit_powmod_loop(f: MIRFunc, ctx: EmitCtx) -> str:
    """Keep the positive guard in scope across two single-phi diamonds.

    Only the proof shape is specialized. Read both arms, phi inputs, arithmetic
    and tail arguments from the CFG, including the actual UB-1 obligations.
    """
    def check(ok, what):
        if not ok:
            raise ValueError(f"{f.lean_name}: unsupported powmod {what}")

    seen = set()

    def take(index, term, *kinds):
        block = f.cfg.blocks.get(index)
        check(block is not None and index == block.bb_id and index not in seen
              and isinstance(block.terminator, term)
              and tuple(map(type, block.stmts)) == kinds, f"block {index}")
        seen.add(index)
        return block

    def diamond(branch, condition, term, *extra):
        yes = take(branch.then_bb, JumpTerm, LetStmt, LetStmt)
        no = take(branch.else_bb, JumpTerm)
        check(yes.terminator == no.terminator, "join")
        join = take(yes.terminator.target, term, PhiStmt, *extra)
        phi = join.stmts[0]
        check(set(phi.sources) == {yes.bb_id, no.bb_id}, "phi predecessors")
        lines = [f"    let {emit_var_name(phi.target)} : {emit_type(phi.ty)} :=",
                 f"      if {condition} then"]
        for arm in (yes, no):
            for stmt in arm.stmts:
                # No extra nested arithmetic or side-effect-only statements.
                v = stmt.value
                check((isinstance(v, BinOp) and v.op == "*" and v.ty == poly
                       and isinstance(v.lhs, Var) and isinstance(v.rhs, Var))
                      or (isinstance(v, Call) and v.callee == "__upoly_mod"
                          and len(v.args) == 2 and all(isinstance(a, Var) for a in v.args)),
                      "polynomial operation")
                lines.append(emit_stmt(stmt, replace(ctx, indent=4)))
            source = phi.sources[arm.bb_id]
            check(isinstance(source, Var), "phi input")
            lines.append("        " + emit_expr(source, ctx))
            if arm is yes:
                lines.append("      else")
        return join, lines

    zz, poly = NamedType("ZZ"), NamedType("SparsePolyZp")
    zero = Call("__ctor__(({a0}) : Int)", [Lit(0)], zz)
    two = Call("__ctor__(({a0}) : Int)", [Lit(2)], zz)

    def checked(op, expr, req):
        check(isinstance(expr, BinOp) and expr.op == op and expr.ty == zz
              and expr.site is None and expr.lhs == exponent and expr.rhs == two,
              f"{op} by two")
        check(req.source == "UB-1 div_by_zero" and req.name == "h_nonzero"
              and req.cond == BinOp("!=", expr.rhs, Lit(0, zz), BaseType.BOOL),
              f"{op} nonzero obligation")
        divisor = emit_expr(expr.rhs, ctx)
        proof = f"(⟨{divisor}, by decide⟩ : {{d : ZZ // d ≠ 0}}).val"
        return f"({emit_expr(expr.lhs, ctx)} {expr.op} {proof})"

    check(not f.requires and len(f.params) == 4 and f.params[0].name == "e_2", "signature")
    entry = take(f.cfg.entry, CondJumpTerm).terminator
    check(isinstance(entry.cond, BinOp) and isinstance(entry.cond.lhs, Var)
          and entry.cond.lhs.lean_name() == f.params[0].name
          and entry.cond.lhs.ty == f.params[0].ty == zz, "exponent parameter")
    exponent = entry.cond.lhs
    check(entry.cond == BinOp(">", exponent, zero, BaseType.BOOL), "positive guard")
    done = take(entry.else_bb, ReturnTerm)
    output = done.terminator.value
    check(isinstance(output, TupleExpr) and len(output.elems) == 2 and
          isinstance(output.elems[0], Lit) and isinstance(output.elems[1], Var), "exit")
    step = take(entry.then_bb, CondJumpTerm, RequireStmt)
    parity = step.terminator.cond
    check(isinstance(parity, BinOp) and parity.op == "!=" and parity.rhs == zero
          and parity.site is None and parity.ty == BaseType.BOOL, "parity")
    rem = checked("%", parity.lhs, step.stmts[0])
    half, result = diamond(step.terminator,
                           f"({rem} {parity.op} {emit_expr(parity.rhs, ctx)})",
                           CondJumpTerm, RequireStmt, LetStmt)
    _, req, assign = half.stmts
    div = checked("/", assign.value, req)
    check(assign.ty == zz and half.terminator.cond ==
          BinOp(">", assign.var, zero, BaseType.BOOL), "square guard")
    recur, base = diamond(half.terminator, emit_expr(half.terminator.cond, ctx), TailCallTerm)
    tail = recur.terminator
    check(tail.target_func == f.base_name and len(tail.args) == 4 and
          all(isinstance(arg, Var) for arg in tail.args) and tail.args[0] == assign.var,
          "recursive descent")
    check(seen == set(f.cfg.blocks), "unconsumed blocks")
    inner = replace(ctx, indent=2)
    return "\n".join([
        f"  if hpos : {emit_expr(entry.cond, ctx)} then", *result,
        f"    let {emit_var_name(assign.var)} : {emit_type(assign.ty)} := {div}", *base,
        emit_terminator(tail, recur.bb_id, inner), "  else",
        emit_terminator(done.terminator, done.bb_id, inner)])


def emit_cfg(cfg: CFG, base_indent: int = 1,
              caller_instance: str = "",
              func_instances: Optional[dict[str, set[str]]] = None,
              lifted_caps: Optional[dict[str, list[str]]] = None,
              aggregate: bool = False, optional_output: Optional[str] = None,
              powmod_loop: MIRFunc | None = None, raw: bool = False,
              template: bool = False, arities: dict[str, int] | None = None) -> str:
    """MIRFunc.cfg → Lean 函数体表达式（不含 def 头/尾）。

    算法（见 pass8_codegen 文档 S2）：
      1. 找 merge BBs（preds > 1）
      2. 后序排序 merge BBs（被调用者 → 调用者）
      3. emit `let bb_<id> := fun phi_targets => ...` 链
      4. emit entry BB inline（CondJumpTerm 拆 if-then-else，跳到 merge → bb_<id> args）
    """
    # 1. find merge BBs
    merge_bbs: set[int] = {
        bb_id for bb_id in cfg.blocks
        if bb_id != cfg.entry and len(cfg.preds.get(bb_id, [])) > 1
    }

    # 2. postorder DFS（successor first，自身后；这样 callee 先于 caller emit）
    visited: set[int] = set()
    postorder: list[int] = []

    def dfs(bb_id: int):
        if bb_id in visited:
            return
        visited.add(bb_id)
        for s in cfg.succs.get(bb_id, []):
            dfs(s)
        postorder.append(bb_id)

    dfs(cfg.entry)

    # 3 + 4. 构造 ctx 给所有 emit 函数共享
    # 阶段 G 收尾：扫描 cfg 收集所有 read 的 (var_name, version)，emit_stmt 据此
    # 给 unused LetStmt var 加 `_` 前缀（避免 Lean linter unused 警告）
    used: set[tuple[str, int]] = set()
    used_lean_names: set[str] = set()  # 也存 lean_name 形式（"name_ver"）
    def _scan_var_reads(e):
        if isinstance(e, Var):
            used.add((e.name, e.version))
            used_lean_names.add(e.lean_name())
            return
        if isinstance(e, (Lit, UnresolvedOp)) or e is None: return
        if isinstance(e, Cast):
            _scan_var_reads(e.expr); return
        if isinstance(e, BinOp):
            _scan_var_reads(e.lhs); _scan_var_reads(e.rhs); return
        if isinstance(e, UnaryOp):
            _scan_var_reads(e.operand); return
        if isinstance(e, CondExpr):
            _scan_var_reads(e.cond); _scan_var_reads(e.then_e); _scan_var_reads(e.else_e); return
        if isinstance(e, FieldAccess):
            _scan_var_reads(e.obj); return
        if isinstance(e, ArrayAccess):
            _scan_var_reads(e.arr); _scan_var_reads(e.idx); return
        if isinstance(e, Call):
            if isinstance(e.callee, Var): _scan_var_reads(e.callee)
            for a in e.args: _scan_var_reads(a)
            return
        if isinstance(e, (TupleExpr, ArrayLit)):
            for x in e.elems: _scan_var_reads(x)
            return
    for bb in cfg.blocks.values():
        for s in bb.stmts:
            if isinstance(s, LetStmt):
                _scan_var_reads(s.value)
            elif isinstance(s, RequireStmt) and s.source == "assert":
                # Keep the original SSA name for checked assertion operands.
                _scan_var_reads(s.cond)
            elif isinstance(s, PhiStmt):
                for src in s.sources.values():
                    _scan_var_reads(src)
        t = bb.terminator
        if isinstance(t, ReturnTerm) and t.value is not None:
            _scan_var_reads(t.value)
        elif isinstance(t, CondJumpTerm):
            _scan_var_reads(t.cond)
        elif isinstance(t, TailCallTerm):
            for a in t.args: _scan_var_reads(a)

    ctx = EmitCtx(indent=base_indent, cfg=cfg, merge_bbs=merge_bbs,
                   caller_instance=caller_instance,
                   func_instances=func_instances or {},
                   lifted_caps=lifted_caps or {},
                   used_vars=used, aggregate=aggregate, optional_output=optional_output,
                   raw=raw, template=template, arities=arities or {})
    # 把 lean_name 形式（"name_ver"）也追加到 used_vars 集中（key=("name_ver", 0)
    # 与 (name, ver) 二选一匹配 emit_stmt 的 lookup 即可）
    for lname in used_lean_names:
        used.add((lname, 0))

    if powmod_loop is not None:
        return _emit_powmod_loop(powmod_loop, ctx)

    # 顺序：先 emit 所有 merge BB lambdas（被调用者后序），再 emit entry
    # BB inline。Merge BB body 引用 caller-scope vars 通过 Lean 闭包捕获——
    # 但 caller-scope vars 必须在 lambda 定义点之前可见。由于 Pass 8 emit_cfg
    # 把 entry stmts 放在 merge lambdas 之后，Lean 闭包看不到。
    #
    # 妥协方案：用 `let rec` 风格——不可行 (Lean 4 let rec 限制)。
    # 实战方案：把 merge BB 的 body 中引用的 caller-scope free vars 作为
    # lambda 隐式参数（emit_merge_lambda 自己分析）。
    merge_lines: list[str] = []
    for bb_id in postorder:
        if bb_id in merge_bbs:
            merge_lines.append(emit_merge_lambda(bb_id, ctx))

    entry_lines = emit_bb_inline(cfg.entry, ctx)

    parts: list[str] = []
    for ml in merge_lines:
        parts.append(ml)
    parts.append(entry_lines)
    body = "\n".join(parts)
    if template:
        check_template_conditions(cfg, ctx, body)
    return body


def check_template_conditions(cfg, ctx, body):
    """Do not lose or duplicate requirements while hoisting join blocks."""
    from collections import Counter

    expected = Counter(emit_stmt(stmt, ctx).strip()
                       for block in cfg.blocks.values() for stmt in block.stmts
                       if isinstance(stmt, RequireStmt))
    actual = Counter(line.strip() for line in body.splitlines()
                     if line.lstrip().startswith("@cpp2lean_"))
    if expected != actual:
        raise ValueError(f"template conditions changed: missing {expected-actual}, extra {actual-expected}")


def emit_merge_lambda(bb_id: int, ctx: EmitCtx) -> str:
    """合并块 → `let bb_<id> := fun (free_vars...) (phi_targets...) => <body>`。

    free_vars: body 引用但未在 body 中定义的 Var（caller-scope 引用）—— Pass 8
    自己分析。Lean 闭包语义+词法作用域：merge lambda 在 entry stmts 之前 emit，
    若不显式传 free vars 则 caller scope vars 不可见。
    phi_targets: BB 开头连续 PhiStmt 的 target Var。
    """
    assert ctx.cfg is not None
    bb = ctx.cfg.blocks[bb_id]
    phi_targets: list[Var] = []
    for s in bb.stmts:
        if isinstance(s, PhiStmt):
            phi_targets.append(s.target)
        else:
            break
    # 计算 free vars: body 引用且未定义在 body / phi_targets 中的 Var
    free_vars = _compute_merge_free_vars(bb_id, phi_targets, ctx)
    ctx.merge_free_vars[bb_id] = free_vars  # type: ignore[attr-defined]

    pad = "  " * ctx.indent
    all_params = free_vars + phi_targets
    if all_params:
        params_str = " ".join(emit_var_name(v) for v in all_params)
        header = f"{pad}let bb_{bb_id} := fun {params_str} =>"
    else:
        header = f"{pad}let bb_{bb_id} := (fun _ : Unit =>"
    inner_ctx = replace(ctx, indent=ctx.indent + 1)
    if ctx.raw:
        header += " do"
    body = emit_bb_inline(bb_id, inner_ctx)
    if not all_params:
        return f"{header}\n{body}\n{pad}) ()"
    return f"{header}\n{body}"


def _compute_merge_free_vars(bb_id: int, phi_targets: list[Var],
                               ctx: EmitCtx) -> list[Var]:
    """递归扫描 merge BB 及其后继 (chain reachable until next merge or return)
    收集所有 Var 引用减去 body-local-defs 减去 phi_targets。
    """
    assert ctx.cfg is not None

    # 1. 收集 body-local defs（本 BB + 单前驱链 reachable 的 BB 的 Let/Phi 目标）
    local_defs: set[tuple[str, int]] = set()
    reads: list[Var] = []
    seen: set[int] = set()

    def visit(b_id: int):
        if b_id in seen:
            return
        seen.add(b_id)
        bb = ctx.cfg.blocks[b_id]
        for s in bb.stmts:
            if isinstance(s, PhiStmt):
                local_defs.add((s.target.name, s.target.version))
                # phi sources 不算 reads——它们由调用方传入（lambda args）
                continue
            if isinstance(s, LetStmt):
                _collect_var_reads(s.value, reads)
                local_defs.add((s.var.name, s.var.version))
                continue
            if isinstance(s, RequireStmt):
                _collect_var_reads(s.cond, reads)
        # terminator
        t = bb.terminator
        # 当 jump target 是 merge BB，源 BB 的 emit_jump_to 会调用
        # `bb_<target> <free_vars> <phi_sources>`——这些都是源 BB 的 reads。
        # 必须显式收集：a) target 的 free_vars (postorder 已计算)
        #              b) target.stmts 的 PhiStmt.sources[b_id]
        def _collect_merge_call(target_bb: int):
            if target_bb not in ctx.merge_bbs:
                return
            tgt_free = ctx.merge_free_vars.get(target_bb, [])
            for fv in tgt_free:
                reads.append(fv)
            tgt_block = ctx.cfg.blocks.get(target_bb)
            if tgt_block is None:
                return
            for s in tgt_block.stmts:
                if isinstance(s, PhiStmt):
                    src_v = s.sources.get(b_id)
                    if src_v is not None:
                        _collect_var_reads(src_v, reads)
                else:
                    break

        if isinstance(t, ReturnTerm) and t.value is not None:
            _collect_var_reads(t.value, reads)
        elif isinstance(t, JumpTerm):
            _collect_merge_call(t.target)
        elif isinstance(t, CondJumpTerm):
            _collect_var_reads(t.cond, reads)
            _collect_merge_call(t.then_bb)
            _collect_merge_call(t.else_bb)
        elif isinstance(t, TailCallTerm):
            for a in t.args:
                _collect_var_reads(a, reads)
        # 递归后继：所有非 merge 单前驱（被 inline 进本 BB 的链）。
        # 旧实现仅在 top-level (b_id == bb_id) 时递归，导致深层 inline BB 的
        # 终止子 jump 到 merge BB 时未收集 target 的 free_vars/phi sources。
        for succ in ctx.cfg.succs.get(b_id, []):
            if succ in ctx.merge_bbs:
                continue
            visit(succ)

    visit(bb_id)
    # 加入 phi_targets 到 local_defs（它们也是 lambda 参数）
    for v in phi_targets:
        local_defs.add((v.name, v.version))

    # 2. 过滤 reads → free（不在 local_defs 且不是合成名）
    free: list[Var] = []
    seen_free: set[tuple[str, int]] = set()
    for v in reads:
        key = (v.name, v.version)
        if key in local_defs:
            continue
        if key in seen_free:
            continue
        # 跳过 _lambda_/_loop_ 函数引用（它们是顶层 def 引用，不是 caller var）
        if v.name.startswith(("_lambda_", "_loop_")):
            continue
        seen_free.add(key)
        free.append(v)
    return free


def _collect_var_reads(e, out: list) -> None:
    """递归收集 expr 中的 Var 引用。"""
    if e is None: return
    if isinstance(e, Var):
        # 阶段 G+ 修复：__default_init__ 是 Pass 7 sentinel（emit 为 Lean default 关键字），
        # 不应被收集为 merge BB free var
        if e.name == "__default_init__":
            return
        out.append(e); return
    if isinstance(e, (Lit, UnresolvedOp)):
        return
    if isinstance(e, Cast):
        _collect_var_reads(e.expr, out); return
    if isinstance(e, BinOp):
        _collect_var_reads(e.lhs, out); _collect_var_reads(e.rhs, out); return
    if isinstance(e, UnaryOp):
        _collect_var_reads(e.operand, out); return
    if isinstance(e, CondExpr):
        _collect_var_reads(e.cond, out)
        _collect_var_reads(e.then_e, out)
        _collect_var_reads(e.else_e, out); return
    if isinstance(e, FieldAccess):
        _collect_var_reads(e.obj, out); return
    if isinstance(e, ArrayAccess):
        _collect_var_reads(e.arr, out); _collect_var_reads(e.idx, out); return
    if isinstance(e, Call):
        for a in e.args: _collect_var_reads(a, out)
        return
    if isinstance(e, (TupleExpr, ArrayLit)):
        for x in e.elems: _collect_var_reads(x, out)
        return


def emit_bb_inline(bb_id: int, ctx: EmitCtx) -> str:
    """BB stmts（跳过开头 PhiStmt）+ terminator → Lean 表达式（多行字符串）。"""
    assert ctx.cfg is not None
    bb = ctx.cfg.blocks[bb_id]
    pad = "  " * ctx.indent
    lines: list[str] = []
    seen_non_phi = False
    for s in bb.stmts:
        if isinstance(s, PhiStmt) and not seen_non_phi:
            continue  # phi 在 merge lambda params 中处理
        seen_non_phi = True
        if isinstance(s, RequireStmt):
            lines.append(emit_stmt(s, ctx))
            continue
        if isinstance(s, LetStmt):
            if ctx.aggregate and isinstance(s.value, UnknownExpr) and s.value.kind == "CXXThrowExpr":
                if ctx.raw:
                    lines.append(f"{pad}throw .arithmeticOverflow")
                    return "\n".join(lines)
                # A throw exits this block. The strict caller maps it to RawFault.
                raise ValueError("C++ throw requires RawExec")
            lines.append(emit_stmt(s, ctx))
            continue
        # 不应到这（PhiStmt 在 phi 段后已 break；其它 MIRStmt 不允许）
        lines.append(f"{pad}-- unhandled stmt in MIR body: {type(s).__name__}")

    # terminator
    term_str = emit_terminator(bb.terminator, bb_id, ctx)
    lines.append(term_str)
    return "\n".join(lines)


def emit_terminator(t, src_bb_id: int, ctx: EmitCtx) -> str:
    """Terminator → Lean 表达式片段（多行；首行已含 ctx.indent 缩进）。"""
    pad = "  " * ctx.indent
    if isinstance(t, JumpTerm):
        return emit_jump_to(t.target, src_bb_id, ctx)
    if isinstance(t, CondJumpTerm):
        if (ctx.optional_output and isinstance(t.cond, Cast)
                and t.cond.cast_kind == "PointerToBoolean"
                and isinstance(t.cond.expr, Var) and t.cond.expr.name == ctx.optional_output):
            # Both branches join the same continuation. Only the true arm
            # writes through the pointer. Return the write as an optional value.
            yes, no = ctx.cfg.blocks[t.then_bb], ctx.cfg.blocks[t.else_bb]
            write = yes.stmts[0].value if len(yes.stmts) == 1 and isinstance(yes.stmts[0], LetStmt) else None
            if not (isinstance(write, Call) and write.callee == "__write__" and len(write.args) == 2
                    and isinstance(write.args[0], UnaryOp) and write.args[0].op == "*"
                    and write.args[0].operand == t.cond.expr and not no.stmts
                    and isinstance(write.args[1], Var) and write.args[1].ty == t.cond.expr.ty.elem
                    and isinstance(yes.terminator, JumpTerm) and yes.terminator == no.terminator):
                raise ValueError("unsupported optional pointer output control flow")
            join = yes.terminator.target
            when_set = emit_jump_to(join, t.then_bb, ctx).strip()
            when_null = emit_jump_to(join, t.else_bb, ctx).strip()
            if when_set != when_null:
                raise ValueError("optional output changes the continuation")
            flag = emit_var_name(t.cond.expr)
            value = emit_expr(write.args[1], ctx)
            if ctx.raw:
                return f"{pad}pure ((← {when_set}), if {flag} then some {value} else none)"
            return f"{pad}({when_set}, if {flag} then some {value} else none)"
        cond_str = emit_expr(t.cond, ctx)
        # 子分支缩进 +1
        inner_ctx = replace(ctx, indent=ctx.indent + 1)
        then_str = emit_jump_to(t.then_bb, src_bb_id, inner_ctx)
        else_str = emit_jump_to(t.else_bb, src_bb_id, inner_ctx)
        return (f"{pad}if {cond_str} then\n"
                f"{then_str}\n"
                f"{pad}else\n"
                f"{else_str}")
    if isinstance(t, ReturnTerm):
        if ctx.raw:
            return f"{pad}pure ({emit_expr(t.value, ctx) if t.value is not None else '()'})"
        if t.value is None:
            return f"{pad}()"
        return f"{pad}{emit_expr(t.value, ctx)}"
    if isinstance(t, TailCallTerm):
        # target_func 是 base_name（如 `_loop_<host>_<id>`），需加 `_ir` 后缀
        callee = f"{t.target_func}_ir"
        if not t.args:
            return f"{pad}{callee}"
        args_str = " ".join(_paren(emit_expr(a, ctx)) for a in t.args)
        return f"{pad}{callee} {args_str}"
    return f"{pad}{_sorry(f'unhandled terminator: {type(t).__name__}')}"


# ============================================================
# S3: MIRFunc / 文件级 emit
# ============================================================

def _collect_used_names_in_cfg(cfg: 'CFG', raw=False) -> set[str]:
    """扫描 cfg 收集所有被读取的 Var 名称（含版本 lean_name）。
    阶段 G：emit_params 用这个判断 param 是否 unused。
    RawExec 收集实际执行的 RequireStmt 操作数，模板中的派生条件复用原表达式。
    注：仅当 Var.version=0 时把 e.name 加入 used（param 是 version=0 形态）；
    Var.version>0 加 lean_name（"name_ver"）。这样区分 param `r` 与 SSA `r_1`。"""
    used: set[str] = set()
    def _scan(e):
        if e is None: return
        if isinstance(e, Var):
            if e.version == 0:
                used.add(e.name)
            used.add(e.lean_name())
            return
        if isinstance(e, (Lit, UnresolvedOp)): return
        if isinstance(e, Cast):
            _scan(e.expr); return
        if isinstance(e, BinOp):
            _scan(e.lhs); _scan(e.rhs); return
        if isinstance(e, UnaryOp):
            _scan(e.operand); return
        if isinstance(e, CondExpr):
            _scan(e.cond); _scan(e.then_e); _scan(e.else_e); return
        if isinstance(e, FieldAccess):
            _scan(e.obj); return
        if isinstance(e, ArrayAccess):
            _scan(e.arr); _scan(e.idx); return
        if isinstance(e, Call):
            if isinstance(e.callee, Var): _scan(e.callee)
            for a in e.args: _scan(a)
            return
        if isinstance(e, (TupleExpr, ArrayLit)):
            for x in e.elems: _scan(x)
    for bb in cfg.blocks.values():
        for s in bb.stmts:
            if isinstance(s, LetStmt):
                _scan(s.value)
            elif raw and isinstance(s, RequireStmt):
                _scan(s.cond)
            elif isinstance(s, PhiStmt):
                for src in s.sources.values(): _scan(src)
        t = bb.terminator
        if isinstance(t, ReturnTerm) and t.value is not None: _scan(t.value)
        elif isinstance(t, CondJumpTerm): _scan(t.cond)
        elif isinstance(t, TailCallTerm):
            for a in t.args: _scan(a)
    return used


def _get_loop_termination_measure(f: MIRFunc) -> Optional[str]:
    """检测循环函数是否可以用 `def` + `termination_by` 代替 `partial def`。
    
    要求：
      - 函数名以 `_loop_` 开头
      - 第一个参数是 `Nat`（循环索引）
      - 存在一个参数是 Array/SparsePolyZp/SparsePolyZZ（被遍历的容器）
    
    返回 `termination_by` 的度量表达式字符串，或 None（不可用）。
    """
    if f.base_name == "_loop___select_prime_upoly_2":
        # A skipped prime advances the enumerator without incrementing tried.
        # Strict lowering supplies the two-component measure instead.
        return None
    if f.base_name == "_loop___ddf_Zp_0":
        return "ddfWellFoundedMeasure f_star_2 d_2"
    if f.base_name == HENSEL_COUNTER:
        return "(a_target.toInt - i_2.toInt).toNat"
    if f.base_name == "_loop___upoly_powmod_0":
        return "upolyPowmodWellFoundedMeasure e_2"
    if f.base_name == "_loop_to_upoly_0":
        return "(i_2.toInt + 1).toNat"
    if f.base_name == "_loop_inv_prime_0":
        return "c_3.toNat"
    if f.base_name == "_loop___strip_0":
        return "Array.size this_1._coeffs"
    if f.base_name == "_loop_divrem_0":
        return "r_len_1 - i_2"
    if f.base_name == "_loop_divrem_1":
        return "(d_1.toInt - j_2.toInt + 1).toNat"
    if f.base_name == "_loop_divrem_2":
        return "(i_5.toInt + 1).toNat"
    if f.base_name == "_loop_divrem_3":
        return "(d_1.toInt - i_8.toInt).toNat"
    if not f.base_name.startswith("_loop_"):
        return None
    if len(f.params) < 2:
        return None
    # 第一个参数必须是 Nat（循环索引）
    if not (isinstance(f.params[0].ty, BaseType) and f.params[0].ty == BaseType.NAT):
        return None
    idx_name = f.params[0].name
    # 找容器参数：按命名约定 __rangefor_cont_*，或第二个 array-like 参数
    cont_name = None
    for p in f.params:
        if p.name.startswith("__rangefor_cont_"):
            cont_name = p.name
            break
        # 对 ArrayType、NamedType("SparsePolyZp"/"SparsePolyZZ") 都支持
        if isinstance(p.ty, ArrayType):
            cont_name = cont_name or p.name
        elif isinstance(p.ty, NamedType) and p.ty.name in ("SparsePolyZp", "SparsePolyZZ", "MvPolyZZ", "MvPolyZp"):
            cont_name = cont_name or p.name
    if cont_name is None:
        return None
    # 使用第二个参数（通常是被遍历的容器）的 .size 作为界
    return f"Array.size {cont_name} - {idx_name}"


_STRICT_TOTAL_ENTRIES = {
    "__make_zp",
    "__upoly_make_monic",
    "__upoly_mod",
    "__upoly_powmod",
    "__upoly_subtract_x",
    "__ddf_Zp",
    "dense_upoly_zp_deg",
    "dense_upoly_zp_lead",
    "dense_upoly_zp_nmod_mul",
    "dense_upoly_zp_nmod_inv",
    "dense_upoly_zp_scalar_mul",
    "dense_upoly_zp_to_upoly",
    "__polynomial_GCD",
    "polynomial_GCD",
    "inv_prime",
    "dense_upoly_zp___preinvert_limb",
    "dense_upoly_zp___precompute",
    "dense_upoly_zp__umul128",
    "dense_upoly_zp__add_carry3",
    "dense_upoly_zp__lll_mod_preinv",
    "dense_upoly_zp_empty",
    "dense_upoly_zp___strip",
    "dense_upoly_zp_default",
    "dense_upoly_zp_of_prime",
    "dense_upoly_zp_of_sparse",
    "dense_upoly_zp_divrem_nonalias",
}


def _is_strict_total_entry(f: MIRFunc) -> bool:
    """Non-recursive C++ entries whose complete call closure is emitted as
    total definitions for the strict DDF L1 path."""
    return f.base_name in _STRICT_TOTAL_ENTRIES


def _check_output_pointer(cfg: CFG, pointer: HIRParam) -> None:
    """Accept one unconditionally reached, guarded write of a local value."""
    from dataclasses import fields, is_dataclass

    def mentions(node):
        if isinstance(node, Var):
            return int(node.name == pointer.name)
        if isinstance(node, dict):
            node = node.values()
            return sum(map(mentions, node))
        if isinstance(node, (list, tuple)):
            return sum(map(mentions, node))
        if is_dataclass(node):
            return sum(mentions(getattr(node, f.name)) for f in fields(node))
        return 0

    # Before the guard, even a single branch could bypass the assignment.
    current = cfg.entry
    seen = set()
    while current not in seen and current in cfg.blocks:
        seen.add(current)
        term = cfg.blocks[current].terminator
        if isinstance(term, JumpTerm):
            current = term.target
            continue
        if (isinstance(term, CondJumpTerm) and isinstance(term.cond, Cast)
                and term.cond.cast_kind == "PointerToBoolean"
                and term.cond.expr == Var(pointer.name, ty=pointer.ty)
                and term.then_bb != term.else_bb
                and mentions(cfg.blocks) == 2):
            # emit_terminator also checks the matching dereference, shared
            # continuation and identical arguments at the join.
            return
        break
    raise ValueError("unsupported optional pointer output uses or early return")


def emit_mirfunc(f: MIRFunc,
                  func_instances: Optional[dict[str, set[str]]] = None,
                  lifted_caps: Optional[dict[str, list[str]]] = None,
                  *, aggregate: bool = False, partial: bool = False,
                  raw: bool = False, template: bool = False,
                  arities: dict[str, int] | None = None) -> str:
    """单个 MIRFunc → 顶层 `partial def` 或 `def ... termination_by`。"""
    if f.requires:
        raise ValueError(f"{f.lean_name}: detached function obligations")
    if f.base_name == HENSEL_COUNTER:
        from pass8_counters import emit_hensel
        return emit_hensel(f)
    if f.base_name == CHECKED_COUNTERS["__vanhoeij_try_recombine"][1]:
        from pass8_counters import emit_diagonal
        return emit_diagonal(f)
    if f.inline_checks and not raw and f.base_name != "__upoly_mod":
        raise ValueError(f"{f.lean_name}: pure emitter would drop inline checks")
    if f.base_name in ("__vanhoeij_full_precision", FULL_COUNTER):
        raise ValueError(f"{f.lean_name}: use the checked full precision emitter")
    if f.checked_sites is not None:
        raise ValueError(f"{f.lean_name}: use the checked emitter")
    if raw and (template or not f.cfg):
        raise ValueError(f"{f.lean_name}: invalid raw emission request")
    used_in_body = _collect_used_names_in_cfg(f.cfg, raw) if f.cfg is not None else set()
    optional_output = None
    if any(name == f.base_name for name, _ in OPTIONAL_OUTPUT_TYPES):
        output = OPTIONAL_OUTPUT_TYPES.get((f.base_name, len(f.params)))
        if output is None or f.params[-1].ty != PtrType(output) or f.cfg is None:
            raise ValueError("expected a mutable optional output pointer")
        pointer = f.params[-1]
        _check_output_pointer(f.cfg, pointer)
        optional_output = pointer.name
        params = [*f.params[:-1], replace(pointer, ty=BaseType.BOOL)]
        f = replace(f, params=params, ret_ty=PairType(f.ret_ty, OptionType(output)))
    sig_params = emit_params(f.params, used_names=used_in_body, raw=raw)
    sig_params_str = f" {sig_params}" if sig_params else ""
    if f.base_name in ("_loop_divrem_1", "_loop_divrem_2"):
        sig_params_str += (
            " (h_d_lt_max : d_1.toInt < 9223372036854775807)")
    elif f.base_name == "dense_upoly_zp_divrem_nonalias":
        sig_params_str += (
            " (h_d_lt_max : (dense_upoly_zp_deg_ir B).toInt < "
            "9223372036854775807)")
    ret_ty = emit_type(f.ret_ty)
    if raw:
        ret_ty = f"RawExec ({ret_ty})"
    term = None if partial else _get_loop_termination_measure(f)
    if term is not None or _is_strict_total_entry(f):
        sig = f"def {f.lean_name}{sig_params_str} : {ret_ty} :="
    else:
        sig = f"partial def {f.lean_name}{sig_params_str} : {ret_ty} :="
    if f.cfg is None:
        raise ValueError(f"{f.lean_name}: no CFG to check")
    if raw:
        sig += " do"
    body = emit_cfg(f.cfg, base_indent=1, raw=raw, template=template, arities=arities,
                     caller_instance=f.instance_suffix,
                     func_instances=func_instances or {},
                     lifted_caps=lifted_caps or {}, aggregate=aggregate,
                     optional_output=optional_output,
                     powmod_loop=f if f.base_name == "_loop___upoly_powmod_0" else None)
    if f.base_name == "_loop___ddf_Zp_0":
        # The source loop has two recursive edges and terminates by the DDF
        # invariant, not by a syntactic range counter.  Keep the emitted MIR
        # body unchanged except for routing self tail-calls through a guarded
        # well-founded recursive edge.
        recursive_name = f.lean_name
        body = body.replace(f"{recursive_name} ", "recur ")
        recur = (
            "  let recur := fun d_next f_star_next h_next result_next p_next =>\n"
            "    if hdec : ddfWellFoundedMeasure f_star_next d_next <\n"
            "        ddfWellFoundedMeasure f_star_2 d_2 then\n"
            f"      {recursive_name} d_next f_star_next h_next result_next p_next\n"
            "    else\n"
            "      default\n")
        if raw:
            recur = recur.replace("      default", "      throw .assertionFailure")
        body = recur + body
    elif f.base_name == "_loop___upoly_subtract_x_0":
        # Keep the CFG continuations (and hence the generated induction
        # principle) but make descent evidence an explicit erased argument.
        # The source bounds guard is threaded through the continuations, so
        # the recursive edge is total without a runtime fallback.
        recursive_name = f.lean_name
        body = body.replace(f"{recursive_name} ", "recur ")
        body = body.replace(
            "  let bb_3 := fun __rangefor_idx_0_2 __rangefor_cont_0_1 p inserted_5 result_5 =>",
            "  let bb_3 := fun __rangefor_idx_0_2 __rangefor_cont_0_1 p "
            "inserted_5 result_5 hdec =>")
        body = body.replace(
            "    recur __rangefor_idx_0_3 inserted_5 result_5 __rangefor_cont_0_1 p",
            "    recur __rangefor_idx_0_3 inserted_5 result_5 "
            "__rangefor_cont_0_1 p hdec")
        body = body.replace(
            "  let bb_13 := fun __rangefor_idx_0_2 __rangefor_cont_0_1 p result_7 =>",
            "  let bb_13 := fun __rangefor_idx_0_2 __rangefor_cont_0_1 p result_7 "
            "hdec =>")
        body = body.replace(
            "    bb_3 __rangefor_idx_0_2 __rangefor_cont_0_1 p inserted_6 result_7",
            "    bb_3 __rangefor_idx_0_2 __rangefor_cont_0_1 p inserted_6 result_7 hdec")
        body = body.replace(
            "  let bb_7 := fun term_1 p __rangefor_idx_0_2 __rangefor_cont_0_1 inserted_4 result_4 =>",
            "  let bb_7 := fun term_1 p __rangefor_idx_0_2 __rangefor_cont_0_1 "
            "inserted_4 result_4 hdec =>")
        body = body.replace(" p result_6\n", " p result_6 hdec\n")
        body = body.replace(" p result_4\n", " p result_4 hdec\n")
        body = body.replace(" p inserted_4 result_8\n", " p inserted_4 result_8 hdec\n")
        body = body.replace(
            "  if (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then",
            "  if hidx : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then")
        body = body.replace(" inserted_3 result_3\n", " inserted_3 result_3 (by omega)\n")
        body = body.replace(" inserted_2 result_2\n", " inserted_2 result_2 (by omega)\n")
        edges = [line.strip() for line in body.splitlines() if line.strip().startswith("recur ")]
        if len(edges) != 1 or not edges[0].endswith(" hdec") or "if hidx :" not in body:
            raise ValueError("subtract_x recursive edge lacks descent evidence")
        recur = (
            "  let recur := fun idx_next inserted_next result_next cont_next p_next "
            "(hdec : Array.size cont_next - idx_next < "
            "Array.size __rangefor_cont_0_1 - __rangefor_idx_0_2) =>\n"
            f"    {recursive_name} idx_next inserted_next result_next cont_next p_next\n")
        if raw:
            recur += "  let bound := Array.size __rangefor_cont_0_1 - __rangefor_idx_0_2\n"
            body = body.replace(" hdec => do", " (hdec : Array.size __rangefor_cont_0_1 - (__rangefor_idx_0_2 + 1) < bound) => do")
            body = body.replace("(by omega)", "(by unfold bound; omega)")
        body = recur + body
    elif f.base_name == "_loop_to_upoly_0":
        # Inline the MIR continuation beneath the loop guard.  Leaving the
        # recursive call inside a separately emitted lambda loses the fact
        # that its counter is the guarded loop counter, which is precisely
        # the evidence required by the well-founded termination proof.
        body = body.replace(
            "  let bb_7 := fun i_2 this result_4 =>\n"
            "    let i_3 : Int64 := (i_2 - (1 : Int64))\n"
            f"    {f.lean_name} i_3 result_4 this\n",
            "")
        body = body.replace(
            "  if (i_2 >= (0 : Int64)) then",
            "  if h_nonneg : (i_2 >= (0 : Int64)) then")
        body = body.replace(
            "      bb_7 i_2 this result_3",
            "      let i_3 : Int64 := (i_2 - (1 : Int64))\n"
            f"      {f.lean_name} i_3 result_3 this")
        body = body.replace(
            "      bb_7 i_2 this result_2",
            "      let i_3 : Int64 := (i_2 - (1 : Int64))\n"
            f"      {f.lean_name} i_3 result_2 this")
    elif f.base_name == "_loop_inv_prime_0":
        body = body.replace(
            "  if (c_3 != 0) then",
            "  if h_c_nonzero : (c_3 != 0) then")
    elif f.base_name == "_loop___strip_0":
        body = body.replace(
            "  if ((! (Array.isEmpty this_1._coeffs)) &&",
            "  if h_strip : ((! (Array.isEmpty this_1._coeffs)) &&")
    elif f.base_name == "_loop_divrem_2":
        body = body.replace(
            "  if (i_5 >= (0 : Int64)) then",
            "  if h_nonneg : (i_5 >= (0 : Int64)) then")
        body = body.replace(
            "(_loop_divrem_1_ir j_1 R3_4 B c_1 d_1 i_5)",
            "(_loop_divrem_1_ir j_1 R3_4 B c_1 d_1 i_5 h_d_lt_max)")
        # BB numbers and SSA suffixes legitimately change when the preceding
        # alias branch is specialized away.  Thread the guard evidence through
        # the generated continuation by its structural shape, not by one
        # snapshot's number.
        bb_match = re.search(r"^  let (bb_[0-9]+) := fun (.+) =>$", body,
                             flags=re.MULTILINE)
        if bb_match is None:
            raise RuntimeError("divrem descending loop continuation missing")
        bb_name = bb_match.group(1)
        continuation = re.compile(
            rf"^  let {bb_name} := fun .+ =>\n"
            rf"    let i_6 : Int64 := \(i_5 - \(1 : Int64\)\)\n"
            rf"    {re.escape(f.lean_name)} i_6 .+\n",
            flags=re.MULTILINE)
        body, removed = continuation.subn("", body, count=1)
        if removed != 1:
            raise RuntimeError("divrem descending continuation shape changed")
        rewritten = []
        for line in body.splitlines():
            stripped = line.strip()
            if stripped.startswith(f"{bb_name} "):
                indent = line[:len(line) - len(line.lstrip())]
                args = stripped.split()[1:]
                if len(args) != 10:
                    raise RuntimeError(
                        f"divrem continuation arity changed: {stripped}")
                _, q, b, r, d, inv, norm, p, pinv, r3 = args
                rewritten.append(
                    f"{indent}let i_6 : Int64 := (i_5 - (1 : Int64))")
                rewritten.append(
                    f"{indent}{f.lean_name} i_6 {r3} {q} {b} {r} {d} "
                    f"{inv} {norm} {p} {pinv} h_d_lt_max")
            else:
                rewritten.append(line)
        body = "\n".join(rewritten)
    elif f.base_name == "_loop_divrem_3":
        body = body.replace(
            "  if (i_8 < d_1) then",
            "  if h_lt : (i_8 < d_1) then")
    elif f.base_name == "_loop_divrem_1":
        body = body.replace(
            "  if (j_2 <= d_1) then",
            "  if h_le : (j_2 <= d_1) then")
        body = body.replace(
            f"{f.lean_name} j_3 R3_6 B c_1 d_1 i_5",
            f"{f.lean_name} j_3 R3_6 B c_1 d_1 i_5 h_d_lt_max")
    elif f.base_name == "dense_upoly_zp_divrem_nonalias":
        body = body.replace(
            "(_loop_divrem_2_ir i_4 R3_2 Q_6 B R_4 d_1 inv_lc_1 norm_1 p_1 pinv_1)",
            "(_loop_divrem_2_ir i_4 R3_2 Q_6 B R_4 d_1 inv_lc_1 norm_1 "
            "p_1 pinv_1 (by simpa [d_1] using h_d_lt_max))")
        if "h_d_lt_max))" not in body:
            body = body.replace(
                " p_1 pinv_1)",
                " p_1 pinv_1 (by simpa [d_1] using h_d_lt_max))", 1)
    if term is not None:
        if f.base_name == "_loop___ddf_Zp_0":
            decreasing = "\ndecreasing_by exact hdec"
        elif f.base_name == "_loop___upoly_powmod_0":
            decreasing = (
                "\ndecreasing_by\n"
                "  apply int_natAbs_ediv_two_lt\n"
                "  simpa using hpos")
        elif f.base_name == "_loop___upoly_subtract_x_0":
            decreasing = "\ndecreasing_by exact hdec"
        elif f.base_name == "_loop_inv_prime_0":
            decreasing = (
                "\ndecreasing_by\n"
                "  have hc : c_3 ≠ (0 : UInt64) := by simpa using h_c_nonzero\n"
                "  have hcNat : 0 < c_3.toNat := by\n"
                "    have : c_3.toNat ≠ 0 := by\n"
                "      intro hz\n"
                "      apply hc\n"
                "      exact UInt64.toNat_inj.mp (by simpa using hz)\n"
                "    omega\n"
                "  exact Nat.mod_lt _ hcNat")
        elif f.base_name == "_loop_to_upoly_0":
            decreasing = (
                "\ndecreasing_by\n"
                "  all_goals exact int64_sub_one_measure_lt i_2 h_nonneg")
        elif f.base_name == "_loop___strip_0":
            decreasing = (
                "\ndecreasing_by\n"
                "  simp only [Bool.and_eq_true] at h_strip\n"
                "  have hne : this_1._coeffs.size ≠ 0 := by\n"
                "    intro hz\n"
                "    have hempty : this_1._coeffs = #[] :=\n"
                "      Array.size_eq_zero_iff.mp hz\n"
                "    simpa [hempty] using h_strip.1\n"
                "  rw [Array.size_pop]\n"
                "  omega")
        elif f.base_name == "_loop_divrem_0":
            decreasing = "\ndecreasing_by omega"
        elif f.base_name == "_loop_divrem_1":
            decreasing = (
                "\ndecreasing_by\n"
                "  exact int64_add_one_inclusive_gap_lt j_2 d_1 h_le "
                "h_d_lt_max")
        elif f.base_name == "_loop_divrem_2":
            decreasing = (
                "\ndecreasing_by\n"
                "  all_goals exact int64_sub_one_measure_lt i_5 h_nonneg")
        elif f.base_name == "_loop_divrem_3":
            decreasing = (
                "\ndecreasing_by\n"
                "  exact int64_add_one_gap_lt i_8 d_1 h_lt")
        else:
            decreasing = ""
        if raw and "CheckedOps.set " in body and not decreasing:
            decreasing = "\ndecreasing_by\n  rename_i updated\n  have := updated.property\n  omega"
        return f"{sig}\n{body}\ntermination_by {term}{decreasing}"
    return f"{sig}\n{body}"


def emit_template(f: MIRFunc, **kwargs) -> str:
    """Intermediate input for the remaining Strict adapters, never the aggregate."""
    return emit_mirfunc(f, template=True, **kwargs)


def codegen_pass(top: MIRFunc) -> str:
    """Single-root checked source. Use codegen_corpus for mutual dependencies."""
    return codegen_corpus([top])


def codegen_corpus(top_funcs: list[MIRFunc],
                   namespace: str = "Generated", *, aggregate_header: Optional[str] = None,
                   template: bool = False) -> str:
    """全 corpus → 单一 .lean 源码（aggregate）。

    布局：
      - `def` 循环体（带 termination_by，可 unfold）放在 mutual 块外
      - 其余函数（`partial def`）放在 mutual 块内
    """
    out: list[str] = []
    out.append("-- Auto-generated by cpp2lean v2 Pass 8 (corpus aggregate)")
    out.append("import CLPoly.Model")
    out.append("")
    out.append("-- 阶段 G：报告所有错误（默认 100 截断会掩盖 per-function 真实通过率）")
    out.append("set_option maxErrors 2000")
    out.append("")
    out.append(f"namespace {namespace}")
    out.append("")
    if aggregate_header is not None:
        if template or namespace != "Generated":
            raise ValueError("diagnostic prelude requires the Generated namespace")
        out = [out[0], aggregate_header.rstrip(), ""]
    funcs = _topo_collect_funcs(top_funcs)
    if not template and aggregate_header is None:
        out.insert(2, "import CLPoly.CheckedOps")
    elif aggregate_header is None and any(f.base_name == HENSEL_COUNTER for f in funcs):
        out.insert(2, "import CLPoly.CheckedInt")
    if any(f.base_name == "_loop___ddf_Zp_0" for f in funcs):
        out.append("def ddfWellFoundedMeasure (fStar : SparsePolyZp) (d : UInt64) : Nat :=")
        out.append("  if fStar.isEmpty then 0 else (get_deg fStar).toNat + 1 - 2 * d.toNat")
        out.append("")
    if any(f.base_name == "_loop___upoly_powmod_0" for f in funcs):
        out.append("def upolyPowmodWellFoundedMeasure (e : ZZ) : Nat := e.natAbs")
        out.append("")
    # 构建 base_name → {instance_suffix} 索引（用于 emit_call 模板实例解析）
    func_instances: dict[str, set[str]] = {}
    for f in funcs:
        func_instances.setdefault(f.base_name, set()).add(f.instance_suffix)
    # 阶段 D：收集 lifted lambda 的 cap names（从 qual_type "n_caps=N" 解析）
    lifted_caps: dict[str, list[str]] = {}
    import re as _re
    for f in funcs:
        if not f.base_name.startswith("_lambda_"):
            continue
        m = _re.search(r"n_caps=(\d+)", f.qual_type or "")
        if m:
            n = int(m.group(1))
            if n > 0 and n <= len(f.params):
                lifted_caps[f.lean_name] = [p.name for p in f.params[:n]]
    # 分离 def 循环（可 unfold）和 partial def 宿主函数
    def_loops: list[MIRFunc] = []
    total_entries: list[MIRFunc] = []
    partial_funcs: list[MIRFunc] = []
    for f in funcs:
        if _get_loop_termination_measure(f) is not None:
            def_loops.append(f)
        elif _is_strict_total_entry(f):
            total_entries.append(f)
        else:
            partial_funcs.append(f)

    # DDF loop depends on the four total helper entries, while those entries
    # depend on their own range/powmod loops.  Emit the exact dependency layers.
    ddf_loops = [f for f in def_loops if f.base_name == "_loop___ddf_Zp_0"]
    helper_loops = [f for f in def_loops if f.base_name != "_loop___ddf_Zp_0"]
    ddf_entries = [f for f in total_entries if f.base_name == "__ddf_Zp"]
    helper_entries = [f for f in total_entries if f.base_name != "__ddf_Zp"]
    strict_order = {
        "_loop___upoly_make_monic_0": 0,
        "__make_zp": 1,
        "__upoly_make_monic": 2,
        "__upoly_mod": 3,
        "_loop___upoly_powmod_0": 4,
        "__upoly_powmod": 5,
        "_loop___upoly_subtract_x_0": 6,
        "__upoly_subtract_x": 7,
        "_loop___ddf_Zp_0": 8,
        "__ddf_Zp": 9,
        HENSEL_COUNTER: 10,
        "dense_upoly_zp_deg": 20,
        "dense_upoly_zp_lead": 21,
        "dense_upoly_zp_nmod_mul": 22,
        "dense_upoly_zp_nmod_inv": 23,
        "_loop_scalar_mul_0": 24,
        "dense_upoly_zp_scalar_mul": 25,
        "_loop_to_upoly_0": 26,
        "dense_upoly_zp_to_upoly": 27,
        "_loop_inv_prime_0": 21,
        "inv_prime": 22,
        "dense_upoly_zp___preinvert_limb": 16,
        "dense_upoly_zp___precompute": 17,
        "dense_upoly_zp_default": 14,
        "dense_upoly_zp_of_prime": 18,
        "_loop_dense_upoly_zp_0": 19,
        "dense_upoly_zp_of_sparse": 20,
        "dense_upoly_zp_empty": 23,
        "_loop___strip_0": 24,
        "dense_upoly_zp___strip": 25,
        "dense_upoly_zp__umul128": 27,
        "dense_upoly_zp__add_carry3": 28,
        "dense_upoly_zp__lll_mod_preinv": 29,
        "_loop_divrem_0": 30,
        "_loop_divrem_1": 31,
        "_loop_divrem_2": 32,
        "_loop_divrem_3": 33,
        "dense_upoly_zp_divrem_nonalias": 34,
    }
    ordered_total = helper_loops + helper_entries + ddf_loops + ddf_entries
    indexed_total = list(enumerate(ordered_total))
    indexed_total.sort(key=lambda pair: (
        strict_order.get(pair[1].base_name, 100), pair[0]))
    ordered_total = [f for _, f in indexed_total]

    from pass5_operator_resolve import verify_execution_sites
    for root in top_funcs:
        verify_execution_sites(root)
    if not template:
        # The diagnostic aggregate also contains loops with no checked
        # termination argument. Preserve the total strict dependency layers
        # and the exact fragments consumed by FactorZp and SelectPrime.
        total = {f.lean_name for f in ordered_total
                 if f.base_name in strict_order or _is_strict_total_entry(f)
                 or f.base_name.startswith(("_loop___factor_Zp_", "_loop___select_prime_"))}
        from pass8_raw import arity_table, verify_fragment
        arities = arity_table(funcs)
        fragments = {
            f.lean_name: emit_mirfunc(f, func_instances, lifted_caps, aggregate=True,
                                      raw=f.lean_name in arities, arities=arities,
                                      partial=f.lean_name not in total)
            for f in funcs
        }
        for f in funcs:
            verify_fragment(f, fragments[f.lean_name])
        if len(fragments) != len(funcs):
            raise ValueError("duplicate declaration in Pass 8 aggregate")
        _emit_aggregate_layers(out, fragments, [f.lean_name for f in ordered_total
                                                if f.lean_name in total])
        out.append(f"end {namespace}")
        return "\n".join(out) + "\n"

    # Output total definitions outside the partial mutual block so Lean emits
    # transparent equations and function induction principles.
    for f in ordered_total:
        out.append(emit_mirfunc(f, func_instances=func_instances, template=template,
                                 lifted_caps=lifted_caps))
        out.append("")
    # 再输出 partial def 函数（mutual 块内）
    if partial_funcs:
        out.append("mutual")
        for f in partial_funcs:
            out.append(emit_mirfunc(f, func_instances=func_instances, template=template,
                                      lifted_caps=lifted_caps))
            out.append("")
        out.append("end")
        out.append("")
    out.append(f"end {namespace}")
    return "\n".join(out)


def _emit_aggregate_layers(out, fragments, total_order):
    """Emit partial dependencies before each total caller, never in its mutual block."""
    pending = set(fragments)
    total = set(total_order)
    refs = {name: set(re.findall(r"\b\w+\b", text)) & pending - {name}
            for name, text in fragments.items()}

    def emit_partial(names):
        if names:
            out.append("mutual")
            for name in fragments:
                if name in names:
                    out.extend([fragments[name], ""])
            out.extend(["end", ""])
            pending.difference_update(names)

    for name in total_order:
        todo = list(refs[name] & pending)
        group = set()
        while todo:
            dep = todo.pop()
            if dep in total:
                raise ValueError(f"unavailable total dependency {dep} of {name}")
            group.add(dep)
            todo.extend((refs[dep] & pending) - group)
        emit_partial(group)
        out.extend([fragments[name], ""])
        pending.remove(name)
    emit_partial(pending.copy())


def _topo_collect_funcs(roots: list[MIRFunc]) -> list[MIRFunc]:
    """从 roots 列表收集所有 MIRFunc，按"被依赖者先"顺序返回。

    对每个 root：DFS 走 aux_defs（先递归到叶子），后序追加。跨 root 共享
    visited 集，按 id() 去重。
    """
    emit_order: list[MIRFunc] = []
    visited: set[int] = set()

    def _walk(f: MIRFunc):
        if id(f) in visited:
            return
        visited.add(id(f))
        for a in f.aux_defs:
            _walk(a)
        emit_order.append(f)

    for r in roots:
        _walk(r)
    return emit_order


def emit_jump_to(target_bb: int, src_bb_id: int, ctx: EmitCtx) -> str:
    """跳转到 target_bb：
      - target ∈ merge_bbs → `bb_<target> <phi_args from src>`
      - target 单前驱 → inline emit_bb_inline(target)
    """
    assert ctx.cfg is not None
    pad = "  " * ctx.indent
    if target_bb in ctx.merge_bbs:
        target_block = ctx.cfg.blocks[target_bb]
        # free_vars from caller scope（emit_merge_lambda 已计算）
        free_vars = ctx.merge_free_vars.get(target_bb, [])
        free_args = [_paren(emit_expr(v, ctx)) for v in free_vars]
        phi_args: list[str] = []
        for s in target_block.stmts:
            if isinstance(s, PhiStmt):
                src_var = s.sources.get(src_bb_id)
                if src_var is None:
                    phi_args.append(_sorry(f"missing phi src from bb[{src_bb_id}]"))
                else:
                    phi_args.append(_paren(emit_expr(src_var, ctx)))
            else:
                break
        all_args = free_args + phi_args
        if all_args:
            return f"{pad}bb_{target_bb} " + " ".join(all_args)
        # 0-arg merge：调零元 lambda
        return f"{pad}bb_{target_bb}"
    # 单前驱 → inline
    return emit_bb_inline(target_bb, ctx)
