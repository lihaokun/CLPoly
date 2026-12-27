"""
Pass 1: parse — Clang AST JSON → HIR₀

依据 `hir-design.md` §3。
输入：单个 FunctionDecl 节点（已经是实例化 mangledName≠None）
输出：HIRFunc（可能含 UnknownStmt/UnknownExpr）

设计要点：
- P1 原则：类型严格从 AST qualType 读取，不推断
- 不认识的 AST kind → UnknownStmt/UnknownExpr（不报错）
- `__assert_fail` 模式识别为 RequireStmt
- 运算符 → UnresolvedOp（后续 Pass 5 resolve）
"""

from __future__ import annotations
import re
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ir_types import (
    BaseType, NamedType, ArrayType, PairType, TupleType, OptionType,
    StdMapType, RefType, PtrType, UnknownType, TypeIR,
    Var, Lit, BinOp, UnaryOp, CondExpr, UnresolvedOp, Call,
    ArrayAccess, FieldAccess, Cast, Capture, LambdaExpr,
    BlockExpr, TupleExpr, ArrayLit, UnknownExpr, ExprIR,
    LetStmt, AssignStmt, CompoundAssignStmt, IfStmt, WhileStmt, ForStmt,
    RangeForStmt, DoWhileStmt, BreakStmt, ContinueStmt, ReturnStmt,
    RequireStmt, ExprStmt, BlockStmt, UnknownStmt, StmtIR,
    HIRParam, HIRFunc, TranslationError,
)


# ============================================================
# 类型解析（type-system.md §1-3）
# ============================================================

def _std_name(qt: str) -> str:
    return qt.replace("std::__1::", "std::").replace("std::__cxx11::", "std::")


def _widens_device_seed(node: dict, arg) -> bool:
    """libstdc++ widens random_device::result_type for mt19937 on LP64."""
    if not (node.get("kind") == "ImplicitCastExpr" and isinstance(arg, Cast)
            and arg.cast_kind == "IntegralCast" and arg.source_ty == BaseType.UINT32
            and arg.target_ty == BaseType.UINT64 and len(node.get("inner", [])) == 1):
        return False
    call = node["inner"][0]
    operands = call.get("inner", [])
    if (call.get("kind") != "CXXOperatorCallExpr" or len(operands) != 2
            or _extract_callee_name(operands[0]) != "operator()"):
        return False
    receiver = operands[1]
    ty = receiver.get("type", {})
    return (receiver.get("kind") == "DeclRefExpr"
            and _std_name(ty.get("desugaredQualType") or ty.get("qualType", "")) == "std::random_device")


def _same_type_ctor(node: dict, *, move: bool) -> bool:
    """Require a matching source, destination and reference parameter."""
    if len(node.get("inner", [])) != 1:
        return False
    sig = node.get("ctorType", {}).get("qualType", "")
    if not sig.startswith("void (") or ")" not in sig:
        return False
    param = sig[6:].split(")", 1)[0].strip()
    if not param.endswith("&") or param.endswith("&&") != move:
        return False
    param = param[:(-2 if move else -1)].strip()

    def canonical(qt):
        return _std_name(qt).replace("clpoly::", "").removeprefix("const ").removesuffix(" const").strip()

    def spelling(expr):
        ty = expr.get("type", {})
        return canonical(ty.get("desugaredQualType") or ty.get("qualType", ""))

    dst = spelling(node)
    if not dst or dst != spelling(node["inner"][0]):
        return False
    if (param.startswith("const ") or param.endswith(" const")) == move:
        return False
    parameter = canonical(param)
    if dst.startswith("std::vector<"):
        # Clang 18 can elide std:: on both vector and its nested pair in
        # ctorType. Leave explicitly qualified and unrelated names intact.
        parameter = re.sub(r"(?<![\w:])(?=(?:vector|pair)<)", "std::", parameter)
    return parameter == dst


def parse_type(qt: str, desugared: str | None = None) -> TypeIR:
    """C++ qualType 字符串 → TypeIR。

    严格按 type-system.md 的映射表；未识别的返回 UnknownType（不报错）。

    `desugared` 是 Clang AST 的 `desugaredQualType`（typedef 展开后）。当 `qt`
    是已知的 STL typedef 别名（`value_type` / `size_type` / `key_type` 等）时，
    优先解析 `desugared`，避免产出 `NamedType("ValueType")` 这类占位。
    对 CLPoly 自己的 typedef（`SparsePolyZZ` = `upolynomial_<ZZ>` 等）**不** desugar，
    保持友好别名（由下方 `_TYPEDEF_ALIASES` / `_CLPOLY_TYPES` 规则识别）。
    """
    if not qt and not desugared:
        return UnknownType("")
    qt = _std_name((qt or "").strip())

    # ====================================================================
    # STL typedef 别名优先 desugar（value_type / size_type / key_type 等）
    # 仅在 qt 恰好是别名（可能带 "const " 前缀）时触发；不影响复合类型。
    # `iterator` / `const_iterator` 不 desugar — 保留抽象 NamedType("Iterator")；
    # 它们的 desugared 形式（`__gnu_cxx::__normal_iterator<...>` 等）在下方
    # 的 `__normal_iterator` / `_Rb_tree` 分支里已映射为同一个 `NamedType("Iterator")`。
    # ====================================================================
    _DESUGAR_ALIASES = {
        "value_type", "size_type", "difference_type",
        "key_type", "mapped_type", "result_type", "argument_type",
        "reference", "const_reference", "pointer", "const_pointer",
    }
    _DESUGAR_SET = _DESUGAR_ALIASES | {f"const {a}" for a in _DESUGAR_ALIASES}

    if desugared:
        dq = desugared.strip()
        if dq and dq != qt:
            # 裸别名 → desugar
            if qt in _DESUGAR_SET:
                return parse_type(dq)
            # `typename ...::xxx` 形式 → desugar
            if qt.startswith("typename "):
                return parse_type(dq)

    # 剥离 const / volatile 修饰（前导或后置）
    is_const = False
    if qt.startswith("const "):
        is_const = True
        qt = qt[len("const "):].strip()
    if qt.endswith(" const"):
        is_const = True
        qt = qt[:-len(" const")].strip()
    if qt.startswith("volatile "):
        qt = qt[len("volatile "):].strip()

    # Clang 18 prints T const & where Apple Clang prints const T &.
    for suffix in ("&&", "&", "*"):
        if qt.endswith(suffix) and qt[:-len(suffix)].rstrip().endswith(" const"):
            is_const = True
            qt = qt[:-len(suffix)].rstrip()[:-len(" const")] + suffix
            break

    # 引用 / 指针
    if qt.endswith("&&"):
        inner = parse_type(qt[:-2].strip())
        return RefType(inner, is_const, is_rvalue=True)
    if qt.endswith("&"):
        inner = parse_type(qt[:-1].strip())
        return RefType(inner, is_const, is_rvalue=False)
    if qt.endswith("*"):
        # Raw pointers are values with allocation identity and offset; unlike
        # references they must survive Pass 2.
        inner = parse_type(qt[:-1].strip())
        return PtrType(inner, is_const=is_const)

    # C 数组 char[N]（字符串字面量）
    import re as _re
    m = _re.match(r"^(.+)\[(\d+)\]$", qt)
    if m:
        elem_qt = m.group(1).strip()
        if elem_qt in ("char", "const char"):
            return NamedType("String")
        return ArrayType(parse_type(elem_qt))

    # 基础数值
    _BASE_MAP = {
        "uint64_t": BaseType.UINT64,
        "unsigned long": BaseType.UINT64,
        "unsigned long long": BaseType.UINT64,
        "int64_t": BaseType.INT64,
        "long": BaseType.INT64,
        "long long": BaseType.INT64,
        "uint32_t": BaseType.UINT32,
        "unsigned int": BaseType.UINT32,
        "unsigned": BaseType.UINT32,
        "int32_t": BaseType.INT32,
        "int": BaseType.INT32,
        "short": BaseType.INT32,
        "size_t": BaseType.NAT,
        "ptrdiff_t": BaseType.INT64,
        "bool": BaseType.BOOL,
        "_Bool": BaseType.BOOL,
        "char": BaseType.UINT32,
        "unsigned char": BaseType.UINT32,
        "double": BaseType.FLOAT,
        "float": BaseType.FLOAT,
        "void": BaseType.UNIT,
    }
    if qt in _BASE_MAP:
        return _BASE_MAP[qt]

    # STL 容器
    if qt.startswith("std::vector<") and qt.endswith(">"):
        elem = parse_type(_extract_template_arg(qt, "std::vector<"))
        return ArrayType(elem)
    if qt.startswith("std::pair<") and qt.endswith(">"):
        args = _extract_template_args(qt, "std::pair<")
        if len(args) == 2:
            return PairType(parse_type(args[0]), parse_type(args[1]))
    if qt.startswith("std::tuple<") and qt.endswith(">"):
        args = _extract_template_args(qt, "std::tuple<")
        return TupleType(tuple(parse_type(a) for a in args))
    if qt.startswith("std::map<") and qt.endswith(">"):
        args = _extract_template_args(qt, "std::map<")
        if len(args) >= 2:
            return StdMapType(parse_type(args[0]), parse_type(args[1]))
    if qt.startswith("std::list<") and qt.endswith(">"):
        # list → Array（CLPoly 不需要 linked list）
        elem = parse_type(_extract_template_arg(qt, "std::list<"))
        return ArrayType(elem)
    if qt.startswith("std::set<") and qt.endswith(">"):
        # set → Array（CLPoly 仅 __extract_monomial_content 用）
        elem = parse_type(_extract_template_arg(qt, "std::set<"))
        return ArrayType(elem)
    if qt.startswith("std::unordered_map<") and qt.endswith(">"):
        args = _extract_template_args(qt, "std::unordered_map<")
        if len(args) >= 2:
            return StdMapType(parse_type(args[0]), parse_type(args[1]))
    if qt.startswith("std::unordered_set<") and qt.endswith(">"):
        elem = parse_type(_extract_template_arg(qt, "std::unordered_set<"))
        return ArrayType(elem)

    # vector<...> / pair<...> / map<...> 无 std:: 前缀的情况（已去除 clpoly:: 后）
    if qt.startswith("vector<") and qt.endswith(">"):
        elem = parse_type(_extract_template_arg(qt, "vector<"))
        return ArrayType(elem)
    if qt.startswith("map<") and qt.endswith(">"):
        args = _extract_template_args(qt, "map<")
        if len(args) >= 2:
            return StdMapType(parse_type(args[0]), parse_type(args[1]))
    if qt.startswith("set<") and qt.endswith(">"):
        elem = parse_type(_extract_template_arg(qt, "set<"))
        return ArrayType(elem)

    # CLPoly 类型
    # 带完整 clpoly:: 前缀
    if qt.startswith("clpoly::"):
        qt = qt[len("clpoly::"):]

    _CLPOLY_MAP = {
        "ZZ": NamedType("ZZ"),
        "QQ": NamedType("QQ"),
        "Zp": NamedType("Zp"),
        "variable": NamedType("Variable"),
        "umonomial": NamedType("UMonomial"),
        "dense_upoly_zp": NamedType("DenseUPolyZp"),
        "word3": NamedType("Word3"),
        "hgcd_mat": NamedType("HgcdMat"),
        "less": NamedType("Less"),  # MonomialOrder tag
        "uless": NamedType("ULess"),
    }
    if qt in _CLPOLY_MAP:
        return _CLPOLY_MAP[qt]

    # 模板化 CLPoly 类型
    if qt.startswith("upolynomial_<"):
        inner = _extract_template_arg(qt, "upolynomial_<")
        # Clang can spell the same coefficient type with a namespace qualifier,
        # e.g. the return type of the instantiated derivative in SQF.
        coefficient = parse_type(inner)
        if coefficient == NamedType("Zp"):
            return NamedType("SparsePolyZp")
        if coefficient == NamedType("ZZ"):
            return NamedType("SparsePolyZZ")
        return NamedType(f"SparsePoly_{inner}")

    if qt.startswith("polynomial_<"):
        # polynomial_<ZZ, lex_<less>> → MvPolyZZ
        args = [arg.removeprefix("clpoly::") for arg in _extract_template_args(qt, "polynomial_<")]
        if args and args[0] == "ZZ":
            return NamedType("MvPolyZZ")
        if args and args[0] == "Zp":
            return NamedType("MvPolyZp")
        return NamedType(qt)

    if qt.startswith("basic_monomial<"):
        return NamedType("Monomial")

    if qt.startswith("basic_polynomial<"):
        # 底层表示；根据内部类型映射。args 内部可能带 `clpoly::` 前缀，
        # 比较前去掉。
        args = _extract_template_args(qt, "basic_polynomial<")
        def _strip_clpoly(s: str) -> str:
            return s[len("clpoly::"):] if s.startswith("clpoly::") else s
        args = [_strip_clpoly(a) for a in args]
        if len(args) >= 2 and args[1] == "Zp":
            return NamedType("MvPolyZp") if "basic_monomial" in args[0] else NamedType("SparsePolyZp")
        if len(args) >= 2 and args[1] == "ZZ":
            return NamedType("MvPolyZZ") if "basic_monomial" in args[0] else NamedType("SparsePolyZZ")
        return NamedType(qt)

    if qt.startswith("factorization<"):
        # A 方案：保留模板参数并 emit `Factorization <PolyT>`（Lean 端
        # `structure Factorization (PolyT : Type) ...`）。inner 模板递归 parse。
        f_args = _extract_template_args(qt, "factorization<")
        if f_args:
            inner = f_args[0].strip()
            # 剥 clpoly:: / std:: 装饰
            if inner.startswith("clpoly::"):
                inner = inner[len("clpoly::"):]
            # 模板参数 → 具体多项式 Lean 类型
            if inner.startswith("upolynomial_<"):
                inner_args = _extract_template_args(inner, "upolynomial_<")
                ia = inner_args[0].strip() if inner_args else ""
                if ia == "ZZ":
                    return NamedType("Factorization SparsePolyZZ")
                if ia == "Zp":
                    return NamedType("Factorization SparsePolyZp")
            if inner.startswith("polynomial_<") or inner.startswith("basic_polynomial<"):
                # polynomial_<Coeff, OrderTag>
                prefix = "polynomial_<" if inner.startswith("polynomial_<") else "basic_polynomial<"
                inner_args = _extract_template_args(inner, prefix)
                if len(inner_args) >= 2:
                    coeff = inner_args[1].strip() if prefix == "basic_polynomial<" else inner_args[0].strip()
                    if coeff == "Zp":
                        return NamedType("Factorization MvPolyZp")
                    if coeff == "ZZ":
                        return NamedType("Factorization MvPolyZZ")
            # typedef 简写 'Poly' / 'PolyZp' / 'PolyZZ'
            if inner == "Poly" or inner == "PolyZZ":
                return NamedType("Factorization MvPolyZZ")
            if inner == "PolyZp":
                return NamedType("Factorization MvPolyZp")
        # fallback: 多变量 ZZ（最常见）
        return NamedType("Factorization MvPolyZZ")

    if qt.startswith("lex_<"):
        # 用 MonomialOrder 而非 Lex 避免与 Mathlib `Lex` (Order.Synonym) 名冲突
        return NamedType("MonomialOrder")
    if qt.startswith("grlex_<"):
        return NamedType("Grlex")

    # CLPoly 辅助 struct（type-system.md §3.3.9）—— 含模板版本
    _CLPOLY_STRUCTS_PREFIX = {
        "__prime_selection_result": NamedType("PrimeSelectionResult"),
        "__wang_lc_result": NamedType("WangLcResult"),
        "__hensel_node": NamedType("HenselNode"),
        "__profile_stats": NamedType("ProfileStats"),
    }
    for prefix, ty in _CLPOLY_STRUCTS_PREFIX.items():
        if qt == prefix or qt.startswith(prefix + "<"):
            return ty

    # CLPoly 常用 typedef（出现在函数体内的 `using Poly = ...`）
    _TYPEDEF_ALIASES = {
        "Poly": NamedType("Poly"),          # 上下文依赖：通常是 polynomial_<ZZ, lex_<...>>
        "PolyZp": NamedType("PolyZp"),      # polynomial_<Zp, ...>
        "PolyQQ": NamedType("PolyQQ"),
        "PolyZZ": NamedType("PolyZZ"),
        "UPZp": NamedType("SparsePolyZp"),  # upolynomial_<Zp>
        "UPZZ": NamedType("SparsePolyZZ"),
        "LLLMatrix": NamedType("LLLMatrix"),
        "__vanhoeij_result": NamedType("VanHoeijResult"),
        "__vanhoeij_parameters": NamedType("VanHoeijParameters"),
        "Matrix": NamedType("Matrix"),
    }
    if qt in _TYPEDEF_ALIASES:
        return _TYPEDEF_ALIASES[qt]

    # STL 迭代器 typedef（嵌套在容器内：value_type / size_type / iterator / const_iterator）
    _STL_NESTED_TYPES = {
        "size_type": BaseType.NAT,
        "difference_type": BaseType.INT64,
        "value_type": NamedType("ValueType"),       # 依容器具体化；HIR 阶段用占位
        "reference": NamedType("Reference"),
        "const_reference": NamedType("Reference"),
        "pointer": NamedType("Pointer"),
        "const_pointer": NamedType("Pointer"),
        "iterator": NamedType("Iterator"),
        "const_iterator": NamedType("Iterator"),
        "reverse_iterator": NamedType("ReverseIterator"),
        "allocator_type": NamedType("Allocator"),
        "allocator": NamedType("Allocator"),
        "mapped_type": NamedType("ValueType"),
        "key_type": NamedType("KeyType"),
        "result_type": NamedType("ResultType"),
        "argument_type": NamedType("ArgType"),
    }
    if qt in _STL_NESTED_TYPES:
        return _STL_NESTED_TYPES[qt]

    # STL 随机数三件套
    if qt in ("std::mt19937", "std::mersenne_twister_engine", "std::minstd_rand",
              "std::mt19937_64", "std::random_device"):
        return NamedType("Rng")
    if qt.startswith("std::uniform_int_distribution<"):
        return NamedType("UniformIntDist")
    if qt.startswith("std::uniform_real_distribution<"):
        return NamedType("UniformRealDist")
    if qt.startswith("std::bernoulli_distribution") or \
       qt.startswith("std::normal_distribution") or \
       qt.startswith("std::discrete_distribution"):
        return NamedType("Distribution")

    # std::pair<...> / std::tuple_element<...> 等 SFINAE 元编程的剩余物
    # 这些 qualType 带 typename / ::__type 后缀，统一归为 DependentType
    if (qt.startswith("std::pair<")) and ("typename" in qt or "::" in qt[-20:]):
        return NamedType("DependentPair")
    if qt.startswith("std::tuple_element<"):
        return NamedType("DependentType")
    if qt.startswith("pair<") and not qt.startswith("pair<std::"):  # 去前缀后的 pair<umonomial, ZZ>
        # 尝试解析两个参数
        args = _extract_template_args(qt, "pair<")
        if len(args) == 2:
            return PairType(parse_type(args[0]), parse_type(args[1]))

    # basic_monomial / basic_polynomial 的裸名（templates 已剥离的情况）
    if qt.startswith("basic_polynomial<basic_monomial<"):
        args = _extract_template_args(qt, "basic_polynomial<")
        if len(args) >= 2 and args[1] == "Zp":
            return NamedType("MvPolyZp")
        if len(args) >= 2 and args[1] == "ZZ":
            return NamedType("MvPolyZZ")
        return NamedType("MvPoly")

    # umonomial 裸名
    if qt == "umonomial":
        return NamedType("UMonomial")

    # 空 qualType — Clang JSON 偶尔产出，作为 unknown 默认
    if qt == "":
        return UnknownType("")

    # Lambda closure 类型：`(lambda at .../file.hh:NNN:CC)` — 匿名
    if qt.startswith("(lambda at ") and qt.endswith(")"):
        return NamedType("Lambda")

    # __int128
    if qt in ("__int128", "unsigned __int128"):
        return BaseType.UINT128

    # basic_string 等（仅 assert 消息用）
    if qt.startswith("std::basic_string") or qt.startswith("const char"):
        return NamedType("String")

    # typename T::... 形式（SFINAE 元编程剩余物）
    if qt.startswith("typename "):
        return NamedType("DependentType")

    # __gnu_cxx::__normal_iterator / std::__normal_iterator — C++ STL 内部实现
    if "__normal_iterator" in qt or "_Rb_tree" in qt or "_List_iterator" in qt:
        return NamedType("Iterator")

    # STL 内部 typedef（_Self / _Bit_reference / _Node_ptr 等实现细节）
    if qt.startswith("_") and len(qt) > 1:
        return NamedType("StlInternal")

    # STL 具体类型已在上面处理；其他未识别
    return UnknownType(qt)


def _extract_template_arg(qt: str, prefix: str) -> str:
    """提取单参数模板的唯一参数，如 `std::vector<T>` → `T`."""
    body = qt[len(prefix):-1].strip()
    # 取逗号前（若无逗号，整个）
    return _split_template_args(body)[0]


def _extract_template_args(qt: str, prefix: str) -> list[str]:
    """提取多参数模板的所有参数。"""
    body = qt[len(prefix):-1].strip()
    return _split_template_args(body)


def _split_template_args(s: str) -> list[str]:
    """按逗号分割，尊重嵌套 < > 对。"""
    result = []
    depth = 0
    start = 0
    for i, c in enumerate(s):
        if c == "<":
            depth += 1
        elif c == ">":
            depth -= 1
        elif c == "," and depth == 0:
            result.append(s[start:i].strip())
            start = i + 1
    if start < len(s):
        result.append(s[start:].strip())
    return result


def parse_param(parm_json: dict) -> HIRParam:
    """解析 ParmVarDecl → HIRParam。"""
    name = parm_json.get("name", "")
    t_node = parm_json.get("type", {})
    qt = t_node.get("qualType", "") or t_node.get("desugaredQualType", "")
    ty = parse_type(qt, t_node.get("desugaredQualType"))

    # is_ref / is_const_ref 判断（指针单独处理）
    is_const_ref = False
    is_ref = False
    if isinstance(ty, RefType):
        if ty.is_const:
            is_const_ref = True
        else:
            is_ref = True
        ty = ty.inner

    return HIRParam(
        name=name,
        ty=ty,
        is_ref=is_ref,
        is_const_ref=is_const_ref,
        is_output=is_ref,  # 指针不视作 output（1 处是 const 指针）
    )


def parse_return_type(qt: str) -> TypeIR:
    """从函数 qualType 提取返回类型。
    qualType 形如 `RetType (Param1, Param2)`。"""
    if "(" not in qt:
        return parse_type(qt)
    ret = qt[:qt.index("(")].strip()
    return parse_type(ret)


# ============================================================
# 表达式解析
# ============================================================

def _hensel_fields(node: dict) -> list[str]:
    fields = node.get("_record_fields")
    if not fields:
        raise ValueError("missing Hensel aggregate metadata, refresh the Clang cache")
    for name, qt in fields:
        expected = BaseType.INT32 if name in {"left", "right", "leaf_start", "leaf_end"} else NamedType("SparsePolyZZ")
        if parse_type(qt) != expected:
            raise ValueError(f"unexpected Hensel aggregate type for {name}: {qt}")
    return [name for name, _ in fields]


def parse_expr(node: Any) -> ExprIR:
    """AST 节点 → ExprIR。不认识的返回 UnknownExpr。"""
    if not isinstance(node, dict):
        return UnknownExpr("not_a_dict", raw=str(node)[:100])

    kind = node.get("kind", "")
    t_node = node.get("type", {})
    qt = t_node.get("qualType", "") or t_node.get("desugaredQualType", "")
    ty = parse_type(qt, t_node.get("desugaredQualType")) if qt else None

    if kind == "DeclRefExpr":
        rd = node.get("referencedDecl", {}) or {}
        name = rd.get("name", "<unknown>")
        return Var(name=name, version=0, ty=ty)

    if kind == "IntegerLiteral":
        raw_value = node.get("value", "0")
        try:
            value = int(raw_value)
        except (ValueError, TypeError):
            value = 0
        return Lit(value=value, ty=ty if ty else BaseType.INT32)

    if kind == "CXXBoolLiteralExpr":
        value = node.get("value", False)
        return Lit(value=bool(value), ty=BaseType.BOOL)

    if kind == "FloatingLiteral":
        raw_value = node.get("value", "0.0")
        try:
            value = float(raw_value)
        except (ValueError, TypeError):
            value = 0.0
        return Lit(value=value, ty=BaseType.FLOAT)

    if kind == "StringLiteral":
        # P0-11（轮 2 修复）：Clang JSON `StringLiteral.value` 含两端引号
        # （e.g. '"x"'）；剥掉避免 Lean 输出双重转义
        val = node.get("value", "")
        if isinstance(val, str) and len(val) >= 2 and val.startswith('"') and val.endswith('"'):
            val = val[1:-1]
        return Lit(value=val, ty=NamedType("String"))

    if kind == "BinaryOperator":
        op = node.get("opcode", "?")
        inner = node.get("inner", [])
        if len(inner) >= 2:
            lhs = parse_expr(inner[0])
            rhs = parse_expr(inner[1])
            return BinOp(op=op, lhs=lhs, rhs=rhs, ty=ty)
        return UnknownExpr(kind, children=[parse_expr(c) for c in inner])

    if kind == "UnaryOperator":
        op = node.get("opcode", "?")
        inner = node.get("inner", [])
        operand = parse_expr(inner[0]) if inner else UnknownExpr("empty_unary")
        return UnaryOp(op=op, operand=operand, ty=ty)

    if kind == "ConditionalOperator":
        inner = node.get("inner", [])
        if len(inner) >= 3:
            return CondExpr(
                cond=parse_expr(inner[0]),
                then_e=parse_expr(inner[1]),
                else_e=parse_expr(inner[2]),
                ty=ty,
            )
        return UnknownExpr(kind, children=[parse_expr(c) for c in inner])

    if kind == "CallExpr":
        inner = node.get("inner", [])
        if not inner:
            return UnknownExpr(kind)
        callee_node = inner[0]
        callee_name = _extract_callee_name(callee_node)
        args = [parse_expr(a) for a in inner[1:]]
        from class_map import OPTIONAL_OUTPUT_TYPES
        output = OPTIONAL_OUTPUT_TYPES.get((callee_name, len(args)))
        if output is not None:
            last = inner[-1]
            if last.get("kind") == "CXXDefaultArgExpr" and not last.get("inner"):
                # The registered default is checked on the function declaration.
                args[-1] = Lit(None, PtrType(output))
        # 阶段 G-A：局部变量 lambda 调用（`auto f = [...]; f(args)`）的 callee
        # 节点是 DeclRefExpr → VarDecl。emit Call(callee=Var(name)) 让下游
        # SSA 自动重命名版本（lifted lambda 在 LetStmt 中已是 versioned var）。
        if callee_name and _is_local_var_callee(callee_node):
            callee_var = Var(name=callee_name, version=0, ty=None)
            return Call(callee=callee_var, args=args, ty=ty)
        return Call(callee=callee_name, args=args, ty=ty)

    if kind == "CXXOperatorCallExpr":
        inner = node.get("inner", [])
        if not inner:
            return UnknownExpr(kind)
        # 第一个 inner 是 operator function ref，提取 op 名字
        op_name = _extract_callee_name(inner[0])
        if op_name is None or not op_name.startswith("operator"):
            op_name = op_name or "<unknown-op>"
        args = [parse_expr(a) for a in inner[1:]]
        receiver_ty = args[0].ty if args and hasattr(args[0], "ty") else None
        return Call(
            callee=UnresolvedOp(op_name=op_name, receiver_ty=receiver_ty),
            args=args,
            ty=ty,
        )

    if kind == "CXXMemberCallExpr":
        inner = node.get("inner", [])
        if not inner:
            return UnknownExpr(kind)
        # 第一个 inner 是 MemberExpr(obj, method_name)
        mem = inner[0]
        method_name = _extract_member_name(mem)
        obj_expr = _extract_member_object(mem)
        obj = parse_expr(obj_expr) if obj_expr else UnknownExpr("empty-obj")
        args = [parse_expr(a) for a in inner[1:]]
        # 构造 receiver type
        receiver_ty = obj.ty if hasattr(obj, "ty") else None
        # 编码为 Call(UnresolvedOp("TypeName.method"), [obj, *args])
        op_name = f"<method>.{method_name}"
        return Call(
            callee=UnresolvedOp(op_name=op_name, receiver_ty=receiver_ty),
            args=[obj] + args,
            ty=ty,
        )

    if kind == "ArraySubscriptExpr":
        inner = node.get("inner", [])
        if len(inner) >= 2:
            return ArrayAccess(
                arr=parse_expr(inner[0]),
                idx=parse_expr(inner[1]),
                ty=ty,
            )
        return UnknownExpr(kind)

    if kind == "MemberExpr":
        inner = node.get("inner", [])
        obj = parse_expr(inner[0]) if inner else UnknownExpr("empty-obj")
        field_name = node.get("name", "")
        return FieldAccess(obj=obj, field_name=field_name, ty=ty)

    if kind in ("ImplicitCastExpr", "CStyleCastExpr",
                "CXXStaticCastExpr", "CXXFunctionalCastExpr"):
        inner = node.get("inner", [])
        if not inner:
            return UnknownExpr(kind)
        sub = parse_expr(inner[0])
        inner_t = inner[0].get("type", {}) if isinstance(inner[0], dict) else {}
        source_qt = inner_t.get("qualType", "")
        source_ty = parse_type(source_qt, inner_t.get("desugaredQualType")) if source_qt else UnknownType("")
        cast_kind = node.get("castKind", "?")
        if (cast_kind == "NullToPointer" and isinstance(ty, PtrType)
                and inner[0].get("kind") == "CXXNullPtrLiteralExpr"):
            return Lit(None, ty)
        target_ty = ty if ty else UnknownType("")
        return Cast(expr=sub, source_ty=source_ty, target_ty=target_ty, cast_kind=cast_kind)

    if kind in ("CXXConstructExpr", "CXXTemporaryObjectExpr"):
        # T(args...) 形式（临时对象用 CXXTemporaryObjectExpr）
        children = node.get("inner", [])
        ctor_type = node.get("ctorType", {}).get("qualType", "")
        if isinstance(ty, ArrayType) and children and children[0].get("kind") == "CXXStdInitializerListExpr":
            if len(children) != 1 and not (len(children) == 2 and children[1].get("kind") == "CXXDefaultArgExpr"):
                raise ValueError("unsupported initializer-list allocator")
            return parse_expr(children[0])
        # libstdc++ includes the implicit allocator in a vector fill constructor.
        if (isinstance(ty, ArrayType) or ty == NamedType("LLLMatrix")) and (
                "size_type, const value_type &" in ctor_type):
            if len(children) == 3 and children[-1].get("kind") == "CXXDefaultArgExpr":
                children = children[:2]
            if len(children) != 2:
                raise ValueError("unsupported allocator in vector fill constructor")
            count, row = (parse_expr(child) for child in children)
            count_ty = children[0].get("type", {})
            count = Cast(expr=count, source_ty=parse_type(count_ty.get("qualType", ""),
                                                         count_ty.get("desugaredQualType")),
                         target_ty=BaseType.NAT, cast_kind="IntegralCast")
            return Call(callee="Array.replicate", args=[count, row], ty=ty)
        if ty in (NamedType("VanHoeijResult"), NamedType("VanHoeijParameters")):
            if not children:
                return Call(callee=f"{ty.name}.empty", args=[], ty=ty)
            if _same_type_ctor(node, move=False) or _same_type_ctor(node, move=True):
                return parse_expr(children[0])
            raise ValueError(f"unsupported {ty.name} constructor: {ctor_type}")
        # Clang may spell a vector initializer-list element as `const value_type`.
        # A basic_polynomial copy preserves both its terms and its comparator.
        if len(children) == 1 and ctor_type.endswith(" &&)"):
            target = t_node.get("desugaredQualType") or qt
            operand = children[0].get("type", {})
            # A move constructor has no extra conversion in the value model.
            if target.startswith("clpoly::basic_polynomial<") and operand.get("desugaredQualType") == target:
                return parse_expr(children[0])
        if len(children) == 1 and ctor_type.startswith("void (const "):
            target_type = (t_node.get("desugaredQualType") or qt).removeprefix("const ")
            if target_type.removeprefix("clpoly::").startswith("basic_polynomial<"):
                operand = children[0].get("type", {})
                operand_type = operand.get("desugaredQualType") or operand.get("qualType", "")
                copy_parameter = ctor_type.removeprefix("void (const ").split(")", 1)[0]
                # Clang 18 may omit the namespace on nested template arguments.
                expected = f"{target_type} &".replace("clpoly::", "")
                if (operand_type.removeprefix("const ") == target_type
                        and copy_parameter.replace("clpoly::", "") == expected):
                    return parse_expr(children[0])
        # A const-reference vector copy preserves the contents in the value
        # model. Clang's constructor signature separates it from vector(n).
        if (isinstance(ty, ArrayType) and _std_name(t_node.get("desugaredQualType") or qt).startswith("std::vector<")
                and _same_type_ctor(node, move=False)):
            return parse_expr(children[0])
        args = [parse_expr(c) for c in children]
        # Preserve the diagnostic Rng model before lowering erases the
        # distinction between random_device and other engines.
        if _std_name(qt) == "std::mt19937" and len(args) == 1 and _widens_device_seed(children[0], args[0]):
            args = [args[0].expr]
        return Call(
            callee=UnresolvedOp(op_name=f"construct_{qt}", receiver_ty=ty),
            args=args,
            ty=ty,
        )

    if kind == "ImplicitValueInitExpr":
        # 默认初始化：T() 隐式
        # 返回 Lit(0) 或 Call(construct)，依上下文；简化为 construct 调用
        return Call(
            callee=UnresolvedOp(op_name=f"default_init_{qt}", receiver_ty=ty),
            args=[],
            ty=ty,
        )

    if kind == "CXXBindTemporaryExpr" or kind == "MaterializeTemporaryExpr" or kind == "ExprWithCleanups":
        # 透明包装：取 inner[0]
        inner = node.get("inner", [])
        if inner:
            return parse_expr(inner[0])
        return UnknownExpr(kind)

    if kind == "ParenExpr":
        inner = node.get("inner", [])
        if inner:
            return parse_expr(inner[0])
        return UnknownExpr(kind)

    if kind == "CXXThisExpr":
        if isinstance(ty, PtrType):
            ty = ty.elem
        return Var(name="this", version=0, ty=ty)

    if kind == "CXXDefaultArgExpr":
        # 默认参数：inner[0] 是原表达式，若无则用类型默认值
        inner = node.get("inner", [])
        if inner:
            return parse_expr(inner[0])
        # 无 inner：回退为 default_init
        return Call(
            callee=UnresolvedOp(op_name=f"default_init_{qt}", receiver_ty=ty),
            args=[],
            ty=ty,
        )

    if kind == "LambdaExpr":
        # Clang JSON LambdaExpr 的 inner：
        #   [0] CXXRecordDecl (closure class) — 包含 operator() CXXMethodDecl
        #   [1] CompoundStmt (lambda body)
        # captures 字段 Clang JSON 略过，由 Pass 3 lambda_lift 从源码/AST 上下文推导
        lam_params: list[HIRParam] = []
        lam_body: list[StmtIR] = []
        for c in node.get("inner", []):
            if not isinstance(c, dict):
                continue
            if c.get("kind") == "CXXRecordDecl":
                # 找 operator() 方法
                for cc in c.get("inner", []):
                    if not isinstance(cc, dict):
                        continue
                    cc_kind = cc.get("kind")
                    # 具体 operator()
                    if cc_kind == "CXXMethodDecl" and cc.get("name") == "operator()":
                        for ccc in cc.get("inner", []):
                            if isinstance(ccc, dict) and ccc.get("kind") == "ParmVarDecl":
                                lam_params.append(parse_param(ccc))
                    # 模板 operator()（generic lambda，CLPoly 已消除；兜底）
                    elif cc_kind == "FunctionTemplateDecl":
                        for ccc in cc.get("inner", []):
                            if isinstance(ccc, dict) and ccc.get("kind") == "CXXMethodDecl" \
                                    and ccc.get("name") == "operator()":
                                for cccc in ccc.get("inner", []):
                                    if isinstance(cccc, dict) and cccc.get("kind") == "ParmVarDecl":
                                        lam_params.append(parse_param(cccc))
            elif c.get("kind") == "CompoundStmt":
                lam_body = _parse_stmts(c)
        return LambdaExpr(
            captures=[],  # 由 Pass 3 lambda_lift 从源码正则 + 自由变量分析推导
            params=lam_params,
            body=lam_body,
            ty=ty,
        )

    if kind == "InitListExpr":
        elems = [parse_expr(c) for c in node.get("inner", [])]
        if isinstance(ty, NamedType) and ty.name == "Word3" and len(elems) == 3:
            return Call(callee="Word3.mk", args=elems, ty=ty)
        hensel_node = NamedType("HenselNode")
        if ty == hensel_node or t_node.get("desugaredQualType") == "clpoly::__hensel_node":
            fields = _hensel_fields(node)
            order = ("left", "right", "g", "h", "s", "t", "leaf_start", "leaf_end")
            if len(fields) != len(elems) or len(fields) != len(order) or set(fields) != set(order):
                raise ValueError("Hensel aggregate does not match its model")
            by_field = dict(zip(fields, elems))
            return Call(callee="HenselNode.mk", args=[by_field[k] for k in order], ty=hensel_node)
        elem_ty = elems[0].ty if elems and hasattr(elems[0], "ty") else UnknownType("")
        return ArrayLit(elems=elems, elem_ty=elem_ty)

    if kind == "CXXStdInitializerListExpr":
        inner = node.get("inner", [])
        if len(inner) != 1:
            raise ValueError("expected one initializer-list source")
        return parse_expr(inner[0])

    if kind == "UnresolvedLookupExpr":
        name = node.get("name", "<unresolved>")
        return Var(name=name, version=0, ty=ty)

    # 忽略调试/元信息节点
    if kind in ("SourceLocExpr", "PredefinedExpr"):
        return Lit(value="", ty=NamedType("String"))

    # 未识别
    return UnknownExpr(
        kind=kind,
        children=[parse_expr(c) for c in node.get("inner", [])],
        raw=str(node.get("name", ""))[:50],
    )


def _extract_callee_name(node: Any) -> str | None:
    """从 CallExpr 的 callee 节点提取函数名。"""
    if not isinstance(node, dict):
        return None
    kind = node.get("kind", "")
    if kind == "DeclRefExpr":
        rd = node.get("referencedDecl", {}) or {}
        return rd.get("name")
    if kind == "ImplicitCastExpr":
        for c in node.get("inner", []):
            name = _extract_callee_name(c)
            if name:
                return name
    if kind == "MemberExpr":
        return node.get("name")
    if kind == "UnresolvedLookupExpr":
        return node.get("name")
    return None


def _is_local_var_callee(node: Any) -> bool:
    """检查 CallExpr 的 callee 是否引用局部变量（VarDecl / ParmVarDecl）。

    阶段 G-A：C++ `auto f = [...]; f(args);` 中的 `f(args)` 的 callee 节点是
    DeclRefExpr → VarDecl。这种调用应 emit Call(callee=Var, args)，让下游
    SSA 重命名 Var 版本（lambda lift 时 LetStmt 的 var 名）。

    free function 的 callee 是 DeclRefExpr → FunctionDecl/FunctionTemplateDecl。
    """
    if not isinstance(node, dict):
        return False
    kind = node.get("kind", "")
    if kind == "ImplicitCastExpr":
        for c in node.get("inner", []):
            if _is_local_var_callee(c):
                return True
        return False
    if kind == "DeclRefExpr":
        rd = node.get("referencedDecl", {}) or {}
        rd_kind = rd.get("kind", "")
        return rd_kind in ("VarDecl", "ParmVarDecl")
    return False


def _extract_member_name(node: Any) -> str:
    """从 MemberExpr 节点提取方法/字段名。"""
    if isinstance(node, dict):
        return node.get("name", "")
    return ""


def _extract_member_object(node: Any) -> Any:
    """从 MemberExpr 提取 object 部分（inner[0]）。"""
    if isinstance(node, dict):
        inner = node.get("inner", [])
        if inner:
            return inner[0]
    return None


# ============================================================
# 语句解析
# ============================================================

def parse_stmt(node: Any) -> StmtIR | list[StmtIR]:
    """AST 节点 → StmtIR 或 list[StmtIR]（DeclStmt 可能产生多个 LetStmt）。

    不认识的 → UnknownStmt（不报错）。
    """
    if not isinstance(node, dict):
        return UnknownStmt("not_a_dict")

    kind = node.get("kind", "")

    if kind == "CompoundStmt":
        stmts = []
        for c in node.get("inner", []):
            s = parse_stmt(c)
            if isinstance(s, list):
                stmts.extend(s)
            else:
                stmts.append(s)
        return BlockStmt(stmts=stmts)

    if kind == "GCCAsmStmt":
        # Exact x86_64 semantics of dense_upoly_zp::_add_carry3:
        #   addq b0, lo; adcq b1, mid; adcq 0, hi.
        # Clang's JSON AST omits the template string but retains the three
        # output lvalues followed by b0 and b1.  Recognize only that exact
        # operand shape; every other asm statement remains UnknownStmt and is
        # rejected by strict generation.
        inner = node.get("inner", [])
        if len(inner) == 5:
            outputs = [parse_expr(x) for x in inner[:3]]
            if (all(isinstance(x, FieldAccess) for x in outputs) and
                    [x.field_name for x in outputs] == ["lo", "mid", "hi"] and
                    outputs[0].obj == outputs[1].obj == outputs[2].obj):
                state = outputs[0].obj
                b0 = parse_expr(inner[3])
                b1 = parse_expr(inner[4])
                return AssignStmt(
                    target=state,
                    value=Call(
                        callee="word3_addCarry_x86",
                        args=[state, b1, b0],
                        ty=NamedType("Word3"),
                    ),
                )
        return UnknownStmt(kind="GCCAsmStmt")

    if kind == "DeclStmt":
        result = []
        for c in node.get("inner", []):
            if not isinstance(c, dict):
                continue
            child_kind = c.get("kind")
            if child_kind == "VarDecl":
                name = c.get("name", "")
                t_node = c.get("type", {})
                qt = t_node.get("qualType", "") or t_node.get("desugaredQualType", "")
                ty = parse_type(qt, t_node.get("desugaredQualType"))
                # 初始值：inner[0] if present（跳过 TypeLoc 等元信息）
                init = None
                for cc in c.get("inner", []):
                    if isinstance(cc, dict) and cc.get("kind") not in ("TypeLoc",):
                        init = parse_expr(cc)
                        break
                if init is None:
                    # 无初始化：用 default_init
                    init = Call(
                        callee=UnresolvedOp(op_name=f"default_init_{qt}", receiver_ty=ty),
                        args=[],
                        ty=ty,
                    )
                result.append(LetStmt(var=Var(name), ty=ty, value=init))
            elif child_kind == "DecompositionDecl":
                # 结构化绑定：auto [a, b] = pair_expr;
                # 拆为：let _dec := expr; let a := _dec.fst; let b := _dec.snd
                dd_t = c.get("type", {})
                qt = dd_t.get("qualType", "")
                ty = parse_type(qt, dd_t.get("desugaredQualType"))

                # 推导 binding 类型（从 pair/tuple 的 template 参数拆出）
                binding_types: list[TypeIR] = []
                if isinstance(ty, PairType):
                    binding_types = [ty.fst, ty.snd]
                elif isinstance(ty, TupleType):
                    binding_types = list(ty.elems)
                # RefType(PairType) 也要剥一层
                elif isinstance(ty, RefType) and isinstance(ty.inner, PairType):
                    binding_types = [ty.inner.fst, ty.inner.snd]
                elif isinstance(ty, RefType) and isinstance(ty.inner, TupleType):
                    binding_types = list(ty.inner.elems)

                init = None
                bindings = []  # list[(name, TypeIR)]
                idx = 0
                for cc in c.get("inner", []):
                    if isinstance(cc, dict):
                        if cc.get("kind") == "BindingDecl":
                            bname = cc.get("name", "")
                            btype_qt = ""
                            t_node = cc.get("type")
                            if isinstance(t_node, dict):
                                btype_qt = t_node.get("qualType", "") or t_node.get("desugaredQualType", "")
                            if btype_qt:
                                bty = parse_type(btype_qt, t_node.get("desugaredQualType") if isinstance(t_node, dict) else None)
                            elif idx < len(binding_types):
                                bty = binding_types[idx]
                            else:
                                bty = UnknownType("")
                            bindings.append((bname, bty))
                            idx += 1
                        elif init is None and cc.get("kind") not in ("TypeLoc",):
                            init = parse_expr(cc)
                if init is None:
                    init = UnknownExpr("decomp_uninit")
                # 先 let 整个解构目标
                # B4 修复：用单调递增 counter，避免 Python id() 冲突 alias
                global _DECOMP_COUNTER
                _DECOMP_COUNTER += 1
                decomp_var = f"__decomp_{_DECOMP_COUNTER}"
                result.append(LetStmt(
                    var=Var(decomp_var),
                    ty=ty,
                    value=init,
                ))
                # 再按 binding 序分别 let
                for i, (bname, bty) in enumerate(bindings):
                    result.append(LetStmt(
                        var=Var(bname),
                        ty=bty,
                        value=FieldAccess(
                            obj=Var(decomp_var),
                            field_name=f"fst" if i == 0 else f"snd" if i == 1 else f"_{i}",
                        ),
                    ))
            elif child_kind in ("UsingDecl", "TypeAliasDecl"):
                # 忽略：这些在翻译阶段不产生运行时代码
                pass
            else:
                result.append(UnknownStmt(f"decl_{child_kind}"))
        return result if len(result) != 1 else result[0]

    if kind == "IfStmt":
        # 特殊：识别 `if (!cond) __assert_fail(...)` 模式 → RequireStmt
        inner = node.get("inner", [])
        if len(inner) >= 2:
            cond_node = inner[0]
            then_node = inner[1]
            require_stmt = _try_parse_assert_pattern(cond_node, then_node)
            if require_stmt is not None:
                return require_stmt
            cond = parse_expr(cond_node)
            then_body = _parse_stmts(then_node)
            else_body = _parse_stmts(inner[2]) if len(inner) >= 3 else []
            return IfStmt(cond=cond, then_body=then_body, else_body=else_body)
        return UnknownStmt(kind)

    if kind == "WhileStmt":
        inner = node.get("inner", [])
        if len(inner) >= 2:
            cond = parse_expr(inner[0])
            body = _parse_stmts(inner[1])
            # C/C++ permits an assignment as the controlling expression,
            # e.g. `while ((c = a % b))`.  HIR expressions are pure, so make
            # that sequencing explicit: initialize once before the loop and
            # repeat the assignment at the bottom of each iteration.  This
            # form is used only when the body has no `continue`, which would
            # otherwise bypass the bottom assignment.
            def assignment_core(e):
                while isinstance(e, Cast):
                    e = e.expr
                if isinstance(e, BinOp) and e.op == "=" and isinstance(e.lhs, Var):
                    return e.lhs, e.rhs
                return None

            def replace_assignment(e, lhs):
                if isinstance(e, Cast):
                    return Cast(expr=replace_assignment(e.expr, lhs),
                                source_ty=e.source_ty, target_ty=e.target_ty,
                                cast_kind=e.cast_kind)
                if isinstance(e, BinOp) and e.op == "=":
                    return lhs
                return e

            def has_continue(stmts):
                for stmt in stmts:
                    if isinstance(stmt, ContinueStmt):
                        return True
                    if isinstance(stmt, IfStmt) and (
                        has_continue(stmt.then_body) or has_continue(stmt.else_body)):
                        return True
                    if isinstance(stmt, BlockStmt) and has_continue(stmt.stmts):
                        return True
                return False

            core = assignment_core(cond)
            if core is not None and not has_continue(body):
                lhs, rhs = core
                update = AssignStmt(target=lhs, value=rhs)
                pure_cond = replace_assignment(cond, lhs)
                return BlockStmt(stmts=[update,
                    WhileStmt(cond=pure_cond, body=[*body, update])])
            return WhileStmt(cond=cond, body=body)
        return UnknownStmt(kind)

    if kind == "ForStmt":
        # Clang JSON: ForStmt inner = [init, null_placeholder?, cond, step, body]
        inner = node.get("inner", [])
        # 标准位置：inner[0]=init, [1]=null/placeholder, [2]=cond, [3]=step, [4]=body
        init_node = inner[0] if len(inner) > 0 else None
        cond_node = inner[2] if len(inner) > 2 else None
        step_node = inner[3] if len(inner) > 3 else None
        body_node = inner[4] if len(inner) > 4 else None
        init = _parse_stmts(init_node) if init_node else []
        cond = parse_expr(cond_node) if cond_node else Lit(True, BaseType.BOOL)
        # The discarded value can be an assignment, including a compound
        # update with a Clang computation type distinct from the target.
        step = _parse_stmts(step_node) if step_node else []
        body = _parse_stmts(body_node) if body_node else []
        return ForStmt(init=init, cond=cond, step=step, body=body)

    if kind == "CXXForRangeStmt":
        # Clang AST inner 约定：
        #   [0] init stmt（通常是 null placeholder）
        #   [1] DeclStmt __range1（container init）
        #   [2] DeclStmt __begin1
        #   [3] DeclStmt __end1
        #   [4] 循环条件（__begin1 != __end1）
        #   [5] 循环步进（++__begin1）
        #   [6] DeclStmt 循环变量 var（或 DecompositionDecl 结构化绑定）
        #   [7] body（可能是 CompoundStmt 或 单个表达式/语句）
        inner = node.get("inner", [])
        var = Var("__range_var")
        var_ty: TypeIR = UnknownType("")
        container: ExprIR = UnknownExpr("container")
        body: list[StmtIR] = []
        decomposition: list[Var] | None = None
        is_mutable_ref = False  # P0-1 修复：loop var 是否 auto&（非 const ref）

        def extract_varDecl_or_decomp(declstmt: dict):
            """从 DeclStmt 里找 VarDecl 或 DecompositionDecl。"""
            for cc in declstmt.get("inner", []):
                if isinstance(cc, dict) and cc.get("kind") in ("VarDecl", "DecompositionDecl"):
                    return cc
            return None

        def find_init_expr(vardecl: dict):
            """从 VarDecl 的 inner 里找初始化表达式（第一个非 child Decl）。"""
            for ccc in vardecl.get("inner", []):
                if isinstance(ccc, dict):
                    # 跳过 TypeLoc 等元信息
                    if ccc.get("kind") not in ("TypeLoc", "NamespaceSpec"):
                        return ccc
            return None

        # inner[1]: __range1 DeclStmt → container
        if len(inner) > 1 and isinstance(inner[1], dict) and inner[1].get("kind") == "DeclStmt":
            vd = extract_varDecl_or_decomp(inner[1])
            if vd and vd.get("kind") == "VarDecl":
                init = find_init_expr(vd)
                if init:
                    container = parse_expr(init)

        # inner[6]: 循环变量或结构化绑定
        if len(inner) > 6 and isinstance(inner[6], dict) and inner[6].get("kind") == "DeclStmt":
            vd = extract_varDecl_or_decomp(inner[6])
            if vd:
                if vd.get("kind") == "DecompositionDecl":
                    decomposition = [
                        Var(b.get("name", ""))
                        for b in vd.get("inner", [])
                        if isinstance(b, dict) and b.get("kind") == "BindingDecl"
                    ]
                    # DecompositionDecl 自身的 qualType 是 pair 类型
                    dd_t = vd.get("type", {})
                    qt = dd_t.get("qualType", "")
                    var_ty = parse_type(qt, dd_t.get("desugaredQualType"))
                    var = Var("__decomp")  # 占位，解构由 Pass 4 完成
                    # A const map key does not make the pair itself const.
                    is_mutable_ref = isinstance(var_ty, RefType) and not var_ty.is_const
                elif vd.get("kind") == "VarDecl":
                    nm = vd.get("name", "")
                    vd_t = vd.get("type", {})
                    qt = vd_t.get("qualType", "")
                    var = Var(nm)
                    var_ty = parse_type(qt, vd_t.get("desugaredQualType"))
                    # P0-1：`for (auto& x : c)` qt 是 `T &`；`const auto& x` qt 是 `const T &`
                    # A const map key does not make the pair itself const.
                    is_mutable_ref = isinstance(var_ty, RefType) and not var_ty.is_const

        # inner[7]: body（可能是 CompoundStmt 或单语句）
        if len(inner) > 7 and isinstance(inner[7], dict):
            body = _parse_stmts(inner[7])

        return RangeForStmt(
            var=var, var_ty=var_ty,
            container=container, body=body,
            decomposition=decomposition,
            is_mutable_ref=is_mutable_ref,
        )

    if kind == "DoStmt":
        inner = node.get("inner", [])
        if len(inner) >= 2:
            body = _parse_stmts(inner[0])
            cond = parse_expr(inner[1])
            return DoWhileStmt(body=body, cond=cond)
        return UnknownStmt(kind)

    if kind == "BreakStmt":
        return BreakStmt()

    if kind == "ContinueStmt":
        return ContinueStmt()

    if kind == "ReturnStmt":
        inner = node.get("inner", [])
        if not inner:
            return ReturnStmt(value=None)
        returned = inner[0]
        # On a terminal return, moving a vector returns the operand's elements.
        # Clang identifies the move overload; arity alone also matches resize.
        args = returned.get("inner", [])
        if returned.get("kind") == "CXXConstructExpr" and len(args) == 1:
            target = returned.get("type", {})
            target_type = _std_name(target.get("desugaredQualType") or target.get("qualType", ""))
            if (target_type.startswith("std::vector<") and _same_type_ctor(returned, move=True)
                    and args[0].get("valueCategory") == "xvalue"):
                returned = args[0]
        return ReturnStmt(value=parse_expr(returned))

    if kind == "NullStmt":
        return BlockStmt(stmts=[])

    # assert 的三元表达式形式：
    #   (cond ? (void)0 : __assert_fail(...))
    # Clang 预处理把 `assert(cond)` 展开成这种形式，作为 ExprStmt 出现。
    # 可能被 CStyleCastExpr(void) / ExprWithCleanups / CXXBindTemporaryExpr / ParenExpr 等包裹。
    unwrapped = _unwrap_expr(node)
    if isinstance(unwrapped, dict) and unwrapped.get("kind") == "ConditionalOperator":
        assert_req = _try_parse_assert_ternary(unwrapped)
        if assert_req is not None:
            return assert_req

    # 表达式语句
    if kind in ("BinaryOperator", "UnaryOperator", "CallExpr",
                "CXXOperatorCallExpr", "CXXMemberCallExpr", "CompoundAssignOperator"):
        # 作为顶层语句 → 识别为 AssignStmt/CompoundAssignStmt 或 ExprStmt
        if kind == "BinaryOperator" and node.get("opcode") == "=":
            inner = node.get("inner", [])
            if len(inner) >= 2:
                lhs = parse_expr(inner[0])
                rhs = parse_expr(inner[1])
                return AssignStmt(target=lhs, value=rhs)
        if kind == "CompoundAssignOperator":
            op = node.get("opcode", "?")  # "+=", "-=", ...
            base_op = op[:-1] if len(op) > 1 else op  # "+=" → "+"
            inner = node.get("inner", [])
            if len(inner) >= 2:
                return CompoundAssignStmt(
                    target=parse_expr(inner[0]),
                    op=base_op,
                    compute_ty=parse_type(node.get("computeResultType", {}).get("qualType", "")),
                    value=parse_expr(inner[1]),
                )
        # 其他表达式 → ExprStmt
        return ExprStmt(expr=parse_expr(node))

    # 其他表达式（作为语句）
    if kind in ("ImplicitCastExpr", "CStyleCastExpr",
                "CXXStaticCastExpr", "CXXBindTemporaryExpr",
                "MaterializeTemporaryExpr", "ExprWithCleanups",
                "ParenExpr", "CXXConstructExpr", "ConditionalOperator",
                "DeclRefExpr", "IntegerLiteral", "StringLiteral",
                "MemberExpr", "ArraySubscriptExpr"):
        return ExprStmt(expr=parse_expr(node))

    # 未识别
    children = []
    for c in node.get("inner", []):
        s = parse_stmt(c)
        if isinstance(s, list):
            children.extend(s)
        else:
            children.append(s)
    return UnknownStmt(kind=kind, children=children)


def _parse_stmts(node: Any) -> list[StmtIR]:
    """解析一个 node（通常是 CompoundStmt）为 stmt list。
    单语句 body（不在 CompoundStmt 内）也处理。"""
    if not isinstance(node, dict):
        return []
    if node.get("kind") == "CompoundStmt":
        result = []
        for c in node.get("inner", []):
            s = parse_stmt(c)
            if isinstance(s, list):
                result.extend(s)
            else:
                result.append(s)
        return result
    # 单语句
    s = parse_stmt(node)
    return s if isinstance(s, list) else [s]


# ============================================================
# Assert 模式识别
# ============================================================

def _try_parse_assert_pattern(cond_node: Any, then_node: Any) -> RequireStmt | None:
    """识别 `if (!cond) __assert_fail(...)` → RequireStmt(cond, ...).

    C++ assert(cond) 在 debug 编译时展开为 if (!cond) __assert_fail(msg,...)。
    """
    if not isinstance(then_node, dict):
        return None
    # then_node 可能是 CompoundStmt 包装单个 __assert_fail 调用，或直接 CallExpr
    assert_call = _find_assert_fail_call(then_node)
    if assert_call is None:
        return None

    # cond 应该是 UnaryOperator(!, cond_inner)
    if not isinstance(cond_node, dict):
        return None
    if cond_node.get("kind") != "UnaryOperator" or cond_node.get("opcode") != "!":
        return None
    inner = cond_node.get("inner", [])
    if not inner:
        return None
    true_cond = parse_expr(inner[0])
    return RequireStmt(
        cond=true_cond,
        name="h_assert",
        source="assert",
    )


def _find_assert_fail_call(node: Any) -> dict | None:
    """递归查找 `__assert_fail(...)` CallExpr。"""
    if not isinstance(node, dict):
        return None
    kind = node.get("kind", "")
    if kind == "CallExpr":
        inner = node.get("inner", [])
        if inner:
            callee_name = _extract_callee_name(inner[0])
            if callee_name in ("__assert_fail", "__assert_rtn", "__assert"):
                return node
    if kind in ("CompoundStmt", "BlockStmt",
                # 经常包装 __assert_fail 的节点
                "ImplicitCastExpr", "CStyleCastExpr",
                "ExprWithCleanups", "CXXBindTemporaryExpr",
                "MaterializeTemporaryExpr", "ParenExpr"):
        for c in node.get("inner", []):
            found = _find_assert_fail_call(c)
            if found:
                return found
    return None


_UNWRAP_KINDS = {
    "CStyleCastExpr", "CXXBindTemporaryExpr", "MaterializeTemporaryExpr",
    "ExprWithCleanups", "ParenExpr", "ImplicitCastExpr",
}


def _unwrap_expr(node: Any) -> Any:
    """剥离对语义无贡献的 wrapper（cast 到 void、临时对象绑定等），
    返回最内层的有意义节点。用于识别嵌套 wrapper 下的 assert 三元。"""
    current = node
    while isinstance(current, dict) and current.get("kind") in _UNWRAP_KINDS:
        inner = current.get("inner", [])
        if not inner:
            break
        current = inner[0]
    return current


def _try_parse_assert_ternary(cond_op_node: dict) -> RequireStmt | None:
    """识别 `cond ? (void)0 : __assert_fail(...)` ConditionalOperator
    作为 assert 展开的等价形式 → RequireStmt(cond)。

    ConditionalOperator 的 inner 有 3 个子节点：[cond, then_e, else_e]。
    模式：else_e 含 `__assert_fail(...)` 调用。
    """
    if not isinstance(cond_op_node, dict):
        return None
    if cond_op_node.get("kind") != "ConditionalOperator":
        return None
    inner = cond_op_node.get("inner", [])
    if len(inner) < 3:
        return None
    # Darwin expands assert(c) as __builtin_expect(!c, 0) ? fail : void.
    # Recover the positive condition before the UB/SSA passes see it.
    if _find_assert_fail_call(inner[1]) is not None:
        test = _unwrap_expr(inner[0])
        args = test.get("inner", [])
        if (test.get("kind") == "CallExpr" and len(args) == 3
                and _extract_callee_name(args[0]) == "__builtin_expect"
                and inner[2].get("castKind") == "ToVoid"):
            neg = _unwrap_expr(args[1])
            if neg.get("kind") == "UnaryOperator" and neg.get("opcode") == "!":
                return RequireStmt(cond=parse_expr(neg["inner"][0]), name="h_assert", source="assert")
        return None
    # else 分支递归查 __assert_fail
    else_branch = inner[2]
    assert_call = _find_assert_fail_call(else_branch)
    if assert_call is None:
        return None
    # then 分支应该是 (void)0 或类似 void 操作；不强制检查
    test = inner[0]
    if (test.get("kind") == "CXXStaticCastExpr" and test.get("castKind") == "NoOp"
            and test.get("type", {}).get("qualType") == "bool"):
        test = test["inner"][0]
    cond_expr = parse_expr(test)
    return RequireStmt(
        cond=cond_expr,
        name="h_assert",
        source="assert",
    )


# ============================================================
# Pass 1 入口
# ============================================================

_DECOMP_COUNTER: int = 0  # Names only need to be unique within a function.


def parse_pass(ast_json: dict) -> HIRFunc:
    """AST free/member function node → HIRFunc（HIR₀ 阶段）。

    普通入口是具体 `FunctionDecl`。C++ 类依赖闭包还会传入具体
    `CXXMethodDecl`; 这时显式补入 `this` 参数，使后续纯函数化 pass 能把
    receiver mutation 与普通 ref-out 参数统一处理。
    """
    global _DECOMP_COUNTER
    _DECOMP_COUNTER = 0
    if not isinstance(ast_json, dict):
        raise TranslationError("parse", "<unknown>", "AST not a dict")
    decl_kind = ast_json.get("kind")
    if decl_kind not in ("FunctionDecl", "CXXMethodDecl", "CXXConstructorDecl"):
        raise TranslationError(
            "parse", ast_json.get("name", "<unknown>"),
            f"expected function/method/constructor declaration, got {decl_kind}",
        )

    base_name = ast_json.get("name", "")
    mangled_name = ast_json.get("mangledName", "")
    qual_type = ast_json.get("type", {}).get("qualType", "")

    # 解析参数
    params = []
    if decl_kind == "CXXMethodDecl" and ast_json.get("storageClass") != "static":
        is_const_method = qual_type.rstrip().endswith(" const")
        params.append(HIRParam(
            name="this",
            ty=NamedType("DenseUPolyZp"),
            is_ref=not is_const_method,
            is_const_ref=is_const_method,
            is_output=not is_const_method,
        ))
    body_node: Any = None
    ctor_initializers: list[dict] = []
    for c in ast_json.get("inner", []):
        if not isinstance(c, dict):
            continue
        k = c.get("kind")
        if k == "ParmVarDecl":
            params.append(parse_param(c))
        elif k == "CXXCtorInitializer":
            ctor_initializers.append(c)
        elif k == "CompoundStmt":
            body_node = c

    from class_map import OPTIONAL_OUTPUT_TYPES
    output = OPTIONAL_OUTPUT_TYPES.get((base_name, len(params)))
    if output is not None:
        param = [c for c in ast_json["inner"] if c.get("kind") == "ParmVarDecl"][-1]
        default = param.get("inner", [])
        if (params[-1].ty != PtrType(output) or len(default) != 1
                or parse_expr(default[0]) != Lit(None, PtrType(output))):
            raise ValueError(f"{base_name}: expected a default-null output pointer")

    # 返回类型
    ret_ty = (NamedType("DenseUPolyZp") if decl_kind == "CXXConstructorDecl"
              else parse_return_type(qual_type))

    # body
    if body_node:
        body_stmt = parse_stmt(body_node)
        if isinstance(body_stmt, BlockStmt):
            body = body_stmt.stmts
        elif isinstance(body_stmt, list):
            body = body_stmt
        else:
            body = [body_stmt]
    else:
        body = []

    if decl_kind == "CXXConstructorDecl":
        this_var = Var(name="this", version=0, ty=NamedType("DenseUPolyZp"))
        prefix: list[StmtIR] = [LetStmt(
            var=this_var,
            ty=NamedType("DenseUPolyZp"),
            value=Call(callee="DenseUPolyZp.mk", args=[
                ArrayLit(elems=[], elem_ty=BaseType.UINT64),
                Lit(0, BaseType.UINT64), Lit(0, BaseType.UINT64),
                Lit(0, BaseType.UINT32),
            ], ty=NamedType("DenseUPolyZp")),
        )]
        for init in ctor_initializers:
            field = (init.get("anyInit") or {}).get("name", "")
            inners = init.get("inner", [])
            if not field or not inners:
                continue
            field_decl = init.get("anyInit") or {}
            field_type = parse_type(
                (field_decl.get("type") or {}).get("qualType", ""),
                (field_decl.get("type") or {}).get("desugaredQualType"))
            init_expr = parse_expr(inners[0])
            # A default-constructed std::vector<uint64_t> is the empty C++
            # coefficient buffer.  Record that exact initializer directly;
            # it is not an algorithmic replacement.
            if field == "_coeffs" and isinstance(init_expr, Call) and not init_expr.args:
                init_expr = ArrayLit(elems=[], elem_ty=BaseType.UINT64)
            prefix.append(AssignStmt(
                target=FieldAccess(obj=this_var, field_name=field, ty=field_type),
                value=init_expr,
            ))

        def ctor_returns(stmts: list[StmtIR]) -> list[StmtIR]:
            out: list[StmtIR] = []
            for stmt in stmts:
                if isinstance(stmt, ReturnStmt) and stmt.value is None:
                    out.append(ReturnStmt(value=this_var))
                elif isinstance(stmt, IfStmt):
                    out.append(IfStmt(
                        cond=stmt.cond,
                        then_body=ctor_returns(stmt.then_body),
                        else_body=ctor_returns(stmt.else_body)))
                elif isinstance(stmt, BlockStmt):
                    out.append(BlockStmt(stmts=ctor_returns(stmt.stmts)))
                else:
                    out.append(stmt)
            return out

        body = prefix + ctor_returns(body) + [ReturnStmt(value=this_var)]

    # 实例化 suffix（基于 qual_type）
    instance_suffix = _infer_instance_suffix(qual_type)

    func = HIRFunc(
        base_name=base_name,
        instance_suffix=instance_suffix,
        mangled_name=mangled_name,
        qual_type=qual_type,
        params=params,
        ret_ty=ret_ty,
        body=body,
    )
    _propagate_var_types(func)
    return func


# ============================================================
# Post-pass: typectx 传播（覆盖 Clang AST 里残留的 DependentType）
# ============================================================

def _is_unresolved(ty) -> bool:
    """判断 ty 是否属于 `DependentType` / `ValueType` / `ResultType` / `StlInternal`
    等 Clang typedef 未穿透的占位类型。"""
    if isinstance(ty, NamedType):
        return ty.name in ("DependentType", "ValueType", "ResultType", "StlInternal",
                           "KeyType", "ArgType")
    if isinstance(ty, UnknownType):
        return True
    return False


def _propagate_var_types(func):
    """Post-pass：walk HIR₀，维护 typectx 把 Var/Cast 里残留的 DependentType
    用声明时的具体类型覆盖。覆盖三类输入：
      - 函数参数（param.ty）
      - LetStmt（var.ty）
      - RangeForStmt 的 var_ty + decomposition bindings（从 container 元素类型推）
    对 Cast.source_ty 若为 unresolved 且 inner Var 在 typectx 里，覆盖 source_ty。
    """
    typectx: dict[str, 'TypeIR'] = {}
    # 参数
    for p in func.params:
        if not _is_unresolved(p.ty):
            typectx[p.name] = p.ty

    def propagate_expr(e):
        """返回可能被覆盖 ty 的新 Expr。"""
        if isinstance(e, Var):
            if _is_unresolved(e.ty) and e.name in typectx:
                return Var(name=e.name, version=e.version, ty=typectx[e.name])
            return e
        if isinstance(e, Cast):
            new_inner = propagate_expr(e.expr)
            new_source = e.source_ty
            new_target = e.target_ty
            if _is_unresolved(new_source):
                inner_ty = _expr_ty(new_inner)
                if inner_ty is not None and not _is_unresolved(inner_ty):
                    new_source = inner_ty
            # 对"同一类型"cast（LValueToRValue / NoOp / 剥 ref 等），若 source 已知
            # 而 target 仍未解析，把 target 同步为 source（它们本就应等价）
            _IDENTITY_KINDS = ("LValueToRValue", "NoOp", "ToVoid",
                               "BuiltinFnToFnPtr", "ArrayToPointerDecay",
                               "FunctionToPointerDecay")
            if (e.cast_kind in _IDENTITY_KINDS
                    and not _is_unresolved(new_source)
                    and _is_unresolved(new_target)):
                new_target = new_source
            return Cast(expr=new_inner, source_ty=new_source,
                        target_ty=new_target, cast_kind=e.cast_kind)
        if isinstance(e, Call):
            return Call(callee=e.callee,
                        args=[propagate_expr(a) for a in e.args],
                        ty=e.ty)
        if isinstance(e, BinOp):
            return BinOp(op=e.op, lhs=propagate_expr(e.lhs),
                         rhs=propagate_expr(e.rhs), ty=e.ty)
        if isinstance(e, UnaryOp):
            return UnaryOp(op=e.op, operand=propagate_expr(e.operand), ty=e.ty)
        if isinstance(e, CondExpr):
            return CondExpr(cond=propagate_expr(e.cond),
                            then_e=propagate_expr(e.then_e),
                            else_e=propagate_expr(e.else_e), ty=e.ty)
        if isinstance(e, FieldAccess):
            return FieldAccess(obj=propagate_expr(e.obj),
                               field_name=e.field_name, ty=e.ty)
        if isinstance(e, ArrayAccess):
            return ArrayAccess(arr=propagate_expr(e.arr),
                               idx=propagate_expr(e.idx), ty=e.ty)
        if isinstance(e, TupleExpr):
            return TupleExpr(elems=[propagate_expr(x) for x in e.elems], ty=e.ty)
        if isinstance(e, ArrayLit):
            return ArrayLit(elems=[propagate_expr(x) for x in e.elems], elem_ty=e.elem_ty)
        if isinstance(e, LambdaExpr):
            return LambdaExpr(captures=e.captures, params=e.params,
                              body=[propagate_stmt(s) for s in e.body], ty=e.ty)
        return e

    def _expr_ty(e):
        """取表达式的 ty 字段；Cast 用 target_ty。"""
        if isinstance(e, Cast):
            return e.target_ty
        return getattr(e, "ty", None)

    def propagate_stmt(s):
        if isinstance(s, LetStmt):
            new_val = propagate_expr(s.value) if s.value else None
            if not _is_unresolved(s.ty):
                typectx[s.var.name] = s.ty
            elif new_val is not None:
                et = _expr_ty(new_val)
                if et is not None and not _is_unresolved(et):
                    typectx[s.var.name] = et
            return LetStmt(var=s.var, ty=s.ty, value=new_val)
        if isinstance(s, AssignStmt):
            return AssignStmt(target=propagate_expr(s.target),
                              value=propagate_expr(s.value))
        if isinstance(s, CompoundAssignStmt):
            return CompoundAssignStmt(target=propagate_expr(s.target), op=s.op, compute_ty=s.compute_ty,
                                      value=propagate_expr(s.value))
        if isinstance(s, IfStmt):
            return IfStmt(cond=propagate_expr(s.cond),
                          then_body=[propagate_stmt(t) for t in s.then_body],
                          else_body=[propagate_stmt(t) for t in s.else_body])
        if isinstance(s, WhileStmt):
            return WhileStmt(cond=propagate_expr(s.cond),
                             body=[propagate_stmt(t) for t in s.body])
        if isinstance(s, DoWhileStmt):
            return DoWhileStmt(cond=propagate_expr(s.cond) if s.cond else None,
                               body=[propagate_stmt(t) for t in s.body])
        if isinstance(s, ForStmt):
            return ForStmt(init=[propagate_stmt(t) for t in s.init],
                           cond=propagate_expr(s.cond) if s.cond else None,
                           step=[propagate_stmt(t) for t in s.step],
                           body=[propagate_stmt(t) for t in s.body])
        if isinstance(s, RangeForStmt):
            # RangeFor 的 var_ty 已知，注册 var；decomposition 从 var_ty 推各字段
            if not _is_unresolved(s.var_ty):
                typectx[s.var.name] = s.var_ty
            elem_ty = s.var_ty
            while isinstance(elem_ty, RefType):
                elem_ty = elem_ty.inner
            if s.decomposition and isinstance(elem_ty, PairType):
                if len(s.decomposition) >= 1:
                    typectx[s.decomposition[0].name] = elem_ty.fst
                if len(s.decomposition) >= 2:
                    typectx[s.decomposition[1].name] = elem_ty.snd
            return RangeForStmt(var=s.var, var_ty=s.var_ty,
                                container=propagate_expr(s.container),
                                body=[propagate_stmt(t) for t in s.body],
                                decomposition=s.decomposition,
                                is_mutable_ref=s.is_mutable_ref)
        if isinstance(s, ReturnStmt):
            return ReturnStmt(value=propagate_expr(s.value) if s.value else None)
        if isinstance(s, RequireStmt):
            return RequireStmt(cond=propagate_expr(s.cond), name=s.name, source=s.source)
        if isinstance(s, ExprStmt):
            return ExprStmt(expr=propagate_expr(s.expr))
        if isinstance(s, BlockStmt):
            return BlockStmt(stmts=[propagate_stmt(t) for t in s.stmts])
        return s

    # 原地替换 body
    new_body = [propagate_stmt(s) for s in func.body]
    func.body = new_body


def _infer_instance_suffix(qual_type: str) -> str:
    """根据 qualType 推断 factorize 3 实例的后缀。其他函数无后缀。"""
    if not qual_type:
        return ""
    qual_type = qual_type.replace("clpoly::less", "less")
    if "upolynomial_<ZZ>" in qual_type:
        return "upoly"
    # polynomial_<ZZ, grlex_<less>> 先检查（比 lex_<less> 更具体）
    if "grlex_<less>" in qual_type:
        return "grlex"
    if "lex_<less>" in qual_type:
        return "lex"
    return ""


# ============================================================
# 不变量检查（HIR₀ — 宽松）
# ============================================================

# IR 节点的联合类型（仅 HIR Stmt/Expr，不递归到 TypeIR 防止循环）
_IR_NODE_TYPES = (
    # Stmt 家族
    LetStmt, AssignStmt, CompoundAssignStmt,
    IfStmt, WhileStmt, ForStmt, RangeForStmt, DoWhileStmt,
    BreakStmt, ContinueStmt, ReturnStmt,
    RequireStmt, ExprStmt, BlockStmt, UnknownStmt,
    # Expr 家族
    Var, Lit, BinOp, UnaryOp, CondExpr, UnresolvedOp, Call,
    ArrayAccess, FieldAccess, Cast, Capture, LambdaExpr,
    BlockExpr, TupleExpr, ArrayLit, UnknownExpr,
)


def _walk_ir(node, visitor):
    """只递归 IR Stmt/Expr 节点（不追 TypeIR 防循环）。"""
    if not isinstance(node, _IR_NODE_TYPES):
        return
    visitor(node)
    # 通过反射收集子 IR 节点
    for fname in node.__dataclass_fields__:
        v = getattr(node, fname)
        if isinstance(v, _IR_NODE_TYPES):
            _walk_ir(v, visitor)
        elif isinstance(v, list):
            for x in v:
                _walk_ir(x, visitor)
        elif isinstance(v, dict):
            for x in v.values():
                _walk_ir(x, visitor)


def assert_hir0_invariant(func: HIRFunc):
    """HIR₀ 出口 assert。
    允许 UnknownStmt/UnknownExpr，但打印数量警告。"""
    unknown_count = 0

    def visit(node):
        nonlocal unknown_count
        if isinstance(node, (UnknownStmt, UnknownExpr)):
            unknown_count += 1

    for s in func.body:
        _walk_ir(s, visit)

    if unknown_count > 0:
        import sys as _sys
        print(
            f"[parse] WARNING: {func.base_name} has {unknown_count} Unknown nodes",
            file=_sys.stderr,
        )
