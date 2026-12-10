"""Keeping rounded floats out of a program, however they are made.

Python rounds `1 / 10` and `10 ** -1` to floats, which can make a false claim pass and a
true one fail. So before a program runs, its divisions and powers are replaced with exact
ones, and everything it compares is checked. Code outside the program, such as Python's
`math` module, can still make a float, and it may be printed but never compared.
"""

import ast
from fractions import Fraction
from typing import Any

from chemlean.errors import ChemError

_ROUNDED = (float, complex)
"""A tuple, because `isinstance` is much slower with `float | complex`, and runs very often."""


def divide(a: Any, b: Any) -> Any:
    """`a / b`, as a fraction if both are whole numbers."""
    if isinstance(a, int) and isinstance(b, int):
        if b == 0:
            raise ChemError("division by zero")
        return Fraction(a, b)
    return a / b


def power(a: Any, b: Any) -> Any:
    """`a ** b`, as a fraction if `a` is a whole number and `b` is a negative one."""
    if isinstance(a, int) and isinstance(b, int) and b < 0:
        if a == 0:
            raise ChemError("division by zero")
        return Fraction(a) ** b
    result = a**b
    if isinstance(result, _ROUNDED) and not isinstance(a, _ROUNDED):
        raise ChemError(
            f"{a} to the power {b} is not exact; use sqrt(x), or exp(y * log(x)) for x ** y"
        )
    return result


def comparable(value: Any) -> Any:
    """Return `value`, raising `ChemError` if it is a float."""
    if isinstance(value, _ROUNDED):
        raise ChemError(
            f"{value!r} is a rounded float, so it cannot be compared; "
            "use exact(...), or the functions that come with Chemlean"
        )
    return value


# These are the names that a rewritten program calls the functions above by.
FUNCTIONS = {"__divide__": divide, "__power__": power, "__comparable__": comparable}
_OPERATORS: dict[type[ast.operator], str] = {ast.Div: "__divide__", ast.Pow: "__power__"}


def _call(name: str, arguments: list[ast.expr], at: ast.expr | ast.stmt) -> ast.Call:
    call = ast.Call(ast.Name(name, ast.Load()), arguments, [])
    return ast.fix_missing_locations(ast.copy_location(call, at))


def _checked(value: ast.expr) -> ast.expr:
    """An operand of a comparison. Constants were already checked when they were read."""
    return value if isinstance(value, ast.Constant) else _call("__comparable__", [value], value)


class _Exact(ast.NodeTransformer):
    """Replaces what could make a float, or compare one, with a call to a function above."""

    def visit_BinOp(self, node: ast.BinOp) -> ast.expr:
        self.generic_visit(node)
        name = _OPERATORS.get(type(node.op))
        return _call(name, [node.left, node.right], node) if name else node

    def visit_AugAssign(self, node: ast.AugAssign) -> ast.stmt:
        self.generic_visit(node)
        name = _OPERATORS.get(type(node.op))
        if name is None:
            return node
        if not isinstance(node.target, ast.Name):
            sign = "/" if isinstance(node.op, ast.Div) else "**"
            raise SyntaxError(
                f"write x = x {sign} y in full, because {sign}= works only on a plain name",
                ("", node.lineno, None, None),
            )
        before = ast.copy_location(ast.Name(node.target.id, ast.Load()), node.target)
        after = ast.Assign([node.target], _call(name, [before, node.value], node))
        return ast.copy_location(after, node)

    def visit_Compare(self, node: ast.Compare) -> ast.expr:
        self.generic_visit(node)
        node.left = _checked(node.left)
        node.comparators = [_checked(x) for x in node.comparators]
        return node


def without_floats(tree: ast.Module) -> ast.Module:
    """Rewrite a program, in place, so that it stays exact. It needs `FUNCTIONS` to run."""
    result = _Exact().visit(tree)
    assert isinstance(result, ast.Module)
    return result
