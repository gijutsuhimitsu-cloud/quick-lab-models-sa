# SPDX-License-Identifier: MIT
"""外から取った pickle を、許す型を絞って読む。

pickle はそのまま読むと、中に書かれた任意の関数が動く。ここでは
 1. scan()：読み込まずに、pickle が呼ぼうとする名前（GLOBAL）だけを数える。
 2. loads()：下の ALLOWED に無い名前が出たら、動かさずに止める。
の 2 つだけを使う。ALLOWED は numpy の配列を組み立てるのに要る物と、空の入れ物だけ。
"""
import io
import pickle
import pickletools

ALLOWED = {
    ("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct"),
    ("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"),
    ("numpy.core.numeric", "_frombuffer"), ("numpy._core.numeric", "_frombuffer"),
    ("numpy", "ndarray"), ("numpy", "dtype"),
    ("collections", "OrderedDict"), ("builtins", "set"), ("builtins", "frozenset"),
    ("builtins", "slice"), ("builtins", "range"), ("builtins", "complex"), ("builtins", "bytearray"),
}


class Blocked(pickle.UnpicklingError):
    pass


class _Restricted(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in ALLOWED:
            return super().find_class(module, name)
        raise Blocked(f"許していない名前: {module}.{name}")


def loads(data: bytes):
    return _Restricted(io.BytesIO(data)).load()


def scan(data: bytes):
    """読み込まずに、(module, name) の集合を返す。STACK_GLOBAL は直前の 2 つの文字列から拾う。"""
    out, strings = set(), []
    for op, arg, _pos in pickletools.genops(data):
        if op.name == "GLOBAL":
            mod, _, name = arg.partition(" ")
            out.add((mod, name))
        elif op.name in ("SHORT_BINUNICODE", "BINUNICODE", "BINUNICODE8", "UNICODE", "SHORT_BINSTRING", "BINSTRING", "STRING"):
            strings.append(arg if isinstance(arg, str) else arg.decode("latin-1"))
        elif op.name == "STACK_GLOBAL" and len(strings) >= 2:
            out.add((strings[-2], strings[-1]))
    return out
