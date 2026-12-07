"""AST guard tests preventing fabricated literals or defaults in EDS parsers."""

import ast
from pathlib import Path
import re

PARSER_FILES = [
    Path("qpcr_pipeline/eds_parser.py"),
    Path("qpcr_pipeline/eds_v1_parser.py"),
    Path("qpcr_pipeline/eds_v1_vendor.py"),
    Path("qpcr_pipeline/eds_v1_heuristic.py"),
    Path("qpcr_pipeline/eds_v2_parser.py"),
]
ALL_EDS_FILES = PARSER_FILES + [Path("qpcr_pipeline/eds_params.py")]
AUDITED_EXTRA_FILES = [
    Path("qpcr_pipeline/pptx_builder.py"),
    Path("qpcr_pipeline/pptx_helpers.py"),
    Path("qpcr_pipeline/control_roles.py"),
]

# Reviewed allowlist of numeric constants permitted in parser modules (outside eds_params.py).
ALLOWED_NUMBERS = {
    0,       # zero index / empty count / zero value
    1,       # 1-based indexing / ddof=1 / gradient min length / single-element check
    2,       # two-element tuple / index arithmetic
    -1,      # last element index / v2 undetermined Cq sentinel
    -1.0,    # v2 undetermined Cq default
    3,       # TCStageFlags amplification stage code (3)
    4,       # TCStageFlags melt stage code (4)
    6,       # 48-well row count in _BLOCK_TYPE_GEOMETRY
    8,       # 96-well row / 48-well col count in _BLOCK_TYPE_GEOMETRY
    12,      # 96-well col count in _BLOCK_TYPE_GEOMETRY
    16,      # 384-well row count in _BLOCK_TYPE_GEOMETRY
    24,      # 384-well col count in _BLOCK_TYPE_GEOMETRY
    32,      # 1536-well row count in _BLOCK_TYPE_GEOMETRY
    48,      # 1536-well col count in _BLOCK_TYPE_GEOMETRY
    65,      # ASCII 'A' for row letter conversion chr(65 + row_idx)
    1000.0,  # epoch milliseconds -> seconds conversion
}

FORBIDDEN_STRING_RE = re.compile(r"QuantStudio|Applied Biosystems|Appletini|\bv\d", re.IGNORECASE)


def _is_in_log_or_raise(parents):
    for p in reversed(parents):
        if isinstance(p, ast.Raise):
            return True
        if isinstance(p, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "msg" for t in p.targets):
            return True
        if isinstance(p, ast.Call) and isinstance(p.func, ast.Attribute):
            if p.func.attr in ("warning", "info", "error", "debug", "exception"):
                return True
    return False


def test_r1_no_unreviewed_numeric_constants():
    for path in PARSER_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
                assert node.value in ALLOWED_NUMBERS, (
                    f"{path}:{node.lineno}: unreviewed numeric literal {node.value!r}"
                )


def test_r2_no_bare_constants_in_meta_dict():
    allowed_meta_keys = {"source_type", "eds_spec_version", "cq_method", "cq_source"}
    for path in PARSER_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                if any(isinstance(t, ast.Name) and t.id == "meta" for t in node.targets) and isinstance(node.value, ast.Dict):
                    for k_node, v_node in zip(node.value.keys, node.value.values):
                        if isinstance(k_node, ast.Constant) and k_node.value in allowed_meta_keys:
                            continue
                        assert not (isinstance(v_node, ast.Constant) and v_node.value is not None), (
                            f"{path}:{v_node.lineno}: bare constant {v_node.value!r} in meta[{k_node.value!r}]"
                        )


def test_r3_findtext_and_get_defaults_empty_only():
    for path in PARSER_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("findtext", "get") and len(node.args) >= 2:
                    dflt = node.args[1]
                    ok = (
                        (isinstance(dflt, ast.Constant) and dflt.value in (None, ""))
                        or (isinstance(dflt, (ast.List, ast.Dict, ast.Tuple)) and len(dflt.elts if hasattr(dflt, "elts") else dflt.keys) == 0)
                    )
                    assert ok, f"{path}:{node.lineno}: non-empty default in .{node.func.attr}()"


def test_r4_no_vendor_brand_strings_outside_logs_and_paths():
    for path in ALL_EDS_FILES + AUDITED_EXTRA_FILES:
        src = path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(path))
        parent_map = {}
        for parent in ast.walk(tree):
            for child in ast.iter_child_nodes(parent):
                parent_map[child] = parent

        def _ancestors(n):
            res = []
            cur = n
            while cur in parent_map:
                cur = parent_map[cur]
                res.append(cur)
            return res

        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                # Skip docstrings (first Expr(Constant) in module/class/function)
                anc = _ancestors(node)
                if anc and isinstance(anc[0], ast.Expr) and len(anc) >= 2 and isinstance(anc[1], (ast.Module, ast.FunctionDef, ast.ClassDef)):
                    continue
                if _is_in_log_or_raise(anc):
                    continue
                if node.value.startswith(("apldbio/", "file:", "derived:")):
                    continue
                assert not FORBIDDEN_STRING_RE.search(node.value), (
                    f"{path}:{node.lineno}: forbidden brand/version string {node.value!r}"
                )


def test_r5_no_np_linspace_in_parsers():
    for path in PARSER_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr == "linspace":
                    raise AssertionError(f"{path}:{node.lineno}: np.linspace is forbidden in EDS parsers")


DYE_NAMES = {"FAM", "VIC", "HEX", "JOE", "SYBR", "TAMRA", "CY3", "CY5", "ROX"}


def test_r6_no_dye_name_literals_in_parsers():
    for path in PARSER_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                assert node.value.strip().upper() not in DYE_NAMES, (
                    f"{path}:{node.lineno}: forbidden dye name literal {node.value!r} "
                    "(only eds_params.py may define dye names)"
                )


FORBIDDEN_ROLE_LITERALS = {"Unkn", "UNKNOWN", "NTC", "POSITIVE_CONTROL", "STANDARD", "ntc", "pos", "unkn"}


def test_r7_no_task_or_sample_type_literals_outside_control_roles():
    pkg_files = sorted(Path("qpcr_pipeline").glob("*.py"))
    audited = sorted(set(pkg_files) | set(AUDITED_EXTRA_FILES))
    for path in audited:
        if path.name == "control_roles.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                assert node.value not in FORBIDDEN_ROLE_LITERALS, (
                    f"{path}:{node.lineno}: forbidden task/type literal {node.value!r} "
                    "(only control_roles.py may define raw task/type constants)"
                )
