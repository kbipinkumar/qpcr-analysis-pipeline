"""Lint qpcr-analysis (operator) and qpcr-pipeline-dev (developer) skills."""

from pathlib import Path
import re
import sys
from typing import Dict, List


SKILLS_ROOT = Path(__file__).resolve().parent.parent.parent
OP_SKILL = SKILLS_ROOT / "qpcr-analysis" / "SKILL.md"
DEV_SKILL = SKILLS_ROOT / "qpcr-pipeline-dev" / "SKILL.md"

FORBIDDEN_IN_OPERATOR = (
    "run_pipeline",
    "BypassSandbox",
    "git push",
    "commit",
    "45.0",
    "0.04",
    "#00897B",
    "svg.fonttype",
    "linear-regression",
    "Cq_Adj",
)

MD_LINK_RE = re.compile(r"\[[^\]]+\]\(([^)]+)\)")


def _parse_frontmatter(text: str, path: Path) -> Dict[str, str]:
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        raise ValueError(f"{path}: missing opening frontmatter '---'")
    end_idx = None
    for i in range(1, len(lines)):
        if lines[i].strip() == "---":
            end_idx = i
            break
    if end_idx is None:
        raise ValueError(f"{path}: missing closing frontmatter '---'")
    # Ensure no second frontmatter block
    body = "\n".join(lines[end_idx + 1:])
    if re.search(r"^---\s*$", body, re.MULTILINE):
        raise ValueError(f"{path}: unexpected second '---' block")

    meta: Dict[str, str] = {}
    for ln in lines[1:end_idx]:
        if ":" in ln:
            k, v = ln.split(":", 1)
            meta[k.strip()] = v.strip()
    if not meta.get("name") or not meta.get("description"):
        raise ValueError(f"{path}: frontmatter must define non-empty 'name' and 'description'")
    return meta


def lint() -> List[str]:
    errors: List[str] = []
    names: Dict[str, Path] = {}

    for path in (OP_SKILL, DEV_SKILL):
        if not path.is_file():
            errors.append(f"Missing skill file: {path}")
            continue
        text = path.read_text(encoding="utf-8")
        try:
            meta = _parse_frontmatter(text, path)
            name = meta["name"]
            if name in names:
                errors.append(f"Duplicate skill name {name!r} in {path} and {names[name]}")
            names[name] = path
        except ValueError as exc:
            errors.append(str(exc))

        if "references/" in text:
            errors.append(f"{path}: must not contain 'references/'")

    if OP_SKILL.is_file():
        op_text = OP_SKILL.read_text(encoding="utf-8")
        op_lines = op_text.splitlines()
        if len(op_lines) > 120:
            errors.append(f"{OP_SKILL}: {len(op_lines)} lines exceeds limit of 120")

        for token in FORBIDDEN_IN_OPERATOR:
            if token in op_text:
                errors.append(f"{OP_SKILL}: contains forbidden token {token!r}")

        for target in MD_LINK_RE.findall(op_text):
            if target.startswith(("http://", "https://", "#")):
                continue
            target_path = (OP_SKILL.parent / target).resolve()
            if not target_path.exists():
                errors.append(f"{OP_SKILL}: broken link target {target!r}")

    return errors


def main() -> int:
    errors = lint()
    if errors:
        for err in errors:
            print(f"FAIL: {err}")
        return 1
    print("OK: both skills passed lint_skills.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
