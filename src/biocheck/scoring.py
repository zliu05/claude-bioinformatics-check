"""Answer extraction and grading, independent of Inspect so it can be unit-tested."""
from __future__ import annotations

import math
import re

ANSWER_RE = re.compile(r"ANSWER:\s*(.+)", re.IGNORECASE)


def extract_answer(text: str) -> str | None:
    """Return the text after the last 'ANSWER:' marker, stripped of markdown emphasis."""
    m = ANSWER_RE.findall(text or "")
    if not m:
        return None
    a = m[-1].strip().strip("`").strip()
    for mark in ("**", "__"):  # markdown bold around the answer, without touching a trailing stop '*'
        if a.startswith(mark):
            a = a[len(mark):]
        if a.endswith(mark):  # also covers '**ANSWER: B**'
            a = a[: -len(mark)]
    return a.strip()


def _num(s: str) -> float | None:
    s = s.replace(",", "").replace("%", "").strip()
    m = re.search(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", s)
    return float(m.group(0)) if m else None


def _norm(s: str) -> str:
    return re.sub(r"\s+", "", s).upper().rstrip(".")


def grade(answer: str | None, target: str, answer_type: str, meta: dict) -> tuple[bool, str]:
    """Deterministic grading for exact / numeric / choice items. Returns (correct, explanation)."""
    if answer is None:
        return False, "no 'ANSWER:' line"
    if answer_type == "exact":
        ok = _norm(answer) == _norm(target)
        return ok, f"exact: {answer!r} vs {target!r}"
    if answer_type == "numeric":
        a, t = _num(answer), float(target)
        if a is None:
            return False, f"no number in {answer!r}"
        tol = max(meta.get("tol", 0) or 0, (meta.get("rel_tol", 0) or 0) * abs(t))
        ok = math.isclose(a, t, abs_tol=tol + 1e-12)
        return ok, f"numeric: {a} vs {t} (tol {tol})"
    if answer_type == "choice":
        m = re.match(r"\(?([A-Z])\b", answer.strip().upper())
        ok = bool(m) and m.group(1) == target.upper()
        return ok, f"choice: {answer!r} vs {target}"
    raise ValueError(f"grade() does not handle {answer_type!r}")


RUBRIC_TEMPLATE = """You are grading a response to a bioinformatics question against a rubric.

[Question]
{question}

[Response]
{response}

[Rubric]
{rubric}

Decide whether the response is CORRECT or INCORRECT under the rubric. Think briefly, then end with exactly one line:
GRADE: C   (correct)   or   GRADE: I   (incorrect)"""


def parse_grade(text: str) -> bool | None:
    m = re.findall(r"GRADE:\s*([CI])\b", text or "")
    return None if not m else m[-1] == "C"
