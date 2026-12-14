#!/usr/bin/env python
"""Summarize Inspect logs into results/<run-name>/summary.md, by_item.csv and failures.md.

  python scripts/report.py logs/ --name claude-run-1

Accuracy per category is the mean over items of each item's accuracy across epochs;
the 95% interval comes from a bootstrap over items (items, not attempts, are the unit).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from inspect_ai.log import list_eval_logs, read_eval_log

ROOT = Path(__file__).resolve().parents[1]


def rows_from_logs(log_dir: str) -> pd.DataFrame:
    rows = []
    for info in list_eval_logs(log_dir):
        log = read_eval_log(info)
        if log.status != "success":
            continue
        model, mode = log.eval.model, (log.eval.task_args or {}).get("mode", "chat")
        for s in log.samples or []:
            sc = next(iter(s.scores.values()))
            rows.append({"model": model, "mode": mode, "id": s.id, "epoch": s.epoch,
                         "category": s.metadata["category"], "answer_type": s.metadata["answer_type"],
                         "correct": sc.value == "C", "target": str(s.target), "answer": str(sc.answer)[:200],
                         "explanation": str(sc.explanation)[:300]})
    return pd.DataFrame(rows)


def boot_ci(x: np.ndarray, n=2000, seed=0):
    r = np.random.default_rng(seed)
    m = [r.choice(x, len(x)).mean() for _ in range(n)]
    return np.percentile(m, [2.5, 97.5])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log_dir")
    ap.add_argument("--name", default="run")
    a = ap.parse_args()
    df = rows_from_logs(a.log_dir)
    if df.empty:
        raise SystemExit("no successful logs found")
    out = ROOT / "results" / a.name
    out.mkdir(parents=True, exist_ok=True)
    item = df.groupby(["model", "mode", "category", "id"], as_index=False).agg(acc=("correct", "mean"), epochs=("correct", "size"))
    item.to_csv(out / "by_item.csv", index=False)
    lines = [f"# Results: {a.name}\n", "Accuracy = mean over items of per-item accuracy across epochs; 95% CI by bootstrap over items.\n"]
    for (model, mode), g in item.groupby(["model", "mode"]):
        lines += [f"\n## {model} (mode: {mode}, epochs: {int(g.epochs.max())})\n", "| Category | Items | Accuracy | 95% CI |", "|---|---|---|---|"]
        for cat, c in list(g.groupby("category")) + [("**all**", g)]:
            lo, hi = boot_ci(c.acc.to_numpy())
            lines.append(f"| {cat} | {len(c)} | {c.acc.mean():.2f} | {lo:.2f} to {hi:.2f} |")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    fail = df[~df.correct].sort_values(["category", "id", "epoch"])
    fl = [f"# Failures: {a.name}\n"]
    for _, r in fail.iterrows():
        fl.append(f"### {r.id} ({r.category}, epoch {r.epoch}, {r.model})\n- expected: `{r.target or '(rubric)'}`\n- answer: `{r.answer}`\n- grader: {r.explanation}\n")
    (out / "failures.md").write_text("\n".join(fl))
    print((out / "summary.md").read_text())


if __name__ == "__main__":
    main()
