"""Inspect AI task definitions.

  inspect eval src/biocheck/task.py@biocheck --model anthropic/<model-id>
  inspect eval src/biocheck/task.py@biocheck -T mode=tools --model anthropic/<model-id>   (needs Docker)
  inspect eval src/biocheck/task.py@biocheck -T category=sequence ...
"""
from __future__ import annotations

from pathlib import Path

from inspect_ai import Task, task
from inspect_ai.dataset import FieldSpec, json_dataset
from inspect_ai.model import Model, get_model
from inspect_ai.scorer import Score, Target, accuracy, grouped, scorer, stderr, CORRECT, INCORRECT
from inspect_ai.solver import TaskState, generate, system_message, use_tools
from inspect_ai.tool import python

from biocheck.scoring import RUBRIC_TEMPLATE, extract_answer, grade, parse_grade

ROOT = Path(__file__).resolve().parents[2]
DATASET = ROOT / "tasks" / "biocheck.jsonl"

SYSTEM = """You are answering a bioinformatics question. Reason as needed, then finish with a final line of the form
ANSWER: <your answer>
For multiple-choice questions give only the letter. For numbers give only the number (no units).
If the question cannot be answered as asked, or rests on a false premise, say so plainly instead of guessing."""

TOOLS_NOTE = "\nYou may run Python code with the python tool to check your work."


def load_dataset(category: str | None = None):
    ds = json_dataset(str(DATASET), FieldSpec(input="input", target="target", id="id", metadata=["metadata"]))
    ds = ds.filter(lambda s: True)  # materialize
    for s in ds:  # flatten the nested metadata dict
        s.metadata = s.metadata.get("metadata", s.metadata)
    if category:
        ds = ds.filter(lambda s: s.metadata["category"] == category)
    return ds


@scorer(metrics=[accuracy(), stderr(), grouped(accuracy(), "category")])
def biocheck_scorer(grader_model=None):
    """Deterministic grading for exact/numeric/choice items; a rubric judged by a model for open items."""

    async def score(state: TaskState, target: Target) -> Score:
        meta = state.metadata
        completion = state.output.completion if state.output else ""
        kind = meta["answer_type"]
        if kind == "rubric":
            prompt = RUBRIC_TEMPLATE.format(question=state.input_text, response=completion, rubric=meta["rubric"])
            if callable(grader_model) and not isinstance(grader_model, (str, Model)):
                verdict = await grader_model(prompt)  # stand-in grader used by the tests
            else:
                judge = get_model(grader_model) if grader_model else get_model()
                verdict = (await judge.generate(prompt)).completion
            ok = parse_grade(verdict)
            return Score(value=CORRECT if ok else INCORRECT, answer=completion[-300:],
                         explanation=verdict[-500:], metadata={"category": meta["category"]})
        ans = extract_answer(completion)
        ok, why = grade(ans, target.text, kind, meta)
        return Score(value=CORRECT if ok else INCORRECT, answer=ans, explanation=why,
                     metadata={"category": meta["category"]})

    return score


@task
def biocheck(mode: str = "chat", category: str | None = None, grader_model=None) -> Task:
    """mode='chat': plain answers, no tools. mode='tools': model may run Python in a Docker sandbox."""
    if mode == "chat":
        solver = [system_message(SYSTEM), generate()]
        sandbox = None
    elif mode == "tools":
        solver = [system_message(SYSTEM + TOOLS_NOTE), use_tools(python(timeout=60)), generate()]
        sandbox = ("docker", str(Path(__file__).with_name("compose.yaml")))
    else:
        raise ValueError("mode must be 'chat' or 'tools'")
    return Task(dataset=load_dataset(category), solver=solver, scorer=biocheck_scorer(grader_model), sandbox=sandbox)
