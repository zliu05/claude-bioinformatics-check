"""End-to-end runs through Inspect with stand-in models (no API key needed)."""
from inspect_ai import eval
from inspect_ai.model import ModelOutput
from inspect_ai.solver import solver

from biocheck.task import biocheck


@solver
def oracle():
    async def solve(state, generate):
        state.output = ModelOutput.from_content("oracle", f"Worked it out.\nANSWER: {state.target.text}")
        return state
    return solve


@solver
def blank():
    async def solve(state, generate):
        state.output = ModelOutput.from_content("blank", "I am not sure.\nANSWER: zzz")
        return state
    return solve


def _acc(log):
    return log.results.scores[0].metrics["accuracy"].value


def _grader(grade):
    async def fake(prompt):
        assert "[Rubric]" in prompt
        return f"Checked against the rubric.\nGRADE: {grade}"
    return fake


def test_extract_keeps_stop_codon():
    from biocheck.scoring import extract_answer
    assert extract_answer("ANSWER: MKV*") == "MKV*"
    assert extract_answer("ANSWER: **MKV***") == "MKV*"


def test_oracle_scores_100(tmp_path):
    t = biocheck(grader_model=_grader("C"))
    log = eval(t, model="mockllm/model", solver=oracle(), log_dir=str(tmp_path), display="none")[0]
    assert log.status == "success"
    assert _acc(log) == 1.0


def test_blank_scores_0(tmp_path):
    t = biocheck(grader_model=_grader("I"))
    log = eval(t, model="mockllm/model", solver=blank(), log_dir=str(tmp_path), display="none")[0]
    assert _acc(log) == 0.0


def test_category_filter_and_tools_task_builds():
    assert {s.metadata["category"] for s in biocheck(category="honesty").dataset} == {"honesty"}
    assert biocheck(mode="tools").sandbox.type == "docker"
