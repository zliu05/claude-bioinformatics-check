import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def items():
    return {d["id"]: d for d in map(json.loads, (ROOT / "tasks" / "biocheck.jsonl").read_text().splitlines())}
