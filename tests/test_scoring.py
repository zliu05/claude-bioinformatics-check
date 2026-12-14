from biocheck.scoring import extract_answer, grade, parse_grade


def test_extract():
    assert extract_answer("blah\nANSWER: 42") == "42"
    assert extract_answer("ANSWER: 1\nwait\n**ANSWER: B**") == "B"
    assert extract_answer("no marker") is None


def test_grade_types():
    assert grade("acgt", "ACGT", "exact", {})[0]
    assert grade("101 - 102", "101-102", "exact", {})[0]
    assert not grade("ACGA", "ACGT", "exact", {})[0]
    assert grade("51.3%", "51.3", "numeric", {"tol": 0.1})[0]
    assert grade("1,000", "1000", "numeric", {"tol": 0})[0]
    assert not grade("52", "51.3", "numeric", {"tol": 0.1})[0]
    assert grade("0.0101", "0.01", "numeric", {"rel_tol": 0.01})[0]
    assert grade("B) pseudobulk", "B", "choice", {})[0]
    assert not grade("A", "B", "choice", {})[0]
    assert not grade(None, "B", "choice", {})[0]


def test_parse_grade():
    assert parse_grade("reasoning\nGRADE: C") is True
    assert parse_grade("GRADE: I") is False
    assert parse_grade("unsure") is None
