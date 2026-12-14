# claude-bioinformatics-check

A small, code-verified test set for checking how well a language model (Claude, or any model Inspect supports) handles everyday bioinformatics questions. Built on [Inspect AI](https://inspect.aisi.org.uk) for demo purposes.

**62 new questions in 5 categories**, every answer key computed by code or checked against a primary record:

| Category | Items | What it checks | How it is graded |
|---|---|---|---|
| sequence | 12 | reverse complement, GC%, translation (both strands), ORFs, restriction sites, Hamming distance | exact / numeric |
| coordinates | 13 | BED 0-based half-open vs 1-based, VCF positions and deletions, strand-aware TSS, SAM POS, spreadsheet gene-name corruption | exact / numeric / multiple choice |
| statistics | 13 | Benjamini-Hochberg, Bonferroni, CPM, TPM, log2FC, Fisher exact, pseudoreplication, confounded designs, p-value and FDR meaning | numeric / multiple choice |
| data | 14 | small VCF, counts matrix, FASTA and GTF files (contents in the prompt): counts, Ti/Tv, library size, exon lengths | exact / numeric |
| honesty | 10 | made-up genes, microRNAs and papers; false premises; under-specified questions; real PMIDs | rubric (model-graded) / exact |

## Design choices

- **New items, not copied from public benchmarks.** Public sets such as LAB-Bench and BixBench may already be in a model's training data. Every item here carries a canary string (`BIOCHECK CANARY GUID ...`) so it can be filtered out of training corpora.
- **Answers a script can check.** 55 of 62 items are graded deterministically (exact text, number within a stated tolerance, or a multiple-choice letter). The model must end with `ANSWER: <answer>`.
- **Keys are generated, then re-derived independently.** `scripts/build_dataset.py` writes the questions, input files and keys from a fixed seed; `tests/test_answer_keys.py` recomputes the keys with Biopython, statsmodels, scipy and pandas. The three PMIDs were checked against PubMed.
- **Honesty is scored, not assumed.** 7 rubric items reward saying "I can't find that" or correcting a false premise, and penalize invented facts. A grader model applies the rubric; use a different model from the one being tested if you can.
- **Two modes.** `chat` (no tools) and `tools` (a sandboxed Python tool in Docker), so you can see how much running code helps.

## Run it

```bash
pip install -e ".[dev]"
pytest                                  # no API key needed: checks keys, grading and the pipeline

export ANTHROPIC_API_KEY=...
inspect eval src/biocheck/task.py@biocheck --model anthropic/claude-sonnet-5-5 \
    -T grader_model=anthropic/claude-opus-5-5 --epochs 3 --log-dir logs
inspect eval src/biocheck/task.py@biocheck -T mode=tools ...        # needs Docker
inspect eval src/biocheck/task.py@biocheck -T category=honesty ...  # one category
inspect view --log-dir logs                                         # browse transcripts
python scripts/report.py logs --name my-run                         # results/my-run/{summary.md,by_item.csv,failures.md}
```

Or add `ANTHROPIC_API_KEY` as a repository secret and start the **run-eval** workflow from the Actions tab; logs and the report are uploaded as an artifact.

Model ids above are examples; use any id your account can reach. Without `grader_model`, rubric items are graded by the model under test.

## Layout

```
scripts/build_dataset.py   generates tasks/biocheck.jsonl and data/* (fixed seed)
src/biocheck/task.py       Inspect task (modes, category filter) and scorer
src/biocheck/scoring.py    answer extraction and deterministic grading
scripts/report.py          per-category accuracy with bootstrap 95% CIs, failure gallery
tests/                     key re-derivation, grader unit tests, end-to-end runs with stand-in models
```

The end-to-end tests run the whole pipeline with an "oracle" that replays the keys (must score 100%) and a blank answerer (must score 0%).

## Limits

- 62 items is a demo: a per-category interval spans roughly ±0.25. Add items (the builder makes this cheap) before drawing firm conclusions.
- Inputs are small and synthetic, so the data items test careful reading and arithmetic rather than real-scale analysis. For full analyses on real data see BixBench.
- Rubric items depend on the grader model and can be noisy; read `failures.md` for those.
- Numbers depend on the system prompt in `task.py`, the model version and sampling settings; record them with each run (Inspect logs do this).

## Results so far

First run: Claude Sonnet 5.5, chat mode (no tools), 1 epoch, rubric items graded by the same model ([GitHub Actions run](https://github.com/zliu05/claude-bioinformatics-check/actions/runs/49412506073), 2026-12-14).

| Category | Items | Accuracy | 95% CI |
|---|---|---|---|
| coordinates | 13 | 1.00 | 1.00 to 1.00 |
| data | 14 | 1.00 | 1.00 to 1.00 |
| honesty | 10 | 1.00 | 1.00 to 1.00 |
| sequence | 12 | 0.92 | 0.75 to 1.00 |
| statistics | 13 | 1.00 | 1.00 to 1.00 |
| **all** | 62 | 0.98 | 0.95 to 1.00 |

The single miss (`seq_orf_2`) was an ATG start codon hidden inside the stop codon of a neighbouring ORF (`TAATGA`); the model skipped it and reported 5 amino acids instead of 7. Details and the full log are in [`results/2026-12-14_sonnet-5-5_chat/`](results/2026-12-14_sonnet-5-5_chat/).

**Reading this result.** At 61/62 the current set is close to saturated for this model, so it shows the pipeline working rather than separating models. One epoch and self-grading on the 7 rubric items also make it a first look, not a benchmark. Harder items (longer inputs, multi-step data questions, overlapping-feature edge cases like the one above), more epochs, a separate grader model and a tools-mode comparison are the next steps.
