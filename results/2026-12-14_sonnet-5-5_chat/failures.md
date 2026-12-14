# Failures: Claude Sonnet 5.5, chat mode, 1 epoch (2026-12-14)

### seq_orf_2 (sequence)
- expected: `7`
- answer: `5`
- grader: numeric: 5.0 vs 7.0 (tol 0)

**What went wrong (from the transcript).** The model listed ATG starts at positions 10, 31, 72 and 128, but missed the ATG at position 89. That start sits inside `...GACTAATGACG...`, overlapping the TAA stop that ends the ORF from position 72. Read from 89 (frame 2), `ATG ACG CTC TAT AAC CAG CTC TGA` gives MTLYNQL, 7 amino acids, the longest complete ORF. The key was re-derived with Biopython in `tests/test_answer_keys.py`.
