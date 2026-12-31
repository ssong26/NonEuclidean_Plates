# Work log

30 December 2026, times in UTC. Entries refer to the versions of that time. Unless stated otherwise the work was done by Claude Opus 5.6; "separate session" means a Claude session that had not done the work under review. The author chose the direction after each partial result and decided on the stress tests.

## Before 15:47: Metrics of low regularity
- Done by: Codex (OpenAI). Results on metrics of low regularity. None of it is used in the paper.

## 15:47 to 16:33: Upper bounds
- Folded coil for every smooth metric, h^(3/2−ε). Coils in geodesic coordinates, h^(2−ε), and h² log(1/h) for rotational metrics. A smooth metric with h² ≪ m_h ≤ C h² log(1/h).
- Reviewed in separate sessions, which also wrote their own energy programs (`checks/coil_energy.py`, `checks/zigzag_energy.py`). A review found that discs without immersion were already known (Gromov and Rokhlin).

## 16:54 to 17:50: First explicit lower bounds
- Powers of log log(1/h), later log log(1/h) up to a smaller factor. The first version had five gaps at the end of the proof, found in a separate session and repaired. These bounds are superseded.

## 18:05 to 18:35: A power of log(1/h)
- Without success: a numerical experiment on the cost of a change of type (`experiments/type_change.py`) did not converge.
- The question was reduced to a two-dimensional statement; a separate session found the main identity for it. This gave the lower bound h² (log(1/h))^p. Two further review rounds found a gap in the choice of a block and a smaller one near r = 1; both repaired.

## 18:42 to 18:52: The exact order
- Without success: the exact order was not found. Result on fixed immersions with countably many singular points instead.

## 19:04 to 19:15: Paper, first and second draft
- Read in full in a separate session. No error affecting a theorem; five small additions; the description of related work was corrected.

## 22:12 to 23:19: Test by GPT-6.3 Astra Light through Codex, third and fourth draft
- Anonymised second draft. No counterexample to a theorem; gaps in several proofs, repaired in the third draft. A separate session rechecked the repairs; its small additions are in the fourth draft.

## 23:38 to 23:39: Test by Gemini Neon, fifth draft
- Anonymised fourth draft. No error affecting a theorem; more detail was added at a few places. These changes were checked only by the session that made them.

## 23:40 to 23:55: Release version
- Programs of Section 11 run again; the numbers agree with the paper. Literature search repeated: no paper with the same results found; two references added. Statement on AI use updated. The theorems and proofs are those of the fifth draft.

## 31 December 2026, from 05:08: Corrections for version 1.0.1
- Claude reviewed an anonymised copy of the second draft once more in separate sessions. No error affecting a theorem was found.
- Errors in version 1.0.0 (Section 11, not part of the proofs): the program for condition (F) integrated in another order than Section 2; the numbers for condition (P) were residuals multiplied by a weight; the program for the folded coil started from z = 0 instead of the starting point of Lemma 3.1, so its step numbers did not match the text. `checks/coil_check.py` and `checks/zigzag_check.py` were corrected and all three tables replaced. The new numbers are smaller for (F) and for the folded coil, and up to twice as large for (P).
- The statement h² ≪ m_h for other discs without immersion (Section 1.2) now refers to the compactness theorem of Lewicka and Pakzad along sequences. Missing explanations were added in several proofs, among them Lemma 3.3 and Sections 5, 7 and 8. The theorems are unchanged.
- The changes were checked in a separate Claude session, which recomputed the three tables with its own programs. No error found; three wordings were made more precise.
