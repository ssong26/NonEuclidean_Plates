# Energy scaling of smooth non-Euclidean plates: upper bounds, and a metric without a power law

[![Verify](https://github.com/ssong26/NonEuclidean_Plates/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/NonEuclidean_Plates/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/nonEuclidean_plates.pdf`](paper/nonEuclidean_plates.pdf), source [`paper/nonEuclidean_plates.tex`](paper/nonEuclidean_plates.tex).

## Result

A thin plate of thickness h with a prescribed smooth metric g on its mid-plane stores elastic energy even without loads. Let m_h be the infimum of this energy per unit thickness. Lewicka and Pakzad proved that m_h ≤ C h² exactly when g has a W^{2,2} isometric immersion into R³. The paper studies metrics without such an immersion.

- For every smooth metric, m_h ≤ C_ε h^(3/2−ε).
- If the plate lies in one geodesic coordinate patch, m_h ≤ C_ε h^(2−ε). If the metric is rotationally symmetric on a disc, m_h ≤ C h² log(1/h).
- For the explicit smooth, positively curved metric g = dr² + F(r)² dθ², F(r) = r(1−r²)(7−3r²)/7, on discs of radius slightly less than 1,

      c h² (log(1/h))^p ≤ m_h ≤ C h² log(1/h)

  with some p > 0. So m_h is not comparable to any power of h.
- For this metric, a fixed isometric immersion that is singular on a closed countable set has bending energy at least c₀ in every small dyadic annulus around some singular point.

**What is not solved.** The exponent p is very small and is not computed. The exact order of m_h for the explicit metric is open. For general domains it is not known whether 3/2 can be improved. No criterion for the existence of W^{2,2} isometric immersions is given. The deformations in the upper bounds intersect themselves.

Smooth discs without such immersions were known before (Gromov and Rokhlin, 1970); see Section 1.2 of the paper for this and other earlier work.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/` | floating-point programs for Section 11: `coil_check.py`, `zigzag_check.py` (metric errors), `coil_energy.py`, `zigzag_energy.py` (three-dimensional energies), `compare_tables.py` (compares the outputs with the numbers in the paper) |
| `experiments/` | `type_change.py`: the experiment mentioned at the end of Section 11. It did not converge under grid refinement, and no conclusion is drawn from it |
| `outputs/` | outputs of the programs in `checks/` |
| `log.md` | work log |

The programs are not part of the proofs. There is no formal (computer-checked) proof.

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh              # one to two minutes

`experiments/type_change.py` needs `requirements-experiments.txt` and runs much longer.

## AI use and review status

The author set the overall route of the work, chose the problem, and decided after each partial result whether and in which direction to go on. The author also asked for the stress tests by other AI systems, including tests with deliberately altered statements, and chose their tools, form and number of rounds. The mathematics, the programs, the literature search and the text were produced by Claude Opus 5.6 (Anthropic). Drafts were reviewed by Claude in separate sessions, by GPT-6.3 Astra Light (OpenAI, used through Codex) and by Gemini Neon (Google); the gaps they found were repaired by Claude. After version 1.0.0 a further review by Claude led to corrected tables in Section 11 and some added explanations (version 1.0.1); the theorems are unchanged. The full statement is in the paper. The author has not yet read the paper and has not checked the proofs. No human expert has reviewed the proofs, and the paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, `experiments/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
