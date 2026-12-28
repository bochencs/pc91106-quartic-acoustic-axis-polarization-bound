# AI Trajectory and Verification Summary (`PC-91106`)

- **Contributor**: Bo Chen (University of Hong Kong, `bochencs`)
- **AI models and settings**: GPT-6 series
- **Scope**: Complete unconditional resolution of `PC-91106` (sharp axial circular-polarization upper bound $A_*$ for all simultaneous perturbations, equality characterization, quadratic deficit, sharp $\frac{5\pi}{12}k$ finite-wave-number correction, and independent integer/interval certificates).

## Derivation and Audit Workflow

1. **Prior-work audit**: Checked `PC-91106` (`#9733`) and accepted Grade B submission `#10314` (restricted detuning classes).
2. **Analytic reduction & scalar envelope (`MAIN.md`, `REDUCTION.md`, `BUDGET.md`, `ENVELOPE.md`)**: Reduced the 2D rescaled polarization integral to a univariate integral controlled by a 17,719-knot certified envelope table (`scripts/certify.py`, `scripts/envelope.txt`).
3. **Local, far, and outer certificates (`LOCAL.md`, `FAR.md`, `OUTER.md`, `INTEGER.md`, `AXIAL.md`)**: Proved local quadratic deficit over 891 cells (`scripts/verify.py`), exact rational far-region bounds (`scripts/far.py`), pure 128-bit integer outer exclusions (`scripts/annulus.cpp`: 243,740 boxes; `scripts/tight.cpp`: 13,083 boxes), and the sharp axial finite-$k$ expansion.
4. **Independent reviews & verification**: Audited in `audit/REVIEW_GLOBAL.md` and `audit/REVIEW_BOUNDS.md`; independently cross-checked 88,160,099 pairs in `scripts/independent.py` and re-ran `bounds.py`, `far.py`, `annulus.cpp`, and `tight.cpp`.
5. **Trace (`trace/session_trace.jsonl`)**: Contains 9 chronological target-only events scrubbed for public release.
