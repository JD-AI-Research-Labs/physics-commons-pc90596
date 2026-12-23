# Research and audit log

23 December 2026, Vienna time (UTC+1). The work was shared among Codex agents.

- 14:12–14:14. Compared the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4225) with [#4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977), [#5105](https://github.com/OpenRSI-Foundation/physics-commons/issues/5105) and [#5428](https://github.com/OpenRSI-Foundation/physics-commons/issues/5428). A common all-time estimate for fixed potentials beyond the weak-potential regime would address both a long-time sign and a finite-time uniformity problem. Considered velocity parity and a cumulant expansion at equilibrium. The fourth-order sign was unclear without more control of inertia.
- 14:14–14:16. Isolated the two lowest Hermite modes of the stationary equation. The remaining operator has a bounded inverse after conjugating by the square root of the velocity number operator. Initially considered reducing a tilted eigenvalue equation to the overdamped problem for long times. That would leave finite times untreated.
- 14:16–14:18. Developed a time-dependent density variation instead. Matching the free profile makes the square of an endpoint value available at short times. A spatial marginal variation allows a separate gain at long times. The difficulty at very small force is that an error uniform in force could exceed the entire long-time gain. Chose a normalized odd direction plus a second Hermite correction and derived the two exact equilibrium cancellations in Section 4.
- 14:18–14:21. Wrote the proof and stationary analysis. Checked the velocity tails by a lower barrier for the density and a weighted energy estimate for the high modes. A fixed Gaussian norm alone would not justify expanding the reciprocal in the response costs.
- 14:21–14:22. Internal review of the analytic argument, also by a second Codex agent. Recomputed the signs, both force derivatives needed for Taylor's formula, the Hermite normalization and the endpoint and spatial gains. Specified the force interval in scaled units and made the exponent in the reciprocal estimate explicit. Implemented the checks below.
- Final pass. Rechecked the precise statement and prior contributions, stationary reduction, tail comparison, differentiations at equilibrium, response identity, strictness in both time ranges and long-time normalization on the revised files. Reproduced [the output](check_output.txt). No further finding.

## Supplementary checks

The [script](verify.py) represents polynomials in the unnormalized Hermite basis. The direction check uses degree-nine trial densities with prescribed zeroth and first coefficients. They need not be stationary. With the defect retained, the relation tested is
$$
 -Gg=\epsilon a^*P-(Gr+\Pi Gr)/(2j).
$$
The second relation $\epsilon a^*Q=g$ holds directly. Both were checked on 42 rational inputs. For the three cost expansions the script uses Gaussian orthogonality at 343 triples of local parameters. For (4) the integrals of the exponential monomials reduce the identity to a polynomial in $S$ and $e^{-S}$ of degree at most two in each argument. The script compares both sides on a three-by-three grid in those two formal variables.
