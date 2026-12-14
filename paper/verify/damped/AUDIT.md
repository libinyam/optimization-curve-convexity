# Independent audit of damped-Newton HyProver results

Date: 2026-12-14 (Asia/Shanghai). Auditor: math steward (executor).
Source project: /workspace/Hyra-results/AI4Science/hyprover/runtime/projects/damped-newton-curve
V044 completion: accepted=true, outcome=passed, formal_certificate=false.
Note: main/status.json still records completion_outcome incomplete from V041; V044 is the later record.

## Verdicts

- Q1 / F010+F016: CORRECT. Sequence not always nonincreasing in every d>=1.
  F016 wording affirmative = existence of delta0<delta1; F010 negative = answer to always nonincreasing?. Same math.
  Interval certificate recomputed: margin >= 0.089757...
- Q3 / F010 via F004+F001: CORRECT. Arbitrary finite blocks in every fixed d>=2 via f2 near 1 and quadratic lift.
  F004 uses existential Taylor constants (rigorous existence); F007 gives explicit eps. Numeric check OK.
- Q2 literal / F018: CORRECT. Feasibility obstruction; lambda(a)->0 but successor leaves strip.
  Not a defined later-decrease counterexample. Identities verified symbolically.
- Q2 existing traj / F020: CORRECT. Threshold 1/3 via F002 scalar lemma; lambda=0 handled.
- Proper-domain / F021: CORRECT. Boundary blow-up => unit Dikin in D => global feasibility => F020.
- Revoked F013 / invalidated F019: NOT USED as premises.

## Caveats

- No Lean/formal certificate.
- F020 does not by itself assert trajectory existence; closed-domain corollary does.
- Do not claim unconditional positive answer to literal Q2 without closedness.
- Optimal damped threshold may be larger than 1/3 (open).
- B_* sharpness for exact-LS f_B was out of scope.
