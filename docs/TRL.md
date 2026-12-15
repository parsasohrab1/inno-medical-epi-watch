# Maturity notes — inno-medical-epi-watch

**Current claim: maturity level 5** (validated prototype on real public FluView ILINet data).

| Level | Evidence |
|---|---|
| 2 | Need and success criteria documented in README |
| 3 | Lab prototype + unit tests on synthetic series |
| Lab acceptance | Synthetic multi-seed criteria via `validate` (not field evidence) |
| **5** | Real FluView download with checksums; one-command `maturity5`; temporal + external-geography evaluation; baselines; bootstrap CIs; figures; `docs/results.json` |

See [MATURITY5.md](MATURITY5.md) and [results.json](results.json).

## Explicit non-claims

- Not clinical deployment, not closed-loop control, not MoH production use.
- Not hospital-acquired infection cluster detection / antibiograms (HAI Sentinel mutex).
