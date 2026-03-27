# Phase 12 — R-group Decomposition + SAR Table
## Phase Log

**Status:** ✅ Complete
**Started:** 2026-03-25
**Completed:** 2026-03-25

---

## Log

### 2026-03-25 — Implementation plan written
- Awaiting architect review + action plan before build

### 2026-03-25 — Build complete
- All 5 architect decisions confirmed (use all recommendations)
- RGroupDecompose([core_mol], mols, asSmiles=True) — correct call signature confirmed
- 3/4 matched: divarasib, sotorasib, olomorasib; adagrasib unmatched (pyrrolidine linker)
- Key finding: piperazine SMARTS N1CCNCC1 matches olomorasib's morpholine-type ring — not nitrogen-specific
- PIL img.save(path, dpi=(150,150)) used for grid image — no matplotlib needed
- --core auto and invalid SMARTS edge cases validated
- implementation.md finalized to v1.1
- Pushed to https://github.com/Kubanjaze/rgroup-decomp

### 2026-03-27 — Documentation update
- Added Key Concepts section to implementation.md
