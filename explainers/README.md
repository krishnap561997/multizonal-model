# explainers/

Dated write-ups of what was done in a working session: the changes, what worked, what didn't, and what is still open.

## File naming

Each session produces two files:

| file | content |
|---|---|
| `YYYY-MM-DD-<topic>.md` | **Summary**, 1–2 pages: what was done, the result and what's next, one short section per piece of work |
| `YYYY-MM-DD-<topic>-technical.md` | **Full technical record**: every change with file paths, the evidence (counts, log output), and the reasoning behind each decision |

`<topic>` is a short kebab-case title, e.g. `particle-seeding-periodic-bcs`.

## Preferences for explainer docs (Krishna)

- **Reader:** Krishna (PI) and the author. Assume full expertise: no definitions of standard terms (LES, Langevin, findpts, RK3), no step-by-step instructions for routine tasks.
- **Include:**
  - Short **code snippets** of the key changes (fixed-form Fortran as it appears in the source).
  - A closing section of **open decisions and next steps**.
- **Leave out:** Slurm job IDs and git commit hashes. The numbers that serve as evidence (particle counts, CFL, crossing totals) stay in.
- **Style:** plain, direct prose; say what didn't work as clearly as what did.
