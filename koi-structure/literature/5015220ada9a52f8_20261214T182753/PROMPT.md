Use the skill `literature-cluster-orchestrator` (.cursor/skills/literature-cluster-orchestrator/SKILL.md).

Run the full multi-agent protocol (partition → worker findings → cross-judgments → orchestrator clusters + Related Work) for this staged literature job.

## Research question
What results do these papers establish regarding the existence of suboptimal local extrema in quantum control?

## Staged inputs (already selected by the user)
- Papers JSON: `C:\Users\admin\Documents\tree\Quantum channels\koi-structure\literature\5015220ada9a52f8_20261214T182753\input.json`
- Output directory: `C:\Users\admin\Documents\tree\Quantum channels\koi-structure\literature\5015220ada9a52f8_20261214T182753/`
- run_id: `5015220ada9a52f8_20261214T182753`
- query_hash: `5015220ada9a52f8` (question fingerprint only — not the directory name)

## Selected papers (5)
1. Quantum channels, complex Stiefel manifolds, and optimization
   2025 · Ivan Russkikh, Boris Volkov, Alexander Pechen
   https://doi.org/10.1007/s11128-025-04782-x
2. Quantum Control Landscapes for Generation of H and T Gates in an Open Qubit with Both Coherent and Environmental Drive
   2023 · Vadim N. Petruhanov, Alexander N. Pechen
   https://doi.org/10.3390/photonics10111200
3. Exploring the transition-probability-control landscape of open quantum systems: Application to a two-level case
   2013 · Fei Yang, Shuang Cong, Ruixing Long, Tak-San Ho, Rebing Wu, Herschel Rabitz
   https://doi.org/10.1103/PhysRevA.88.033420
4. Quantum Control Landscape for a Λ‐atom in the Vicinity of Second‐Order Traps
   2012 · Alexander N. Pechen, David J. Tannor
   https://doi.org/10.1002/ijch.201100165
5. Are there Traps in Quantum Control Landscapes?
   2011 · Alexander N. Pechen, David J. Tannor
   https://doi.org/10.1103/PhysRevLett.106.120402

## Required outputs (write under the output directory)
Follow the skill storage contract exactly:
- `input.json` is already written — read papers + abstracts from it (fetch PDF/HTML text when useful)
- `workers/wXX_findings.json`, `workers/wXX_judgments.json`
- `findings.json`, `similarity.json`
- `related_work.draft.md`, then critic→revise → `related_work.md`, `rw_critique.json`, `report.md`
- In `report.md` / cluster UI: each paper under a cluster must show **TLDR**, **answer to the question**, and **quotes** (from findings)
- `index.json` (machine-readable manifest for the UI; include both `run_id` and `query_hash`)
- Upsert this run into `../index.json` keyed by **`run_id` only** (never replace other history rows that share the same question / query_hash)

Do not invent paper titles. Every selected paper must land in a primary cluster.
Related Work must be continuous survey prose with contrast across groups
(`[1, 2, 3]` vs `[4, 5]`), never one paragraph/heading per cluster.
After the draft Related Work, run the RW Critic (does it answer the research question?)
and revise from the comments (up to 2 rounds) before finalizing `report.md`.
When finished, leave `report.md` ready for the Literature page to poll and render.
