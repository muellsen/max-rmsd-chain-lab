# MAX-RMSD Chain Lab

**Which two shapes are most dissimilar?**

[Play the game](https://muellsen.github.io/max-rmsd-chain-lab/)

Explore two chains with 2–16 beads and unit bond lengths. Drag any bead, inspect their optimal proper-rotation alignment, and try to maximize RMSD. Start from random chains or idealized helix, beta-strand, and circular-arc presets. The live chart records your moves; return to the best pair from the current trial.

## Local optimization

Minimize or maximize RMSD using L-BFGS with analytic gradients and a strong-Wolfe line search. Optimize both chains, A only, or B only. Unit bond coordinates preserve bond lengths; the unselected chain stays unchanged. Searches report stationary points, line-search stalls, or the iteration limit. This is a local method, without a global-optimum guarantee; nonunique optimal alignments can make the objective nonsmooth.

The numeric research reference is shown for random-start trials and hidden after selecting a preset. It never reveals a reference structure.

## Run locally

Run `python3 -m http.server 8765` in this directory and open http://localhost:8765 . No dependencies or build step are needed.

Run `node test.mjs` for numerical checks. `node test.mjs --report` reproduces the seeded optimizer report in `optimizer-validation.json`.

## Hosting

GitHub Pages serves the root of the main branch. No GitHub Actions workflow files are included. This repository contains the standalone game, tests, and numerical validation report.

Reveal reference shapes optionally displays the V44 reference pair and its directly measured RMSD without changing the current trial. Rounded even-chain coordinates are corrected to restore zero moment; tests check unit bonds and agreement with all targets for 2–16 beads to 1e-9. Imported certificate results are not newly rerun certificates.
