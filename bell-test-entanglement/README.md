# How much entanglement can a loophole-free Bell test certify?

MATLAB analysis of the published numbers of the Delft loophole-free Bell test
(B. Hensen et al., *Nature* **526**, 682 (2015)). The question we ask is:

> What can the published data tell us about how much entanglement the state
> has, and under which assumptions?

The script rebuilds the key figures of the paper from the raw counts, tests
every tool against known values, and then asks whether the entanglement
bounds hold for *any* two-qubit state (M5) and how the answer changes as we
add assumptions (M6).

## Use of AI (please read)

All the ideas, the question, the structure of the project (modules M0 to M6)
and the analysis were conceived and written by the team. The aim of the
modules was to make sure that we understand every concept and the context
of the experiment. The only new results beyond those already in the paper
come from **M6** (the assumption ladder); M5 is our own numerical test of the
bounds used there.

Claude (Anthropic) was used only as a writing and coding assistant, for:

- reordering the code and the ideas in it;
- improving vocabulary and grammar in the comments and explanations;
- spotting and correcting mistaken concepts in our explanations;
- brainstorming implementation details: which MATLAB functions to use for a
  given task, how to make the plots clearer, and how to write the `fprintf`
  messages so the output is easy to read (for example, the suggestion of the
  Ginibre recipe for random states).

Claude did not propose the aim of the project, did not decide the modules,
and did not produce the results or the conclusions. We checked every
suggestion and we take responsibility for the final code.

## Requirements

- MATLAB R2019b or newer (the script uses `tiledlayout`, `xline` and `yline`).
- No extra toolboxes: only base MATLAB functions (`fzero`, `betainc`, `erfc`,
  `table`, ...).

## How to run

1. Download or clone this repository.
2. Open `delft_bell_entanglement.m` in MATLAB.
3. Press **Run**, or type `delft_bell_entanglement` in the Command Window.

The script is fully reproducible (`rng(1)`). It takes some time to finish
because M5 analyses 24000 random states. Every self-test prints `[ ok ]`;
if something is wrong the script stops with an error, so a clean run means
all the tools reproduce the known values. At the end it prints the
conclusions of M6 and opens the figures.

> Note: the script ends with local functions, so the file name must not match
> any function name defined inside it.

## Structure

| Module | What it does |
|---|---|
| 1 | Entanglement measures: entanglement of formation (E_F) and relative entropy of entanglement (E_R) |
| 2 | Self-tests of all the tools against values from the literature |
| M0 | Delft model state, its correlation matrix and its CHSH value |
| M1 | Fig. 4a: S, its uncertainty and the p-values (Gaussian and binomial) from the raw counts |
| M2 | Fig. 3c: raw correlations and the fidelity bound |
| M3 | Is the model state Bell-diagonal? How entangled is it? Does it explain the Bell data? |
| M4 | Werner states (Fig. 1): entanglement versus CHSH violation |
| M5 | 24000 random two-qubit states (Ginibre): do the bounds hold for any state? (Figure 2) |
| M6 | Assumption ladder: what the data say under increasingly strong assumptions |

## Main results

- Bell violation from the Fig. 4a counts: S = 2.4225 ± 0.2038, with
  p = 0.0191 (Gaussian) and p = 0.0391 (binomial, memory allowed).
- Fidelity from the raw Fig. 3c counts: F = 0.826 ± 0.046 (the paper gives
  0.83 ± 0.05).
- Delft model state: C = 0.84, E_F = 0.776 ebits, E_R = 0.598 ebits.
- M6: the three levels of assumptions (two-qubit state only; raw-data
  fidelity plus twirling; full Delft model) give entanglement guarantees of
  increasing size and decreasing trustworthiness. Only the first level uses
  the Bell data alone. The difference to the model value is the price of the
  assumptions.

## Data

All numbers come from the published paper and its Supplementary Information
(Hensen et al., 2015). Nothing else is needed to run the code.

## References

- B. Hensen et al., *Nature* **526**, 682 (2015).
- W. K. Wootters, *Phys. Rev. Lett.* **80**, 2245 (1998).
- V. Vedral, M. B. Plenio, M. A. Rippin, P. L. Knight, *Phys. Rev. Lett.*
  **78**, 2275 (1997).
- R. Horodecki, P. Horodecki, M. Horodecki, *Phys. Lett. A* **200**, 340 (1995).
- F. Verstraete, M. M. Wolf, *Phys. Rev. Lett.* **89**, 170401 (2002).

## Authors

Pedro Santamaria, Pau Mas, Quim Cantos & Alan Muros
