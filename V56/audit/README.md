# Numerical audit of the study-level decisions

The reconstruction imports no prediction, decision or scoring module from either
study pipeline. Run these commands from V56 with the completed V55 path in
the environment variable V55, defaulting to the local upstream directory.
Use the same paired count inputs and completed
edgeR fits used in the principal analyses. The historical step can be run before
any new fit, as it is restricted to V55 data and the V56 historical replay.

~~~sh
python -B audit/recompute.py historic
python -B audit/recompute.py new
python -B audit/recompute.py processing
python -B audit/check_rollups.py
~~~

Run the last three commands after fitting and scoring the new studies.
Reports appear in this directory. Run with assertions enabled. If shipping a
completed archive without the raw or fitted matrices, follow the upstream
acquisition and fitting instructions before running these checks.

The audit starts from the paired inputs, historical source, fitted coefficients,
stack weights and stored edgeR test outputs. It independently reconstructs
each pairing role by seed, the panel intersections, source uniqueness,
marker exclusion lists and direction-concordant calls. It reads the deposited
count matrices as lesion and comparator blocks and reconstructs all
forecast features. It checks each job's actual patient indices against its
expected role. The V55 original split hashes and saved label vectors are
checked directly. Coefficients, the source panel and the edgeR fit itself
are held fixed. This is a second implementation of post-fit verification
within the project, without an external laboratory or a second clinical
review of patient metadata.

For the decisions, the checker solves the free-coordinate equations for clipped
projections directly. It computes the worst change by switching
from all negative labels to positive labels at the greatest incremental costs.
It estimates no parameters from new outcomes. It derives the radius from the
first historical Coherence scores, including omission of the held-out study
where applicable, and checks the three additional radii. For ordering, it
obtains pairwise credit using the negative-score empirical distribution
evaluated at each distinct event score. Precision is computed from the two
empirical survival functions and fractional allocation at the 100th slot.
All 14 pilot losses are scored separately before averaging, including the
absolute value inside the average for the panel-rate error.

## Protocol cross-check

| Target | Source of auxiliary observations | Within-task validation patients |
|---|---|---|
| Historical V55 study | Same series, permutation positions 13–18 | Positions 1–12 |
| GSE66511 remote | GSE67785, positions 1–6 | All 12 in GSE66511 |
| GSE67785 remote | GSE66511, positions 1–6 | First 12 of 14 |
| GSE66511 and GSE67785 local6 | Same series, positions 1–6 | Positions 7–12 |
| GSE63980 local12 | Same series, positions 1–6 | Positions 7–18 |

The first two remote directions share data. Across directions the same person
may occur as auxiliary in one task and validation in the other. The local
studies also reuse participants from their corresponding remote task.
The original 6+12 budget is realized locally only in GSE63980 among the three
added series. There, lesion status and subseries coincide. These are separate
tests with study-specific limitations. The protocol cannot establish that
patients in different series never overlap. Repetition samples variation in
allocation within the available pools.

## Numerical scope

Each scope has five task definitions, 24 draws, 12 scored rules and nine
additional width-by-rule pairs, giving 120 decisions, 1,440 individual
score rows and 1,080 width checks. Count quantities and gate classifications
must agree. Numeric tolerances are absolute, with 2e-10 for losses and ranking
probabilities and 6e-8 for expected count, mean observed count and lift to
accommodate decimal export.
The roll-up checker recomputes first and all-draw means and paired contrasts
from the individually checked, rounded rows and verifies the frozen file
manifest. The original operational code verifies prediction hashes because
numerically equivalent projections can differ at the last digits under
different solvers. The independent checker compares actual metrics.

The separate processing check uses the first remote GSE67785 panel and
gives the seven forecasts exactly the same common genes for both processing
streams. It reconstructs both outcomes from the respective edgeR fits,
compares the first validation job indices and the alternate marker exclusions,
and verifies all 14 table rows. This sensitivity compares two native testing
families on one common reporting panel.
