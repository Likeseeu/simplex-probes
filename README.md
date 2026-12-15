# Testing Orthogonality in a Simplex by Rescaling Its Edges

**Rui Xiao** · English preprint v1.0 · December 2026 · not peer reviewed

[Read the paper](paper.pdf) · [BibTeX](citation.bib) · [Citation metadata](CITATION.cff) · [Version notes](CHANGELOG.md) · [LaTeX source](paper.tex) · [Intermediate schedules](frontier.csv) · [25-round schedule](schedule.csv) · [All 540 schedules](optimal21.csv) · [Higher-dimensional constructions](packing.csv) · [Literature and counterexample review](related-work.md)

A right triangle projects its two legs onto the hypotenuse in two pieces. In higher dimensions each side facet contributes a projected piece. What can we infer about the edge angles when these pieces satisfy Pythagorean identities after selected edge lengths are changed?

**Start on page 28** for a worked example. In four dimensions the four side tetrahedra can each have volume 1/6 and project to four equal pieces of volume 1/12 on a base of volume 1/3. Two simplices can agree on all nine measurements while disagreeing on orthogonality. Halving just one edge separates the examples.

The paper asks how many rounds always suffice. A round rescales a selected group, measures every projected piece on the new base and then restores all lengths. We require an interior altitude foot. An exact test compares each squared side volume with the base volume times the corresponding projected volume. The error analysis asks how far the angles can be from 90 degrees when each comparison is nearly exact.

## Read the results

| Question | Location |
| --- | --- |
| Which schedules detect a right vertex exactly? | Sections 1–5 |
| How can a norm bound control the angles? | Sections 6–8 |
| What if only three rounds are allowed? | Section 9 |
| What is the 25-round threshold? | Section 10, Figure 4 |
| What happens for 4 through 24 rounds? | Section 11, pp. 16–18 |
| How do unequal side volumes affect a schedule? | Section 12, pp. 19–20 |
| Can the areas themselves certify that the altitude foot is interior? | Section 10.2, p. 15 |
| What do all optimal 21-round schedules have in common? | Theorem 13.1, pp. 21–22 |
| How does the best guarantee change as calibration varies? | Section 14, pp. 23–24 |
| What carries over to every dimension from six onward? | Theorem 15.1, pp. 25–26 |
| Does recording all facet and projection volumes reduce the exact count? | Appendix C, p. 28 |
| Which statements have been checked in Lean? | Appendix A and the two Lean files |

For Section 11 the six original side volumes are equal. Each round halves at most three edges and every round starts at the original lengths. Every foot is interior. The finite bounds assume the absolute value of each true relative projection residual is at most 0.001. Instrument accuracy needs a separate error calculation.

In frontier.csv, 134 means halve edges 1, 3 and 4 together. A slash separates rounds and a dash represents a baseline. Each row is a complete schedule for that budget. Rows need not be nested. The slope column is exact. The two cosine columns bracket the optimal finite risk. The degree columns are numerical conversions. Table 3 gives verified outward rounding. For example, fifteen rounds are necessary and sufficient for a deviation below 0.070 degrees. At equal calibration, 25 rounds suffice for below 0.0634 degrees. The 26-round result in Section 12 optimizes the uniform first-order guarantee over varying calibrations.

## Building a schedule

The simplest way to generate a 21-round minimizer is to take the pairs A = 56, B = 34, C = 12. Choose five distinct singletons, add 56 and 34 and then take every triple except 156, 256, 356, 456, 134 and 234. A group such as 156 means that edges 1, 5 and 6 are halved together. Restore all lengths every round. The file optimal21.csv enumerates all 540 choices with labeled edges and unordered rounds. They have the same first-order coefficient. Whether the exact nonlinear risk differs across the three classes is left unresolved.

For the uniform problem, R is the ratio of the largest allowed side volume to the smallest within a realization. At 25 rounds the first-order optimum is min(11R/10, 8/7). At R = 80/77 the two strategies tie. Above that value, the 21-round construction plus its missing singleton attains the 25-round optimum using only 22 rounds. At the specific finite target below 0.0634 degrees and tolerance 0.001, 25 rounds are necessary and sufficient for R at most 1.001. The minimum rises to 26 for R at least 1.01. The transition inside this gap remains unresolved.

## Beyond six dimensions

For n ≥ 6, allow up to n − 3 halvings per round. Begin with the n singletons and every set of size n − 3. For each four-element block in [packing.csv](packing.csv), take its complement. Replace all four rounds of size n − 3 containing that complement by a single round on the complement. Distinct blocks share at most one label. The blocks themselves describe omitted labels and are not the rounds to execute. The column first_budget_shown is a sufficient starting budget. Other constructions may attain the same value earlier.

In ten dimensions this saves 15 of 130 rounds. Every budget from 115 through 128 has optimal first-order coefficient 20/19, for every allowed spread R ≥ 1. This is the slope of an angle in radians at zero residual. Finite-error thresholds require additional estimates.

## Reproduce the results

Run the following command from the extracted directory with Python 3.10 or later and assertions enabled. It requires no additional packages or network access.

    python -S check.py

The runner uses a temporary copy, executes nine checks, and compares all five regenerated CSV tables with the supplied files. It compares exact fields as text and permits a relative difference of 1e-12 only in floating-point degree approximations. The final message should read “All nine standard-library checks passed.” See [verified-output.txt](verified-output.txt) for individual results, optional calculations and Lean output. The reference run used Python 3.13.9 and Lean 4.19.0.

For a short geometry check, run just the first command below. These are the individual checks. Some regenerate tables in the current directory.

    python examples.py
    python verify001b.py
    python verify.py
    python check_table.py
    python accuracy.py
    python frontier.py
    python cross.py
    python audit.py
    python packing.py

The examples check uses determinants in coordinates on the original simplex. The packing check constructs the schedules in dimensions 6 through 12, checks the averaging rules for every deleted pair and evaluates 346,264 row inequalities. These finite checks illustrate the general proofs in Appendix C and Section 15.

The 75 keys in certificates.json identify design classes by sorted calibration and binary record, minimized over round permutations. Each key has 15 pairs of primal and dual rational vectors ordered by edge pair. The verifier checks feasibility, dual equalities and equality of objective values.

The nine entries in frontier.json each give a starting design, 15 sparse rational dual vectors and a list of integer witnesses. Dual indices count from zero, round first and edge second. Witnesses give a common denominator followed by 15 signed numerators in lexicographic edge-pair order. The verifier proves both ends of each budget block. The independent cross-check builds the same covering problem using rational matrix products and a different round order. It branches directly on uncovered constraints without reducing by symmetry. It shares the certificate data and does not import the first verifier. Proof verification does not require the exploratory solver.

The audit enumerates families of omitted triples and checks the five obstructions of Table 4. It does not read frontier.json. It checks the scaled examples at both ends of each affine interval and recomputes the exterior-foot example from its three vertices.

For optional calculations use a fresh Python 3.13 environment and the pinned dependencies.

    python -m pip install -r requirements.txt
    python stability.py
    python envelope.py
    python weighted.py
    python weighted.py 1 1 1 1 1 101/100
    python weighted.py 1 1/2 4 8 16 32
    python weighted.py 1 1 4 8 16 32
    python weighted.py 1 2 4 8 16 32

The weighted test compares the five-singleton and six-singleton schedules with all triples. It accepts six positive rational side volumes. SciPy proposes solutions and exact arithmetic checks the primal and dual witnesses. Ill-conditioned or very large inputs may fail rational reconstruction. Compare with verified-output.txt. To redraw the plots after verification run plots.py and curve.py. The optional generator generate.py overwrites certificates.json and should be run in a separate copy.

For the twelve local Lean statements, use Lean 4.19.0 with its standard library and run the following commands.

    lean Simplex.lean
    lean Audit.lean

The first Lean file checks integer inequalities, the number of available rounds and the two lists of violated rounds. The second checks the 8/7 row bound and the five lists of Table 4. The geometric arguments and the full covering proofs remain outside Lean. No compiled Lean binaries are included.

Build twice with TeX Live, pdfLaTeX, TikZ, Latin Modern and the packages listed in paper.tex. Keep accuracy.tex, frontier.tex, calibration.tex, structure.tex, packing.tex, examples.tex and the three PDF figures alongside the main source.

    pdflatex -no-shell-escape -halt-on-error paper.tex
    pdflatex -no-shell-escape -halt-on-error paper.tex

## Scope and citation

This is an unreviewed preprint. The direct Pythagorean identity is classical. The paper studies the converse under a specified measurement protocol and makes no priority claim. Appendix A describes how OpenAI ChatGPT assisted with derivations, literature searches, English writing and checks. [Related work](related-work.md) lists comparisons and the limits of the search.

Please specify the version and the relevant theorem when citing the results. A [BibTeX entry](citation.bib) is included. The [checksum manifest](SHA256SUMS) covers the original files in the release archive, excluding the manifest itself. A Git checkout with automatic line-ending conversion may have different byte hashes.
