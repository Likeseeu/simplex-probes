# Evidence and scope of the priority review

Preprint v1.0 · Literature and counterexamples · December 2026

## Assessment

This search focused on the exact six-edge budget sequence, the classification of the 540 labeled minimizers at 21 rounds and the dependence of the uniform 25-round cost on the allowed spread of facet volumes. The sources checked below do not establish priority. They do show that the underlying projection identity, a number of matrix methods, the hitting-set framework and fractional matching terminology have precedents. The 2026 paper by Tran is especially relevant to how this manuscript should be described.

The three-dimensional formula is [de Gua’s theorem](https://mathworld.wolfram.com/deGuasTheorem.html). [Alvarez](https://www.cs.bc.edu/alvarez/NDPyt.pdf) gives a direct higher-dimensional argument. Appendix C illustrates the direct theorem, then asks what data suffice for the converse.

## Closest geometric comparison

[Quang Hung Tran, A Projection Identity for Simplices, arXiv:2609.01226](https://arxiv.org/abs/2609.01226) studies a frame operator formed from unit directions. Section 5 asks how many projection subspaces detect orthogonality and gives a sharp quantitative estimate. Our model changes the edge lengths and observes each projected piece.

| Question | Tran, Sections 5.2–5.3 | Present manuscript |
| --- | --- | --- |
| What changes? | A projection subspace of specified dimension | A subset of edge lengths, with directions fixed |
| What is observed? | A scalar condition on the frame operator for each subspace | All componentwise facet-volume residuals on the recomputed simplex |
| What is counted? | Detecting subspaces | Rounds of simultaneous edge changes |
| What controls quantitative accuracy? | Deviation over lines and the directional frame | Calibrated inverse Gram entries, with separate bounds on residuals |

The word “projection” alone does not identify the experiment. A comparison of the two test counts as though they measured the same operations would be misleading. It remains to be checked whether a transformation between these two observation models preserves the sparsity restriction, the cost of a round and the componentwise bounds.

## Other relevant sources

| Reference | Point of contact | Limit of the comparison |
| --- | --- | --- |
| [Mandolesi, Section 3](https://arxiv.org/abs/1905.08057) | Projection factors and higher-dimensional Pythagorean identities | Treat the direct area and volume theorem as classical. |
| [Halikias and Townsend](https://arxiv.org/abs/2212.09841) and [Drton, Sturmfels and Sullivant](https://arxiv.org/abs/math/0509390) | Query complexity and the dimension obstruction in a related matrix model | Section 1 states the restrictions on the alphabet and the number of altered labels. |
| [Casini, Garulli and Vicino](https://doi.org/10.1016/j.automatica.2006.01.006) | Worst-case input design with bounded errors | Our loss involves a normalized matrix inverse and a finite menu of grouped queries. |
| [Herzet et al., Lemma 1](https://arxiv.org/pdf/1211.7283) | Coherence bound after eliminating other columns | The estimate used in Section 10 is prior work. The simple proof fixes its normalization here. |
| [Chandrasekaran et al.](https://arxiv.org/abs/1102.1472) | Implicit hitting sets and violated constraints | Section 11 uses a finite list of problem-specific obstruction matrices. No general hitting-set algorithm is claimed. |
| [Kühn, Osthus and Townsend](https://arxiv.org/abs/1304.6901) and [Jia, Fan and Liu](https://doi.org/10.1016/j.dam.2026.02.010) | Fractional perfect matching and deletion of vertices | The graph case of the deletion condition has an established name. Here the condition arises from extremal residual inequalities. |

## Searches and unresolved questions

Targeted searches of the open web, arXiv and publisher records used the following combinations, with variants for singular and plural forms.

- “simplex”, “projection identity”, “orthogonality”, “converse”, “rescaling”, “facet” and “de Gua”
- “hollow symmetric”, “matrix-vector”, “bounded error”, “binary probes” and “minimax”
- “set membership”, “input design”, “worst case” and “infinity norm”
- “fractional perfect matching”, “deleting vertices”, “fractional factor-critical” and “hypergraph”
- “implicit hitting sets”, “counterexample”, “test selection” and “bounded errors”
- The numerical fingerprints “26/21” and “29/24” together, plus “26 rounds” with “simplex”, “rescaling” and “orthogonality”

No direct match for the exact sequence or the two calibration formulas emerged from these searches. Exact-string searches can miss equivalent results phrased as graph reconstruction, polytope containment or extremal norm problems. This review did not systematically cover subscription databases, non-English archives or unpublished manuscripts. It does not substitute for peer review.

## Counterexample audit

1. **Exterior altitude foot.** Example 10.4 keeps all three unsigned identities while violating orthogonality. Direct cross products check the actual triangle areas. The extra volume test in Section 10.2 detects the failure, and it has a sufficient version for uncertain measurements.
2. **Only checking calibration endpoints.** In Example 14.3 the endpoints both give 11/20 at L = 2. The interior value is 11/10. The argument allows an arbitrary factor L. Proposition 12.3 uses vertices in the larger joint space of budgets and matrix entries.
3. **Changing one volume.** Raising the last side volume to 101/100 of the others leaves the 26-round cost at 11/10 and raises the 25-round schedule of Figure 4 to 1111/1000. At tolerance 0.001 this supplies a finite-error obstruction. The exact transition between spreads 1.001 and 1.01 is not determined.
4. **Classification.** Counting omitted triples gives a proof separate from the prior branch search. The audit program rebuilds the classification without importing frontier.json. The two Lean files check individual integer inequalities and violation lists. They do not prove the entire geometric reduction, the classification or the real-valued limits.

5. **All volumes at once.** The two simplices of Appendix C agree on all baseline facet and projection volumes. The script examples.py uses Gram determinants to check those data and the failure after halving one edge.

## Limits of this review

Independent review would be particularly useful for the equality case of the norm envelope, the lower-witness argument in Section 11, and the order of quantifiers in Section 14. The search did not establish priority for the higher-dimensional construction in Section 15 or address optimal block packings. The index r is a budget on preselected rounds. The family is chosen before the calibration, and the residuals use the true calibration. Simultaneous uncertainty in the observed volumes requires a separate error budget. The paper makes no claim of novelty or publication priority.
