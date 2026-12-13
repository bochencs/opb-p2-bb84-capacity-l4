# Search log

1. Read the task statement and official checker. The sole input representation is two to four computational Dicke rows, with at most 64 uses. The noise denominator limit is ten million. Both tracks score 25 at their respective 40-qubit records and exceed 25 strictly above those records.
2. Implemented the rotated symmetric-power recurrence and the adjoint channel map. The entropy derivative uses the matrix logarithm; constant identity terms cancel between the joint and output traces. The optimizer differentiates through normalization. A floor on the logarithm is used only for numerical search.
3. At 20 uses and BB84 noise 0.115, an unrestricted real search from a random seed produced a repeating four-weight pattern. At 64 uses, selecting residues 0 and 1 modulo four gave about 0.00007674 bits at BB84 noise 0.1215 and 0.00005243 bits at 2-Pauli noise 0.1210.
4. Compared other spacings. Spacing three improved the results substantially: at BB84 noise 0.123 and 2-Pauli noise 0.122 the full-block calculation gave approximately 0.000005673 and 0.000008242 bits respectively. Several other initializations converged toward nearly pure inputs with negligible information.
5. Continued the 44 real coefficients toward the zero crossing. The first joint certification at 0.12355 and 0.122575 returned L4 and 85.9078. The final certification at 0.1235603 and 0.122578 returned L4 and 86.0396. Increasing the noise further requires resolving very small entropy differences.

The higher block length provides more coefficients in each residue class; the Schur reduction makes optimization practical. These experiments do not isolate the cause of the earlier 30-to-40-qubit improvement. The search used the task statement, the official checker, and local numerical calculations.
