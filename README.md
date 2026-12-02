# Extremal trees for the degree-ratio Sombor index

Which tree on $n$ vertices maximizes $q/\mathrm{DRSO}$? Here $q$ is the largest eigenvalue of the signless Laplacian $D+A$. An edge joining degrees $a,b$ contributes $\sqrt{(a/b)^2+(b/a)^2}$ to DRSO.

Wang and Jahanbani conjectured in §6 that a balanced spider maximizes this ratio for every $n\ge7$. The first failure occurs at **15 vertices**. The unique winner has degrees $5,3,2^7,1^6$ (superscripts denote multiplicities). At 121 vertices the unique winner has degrees $21,3^{21},2^{57},1^{42}$. These trees are recovered from their degrees by attaching the remaining vertices in nonincreasing degree order, breadth first. [Original conjecture, pp. 394–395](https://match.pmf.kg.ac.rs/electronic_versions/Match98/n1/match98n1_379-396.pdf#page=16)

## Results and reproduction

The [large-order asymptotic proof and review notes (Chinese)](asymptotics.zh.md) give a leading equivalent for the optimum and the maximum degree of every asymptotically optimal tree. For DRSO the decay exponent is $(3-\sqrt{5})/2$ and the leading coefficient is approximately 0.2316758449. The argument covers continuous degree-ratio costs with a positive minimum at 1 and a power-law tail. The note includes a separately solvable branch-cost example and a dated comparison with prior work. It is a research draft.

- [An elementary counterexample and an infinite family](counterexample.md) give analytic proofs that do not require running the code.
- [Proof of the degree-sequence reduction and certificate method (Chinese)](proof.zh.md). The degree sequence of each winner can be found by a terminating exact comparison procedure. An explicit formula for the winning sequence as a function of $n$ remains open.
- [Certificate table](certified_trees.csv) for every order from 3 to 125, plus 256 and 512. Each row records its unique winning degree sequence and a rational cutoff that strictly separates it from every other greedy tree. Uniqueness among all trees then follows from the fixed-degree-sequence theorem.

Run with Python 3.9 or later. The solver uses only the standard library.

```sh
python extremal_tree.py --verify
python extremal_tree.py 15
python extremal_tree.py 121
```

The first command verifies every row. The other commands solve the indicated orders from scratch, returning all winners up to isomorphism, zero-based edge lists and rational score intervals. The solver accepts orders outside the table. Runtime depends on the order and on how well the bounds separate candidates.

These are research notes and reproducible computations. The mathematical arguments and the program were developed with OpenAI Codex. The paper posing the problem and the prior extremal theorems are credited in the notes. The repository materials are available under the [MIT license](LICENSE).
