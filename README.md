# qiskit-dla

A barren plateau diagnostic for Qiskit. It predicts how large a variational circuit's gradients will be before you train it, and then checks that prediction against measured gradients.

## The problem

Variational quantum algorithms train a parameterized circuit by following the gradient of a loss. For many circuits that gradient shrinks exponentially as you add qubits. This is a barren plateau, and once you're on one, training needs an exponential number of shots to make progress.

For years, knowing whether a given circuit had this problem meant matching it to one of many separate results about expressivity, entanglement, locality or noise. [Ragone et al.](https://arxiv.org/abs/2309.09342) and, independently, [Fontana et al.](https://arxiv.org/abs/2309.07902) replaced that patchwork with one exact formula. As far as we know, nothing in the Qiskit ecosystem lets you apply it to a circuit directly. That's what this project builds.

## The idea

Take the circuit's generators $H_1, \dots, H_K$ and keep taking commutators until nothing new appears. The result is the circuit's dynamical Lie algebra (DLA), $\mathfrak{g}$. It describes every direction a deep circuit built from those gates can move in, and it splits into simple pieces $\mathfrak{g}_j$ plus a center.

If the input state $\rho$ or the observable $O$ lies in $i\mathfrak{g}$, and the circuit is deep enough, the loss $\ell(\theta) = \mathrm{Tr}[U(\theta)\rho U(\theta)^\dagger O]$ has variance

$$\mathrm{Var}_\theta[\ell] = \sum_j \frac{P_{\mathfrak{g}_j}(\rho)\,P_{\mathfrak{g}_j}(O)}{\dim \mathfrak{g}_j}$$

where the purity $P_{\mathfrak{g}_j}$ measures how much of $\rho$ or $O$ lies inside that piece. So trainability comes down to two things you can work out without training: how big the DLA is, and how much of the state and observable sit inside it.

- Exponentially large DLA, such as $\mathfrak{su}(2^n)$ for a generic hardware-efficient ansatz: barren plateau.
- Polynomially large DLA, such as $\mathfrak{so}(2n)$ for matchgate circuits (dimension $n(2n-1)$): no barren plateau, unless the purities are themselves tiny.

## What the tool does

Given a parameterized `QuantumCircuit`, an initial state and an observable:

1. **Extract the generators** as `SparsePauliOp`s.
2. **Find the DLA.** When every generator is a single Pauli string, the algebra's type and dimension can be read off from which generators anticommute, in polynomial time, without building the algebra. When generators are sums of Pauli strings (QAOA, or any layer sharing one parameter), we compute the closure numerically and stop early if the dimension grows exponentially.
3. **Compute the purities** and the predicted variance.
4. **Validate** against gradients sampled with `EstimatorV2` (parameter shift), on simulators and, for small circuits, on IBM hardware.

We test on four circuit families that cover both regimes: hardware-efficient ansätze, matchgate/free-fermion circuits, QAOA for Ising models, and symmetry-preserving ansätze.

## Roadmap

- [ ] **First milestone:** Pauli-basis DLA plus the variance formula, checked against sampled gradients for at least three families at $n \le 6$ on a simulator. This includes recovering $\mathfrak{so}(2n)$ with dimension 15, 28, 45 for $n = 3, 4, 5$, and the exponential $\mathfrak{su}(2^n)$ case.
- [ ] **Package:** general (non-Pauli) DLAs, purities, variance prediction and an exponential-growth warning, with tests and docs
- [ ] **Tutorials:** DLA basics on small examples; the four families; prediction vs. sampled gradients, including a small hardware run
- [ ] **Write-up (stretch):** predicted vs. measured variance at finite depth and under noise

## Scope and limits

**The formula has assumptions.** It needs a deep circuit, and $\rho$ or $O$ inside $i\mathfrak{g}$. Shallow circuits and noisy hardware can behave differently, which is why step 4 exists and why finite depth and noise are the main open questions here.

**Trainable often means simulable.** Circuits with a small DLA can usually be simulated classically. A "no barren plateau" result from this tool is not a claim of quantum advantage, and the tool should say so.

**Related tools.** PennyLane has a `liealg` module for Lie closure, structure constants and Cartan decompositions. As far as we can tell it stops at the algebra and doesn't predict variance. This project is not a new way to compute a DLA. It takes a Qiskit circuit as written, returns a variance prediction, and tests it against the Qiskit primitives and IBM backends.

## Team

A [QAMP 2026](https://github.com/qiskit-advocate/qamp-2026/issues/11) project, November 2026 to February 2027.

- Saksham Hassanandani ([@Chamxgus](https://github.com/Chamxgus)): theory and math-to-code
- Ilia: implementation
- Jorge Martinez (IBM): mentor

Built on the Qiskit SDK and Qiskit Aer. Status: early.

## Sources

| Source | What it helps with |
|---|---|
| [Ragone et al.](https://arxiv.org/abs/2309.09342) | The variance formula. Main paper. |
| [Fontana et al.](https://arxiv.org/abs/2309.07902) | Same result, derived through the adjoint representation |
| [Larocca et al.](https://arxiv.org/abs/2105.14377) | Earlier paper tying barren plateaus to the DLA. Has an appendix on computing one. |
| [Diaz et al.](https://arxiv.org/abs/2310.11505) | Matchgate variance when neither $\rho$ nor $O$ is in the DLA |
| [PennyLane DLA demo](https://pennylane.ai/demos/tutorial_liealgebra) | Intro to DLAs with code |
| [PennyLane `liealg` docs](https://docs.pennylane.ai/en/stable/code/qp_liealg.html) | What their API looks like, to compare against |
| [PennyLane g-sim demo](https://pennylane.ai/demos/tutorial_liesim) / [paper](https://arxiv.org/abs/2308.01432) | Why a small DLA means classically simulable |
| [Aguilar et al.](https://arxiv.org/abs/2408.00081) | Classification of DLAs made from Pauli strings |
| [PauLie paper](https://arxiv.org/abs/2608.30771) / [code](https://github.com/QPauLie/PauLie) | Fast Pauli-string classification we can call |
| [Fast numerical generation of Lie closure](https://arxiv.org/abs/2506.01120) | Stable closure that keeps operators sparse |
| [Allcock et al.](https://arxiv.org/abs/2407.12587) | QAOA DLAs with known dimensions, good test cases |
| [Cerezo et al.](https://arxiv.org/abs/2312.09121) | The "trainable usually means simulable" argument |
| [DLAs cannot describe shallow QAOA](https://arxiv.org/abs/2608.04252) | Where the deep-circuit assumption breaks |
