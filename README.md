# qiskit-dla

Checks whether a variational circuit is going to hit a barren plateau, before you train it.

You give it a parameterized Qiskit circuit, an input state and an observable. It finds the circuit's dynamical Lie algebra (DLA), uses the formula from [Ragone et al.](https://arxiv.org/abs/2309.09342) to predict the gradient variance, and then compares that with gradients it actually samples.

This is a QAMP 2026 project ([issue #11](https://github.com/qiskit-advocate/qamp-2026/issues/11)). Saksham Hassanandani does the math-to-code side, Ilya does implementation, and Jorge Martinez (IBM) is our mentor. Still early.

## How it works

Start with the circuit's generators and keep taking commutators until you stop getting anything new. What you end up with is the DLA, $\mathfrak{g}$. It breaks into simple pieces $\mathfrak{g}_j$. If the state $\rho$ or the observable $O$ is in $i\mathfrak{g}$ and the circuit is deep enough, then

$$\mathrm{Var}_\theta[\ell] = \sum_j \frac{P_{\mathfrak{g}_j}(\rho)\,P_{\mathfrak{g}_j}(O)}{\dim \mathfrak{g}_j}$$

$P_{\mathfrak{g}_j}$ is the purity: how much of $\rho$ (or $O$) lies inside that piece. A big DLA gives a small variance, and that's a barren plateau.

## Steps

1. Get the generators out of a `QuantumCircuit` as `SparsePauliOp`s
2. Find the DLA
3. Compute the purities and the predicted variance
4. Compare with sampled gradients from `EstimatorV2`, simulators first, small hardware runs later

First goal: get $\mathfrak{so}(2n)$ with dimension 15, 28, 45 for matchgate circuits on 3, 4, 5 qubits, and $\mathfrak{su}(2^n)$ for a hardware-efficient ansatz.

## Why Qiskit, when PennyLane already has Lie closure?

PennyLane is organized around gradients. A circuit is a function you differentiate, you can ask a gate for its generator, and there's a `liealg` module with closure, structure constants, the center and Cartan decompositions.

Qiskit is organized around running circuits on hardware: circuits, the transpiler, Sampler and Estimator. From my understanding there's no general way to ask a gate for its generator, and we haven't found a DLA package for it.

So computing the DLA is not the new part. The new part is that you can point this at a Qiskit circuit you already wrote, get a variance prediction back, and see how it holds up against measured gradients on a simulator or a real backend. As far as we can tell, PennyLane's module stops at the algebra and doesn't do the variance prediction.

## Can we avoid computing the whole DLA?

Sometimes. Closure takes time polynomial in $\dim \mathfrak{g}$, and $\dim \mathfrak{g}$ can be $4^n$, so it's slowest exactly when the circuit has a barren plateau.

If every generator is a single Pauli string, we can skip closure. These algebras are fully classified, and PauLie (`pip install paulie`) reads off the type and dimension from which generators anticommute, in polynomial time.

If the generators are sums of Pauli strings, like QAOA or any layer that shares one parameter, that shortcut doesn't apply. The DLA can also come out much smaller than the single-Pauli version would. Here we run closure numerically and stop early if the dimension keeps blowing up.

Either way, the variance formula needs the purities and not just the dimension. So when the DLA is small we still need an actual basis.

## Worth knowing

Circuits with a small DLA can usually be simulated classically too. So "no barren plateau" often comes with "no quantum advantage".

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
| [Fast numerical generation of Lie closure](https://arxiv.org/abs/2506.01120) | Stable closure that keeps operators sparse. Relevant to our Gram-Schmidt bug. |
| [Allcock et al.](https://arxiv.org/abs/2407.12587) | QAOA DLAs with known dimensions, good test cases |
| [Cerezo et al.](https://arxiv.org/abs/2312.09121) | The "trainable usually means simulable" argument |
| [DLAs cannot describe shallow QAOA](https://arxiv.org/abs/2608.04252) | Where the deep-circuit assumption breaks |
