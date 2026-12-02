"""
test_extract_generators.py

Validates extract_generators() on random VQAs.

Validity check: for random circuits, parameters, states and observables, the loss
    L(theta) = <psi| U(theta)^dag O U(theta) |psi>
computed exactly with Qiskit must equal the loss rebuilt ONLY from the extracted
generators and the effective observable:
    L(theta) = <psi| W^dag O_eff W |psi>,   W = prod_k exp(-i * scale * angle_k * G_k)

Run with either:  python test_extract_generators.py   or   pytest test_extract_generators.py
Should be universal for different generator extraction implementations (dense, sparse, etc.), as long as they
return the same effective generators and observable.
"""
import numpy as np
from scipy.linalg import expm
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter, ParameterExpression
from qiskit.quantum_info import SparsePauliOp, Statevector, random_statevector

from extract_generators_dense_benchline import extract_generators, unique_generators, SCALE
from extract_generators_dense_benchline import PARAMETRIC_GATES

PARAM_1Q = ["rx", "ry", "rz", "p"]
PARAM_2Q = ["rxx", "ryy", "rzz"]
CLIFFORD_1Q = ["h", "s", "sdg", "x", "y", "z", "sx"]
CLIFFORD_2Q = ["cx", "cz", "cy", "swap"]
NONCLIFF_1Q = ["t", "tdg"]


# ----------------------------------------------------------------- helpers
def random_vqa(n, depth, rng, clifford_only=False, p_param=0.5):
    """Random circuit mixing parametrized rotations and fixed gates."""
    qc = QuantumCircuit(n)
    pool = []
    fixed_1q = CLIFFORD_1Q + ([] if clifford_only else NONCLIFF_1Q)
    for _ in range(depth):
        if rng.random() < p_param:
            names = PARAM_1Q + (PARAM_2Q if n >= 2 else [])
            name = names[rng.integers(len(names))]
            k = 1 if name in PARAM_1Q else 2
            qubits = [int(q) for q in rng.choice(n, size=k, replace=False)]
            if pool and rng.random() < 0.2:                    # reuse a parameter
                theta = pool[rng.integers(len(pool))]
            else:
                theta = Parameter(f"t{len(pool)}")
                pool.append(theta)
            angle = float(rng.choice([1.0, 2.0, -0.5])) * theta  # ParameterExpression
            getattr(qc, name)(angle, *qubits)
        else:
            if n >= 2 and rng.random() < 0.5:
                name = CLIFFORD_2Q[rng.integers(len(CLIFFORD_2Q))]
                qubits = [int(q) for q in rng.choice(n, size=2, replace=False)]
            else:
                name = fixed_1q[rng.integers(len(fixed_1q))]
                qubits = [int(rng.integers(n))]
            getattr(qc, name)(*qubits)
    return qc


def random_observable(n, rng):
    terms = []
    for _ in range(int(rng.integers(1, 5))):
        label = "".join("IXYZ"[i] for i in rng.integers(0, 4, size=n))
        terms.append((label, float(rng.normal())))
    return SparsePauliOp.from_list(terms)


def angle_value(angle, values):
    if isinstance(angle, ParameterExpression):
        return float(angle.bind({p: values[p] for p in angle.parameters}))
    return float(angle)


def exact_loss(qc, values, state, obs):
    """Reference loss straight from the circuit."""
    psi = state.evolve(qc.assign_parameters(values))
    return float(np.real(psi.expectation_value(obs)))


def loss_from_generators(generators, angles, observable, values, state, scale=SCALE):
    """Loss rebuilt from generators + observable only (no circuit)."""
    psi = state.data.copy()
    for G, ang in zip(generators, angles):                     # circuit order
        psi = expm(-1j * scale * angle_value(ang, values) * G.to_matrix()) @ psi
    return float(np.real(np.vdot(psi, observable.to_matrix() @ psi)))


def naive_generators(qc):
    """Wrong-on-purpose extraction: raw Pauli of each rotation, fixed gates ignored."""
    
    gens, angs = [], []
    for inst in qc.data:
        g = inst.operation
        if any(isinstance(p, ParameterExpression) and p.parameters for p in g.params):
            qubits = [qc.find_bit(q).index for q in inst.qubits]
            gens.append(SparsePauliOp.from_sparse_list(
                [(PARAMETRIC_GATES[g.name], qubits, 1.0)], num_qubits=qc.num_qubits))
            angs.append(g.params[0])
    return gens, angs


def random_values(qc, rng):
    return {p: float(rng.uniform(-np.pi, np.pi)) for p in qc.parameters}


# ------------------------------------------------------------------- tests
def test_hadamard_example():
    """H, RZ(t), measure X  ->  generator X, observable Z, loss cos(t)."""
    t = Parameter("t")
    qc = QuantumCircuit(1)
    qc.h(0)
    qc.rz(t, 0)
    res = extract_generators(qc, SparsePauliOp("X"))
    assert [g.paulis.to_labels() for g in res.generators] == [["X"]]
    assert np.allclose(res.generators[0].coeffs, 1.0)
    assert res.observable.paulis.to_labels() == ["Z"]
    state = Statevector.from_label("0")
    for val in (0.3, 1.1, -2.0):
        got = loss_from_generators(res.generators, res.angles, res.observable, {t: val}, state)
        assert abs(got - np.cos(val)) < 1e-10


def test_cnot_rz_cnot_gives_zz():
    t = Parameter("t")
    qc = QuantumCircuit(2)
    qc.cx(0, 1)
    qc.rz(t, 1)
    qc.cx(0, 1)
    res = extract_generators(qc)
    assert res.generators[0].paulis.to_labels() == ["ZZ"]


def test_random_circuits_loss_matches():
    """Main validity test: generators + effective observable reproduce the exact loss."""
    n_checked = 0
    for seed in range(60):
        rng = np.random.default_rng(seed)
        n = int(rng.integers(1, 5))
        qc = random_vqa(n, depth=int(rng.integers(3, 16)), rng=rng)
        obs = random_observable(n, rng)
        res = extract_generators(qc, obs)
        assert len(res.generators) == sum(
            1 for i in qc.data if any(isinstance(p, ParameterExpression) and p.parameters
                                      for p in i.operation.params))
        state = random_statevector(2 ** n, seed=seed)
        for _ in range(4):
            vals = random_values(qc, rng)
            ref = exact_loss(qc, vals, state, obs)
            got = loss_from_generators(res.generators, res.angles, res.observable, vals, state)
            assert abs(ref - got) < 1e-8, f"seed={seed}: exact={ref}, from generators={got}"
            n_checked += 1
    assert n_checked == 240


def test_generators_hermitian_and_traceless():
    for seed in range(30):
        rng = np.random.default_rng(100 + seed)
        n = int(rng.integers(1, 5))
        res = extract_generators(random_vqa(n, 12, rng))
        for G in res.generators:
            M = G.to_matrix()
            assert np.allclose(M, M.conj().T)
            assert abs(np.trace(M)) < 1e-9           # conjugated Paulis stay traceless
            assert "I" * n not in G.paulis.to_labels()


def test_clifford_circuits_give_single_pauli_strings():
    for seed in range(30):
        rng = np.random.default_rng(200 + seed)
        n = int(rng.integers(2, 5))
        res = extract_generators(random_vqa(n, 14, rng, clifford_only=True))
        for G in res.generators:
            assert len(G) == 1 and abs(abs(G.coeffs[0]) - 1.0) < 1e-9


def test_naive_extraction_fails():
    """Sanity check that the loss test has power: ignoring fixed gates gives wrong losses."""
    n_bad = 0
    for seed in range(40):
        rng = np.random.default_rng(300 + seed)
        n = int(rng.integers(2, 5))
        qc = random_vqa(n, 14, rng)
        obs = random_observable(n, rng)
        state = random_statevector(2 ** n, seed=seed)
        gens, angs = naive_generators(qc)
        if not gens:
            continue
        vals = random_values(qc, rng)
        ref = exact_loss(qc, vals, state, obs)
        got = loss_from_generators(gens, angs, obs, vals, state)
        n_bad += abs(ref - got) > 1e-6
    assert n_bad >= 10, f"naive extraction only differed in {n_bad} cases"


def test_unique_generators():
    a, b = Parameter("a"), Parameter("b")
    qc = QuantumCircuit(2)
    qc.rx(a, 0)
    qc.rx(2 * b, 0)        # same generator up to scale
    qc.rzz(a, 0, 1)
    qc.rzz(b, 0, 1)
    qc.ry(a, 1)
    res = extract_generators(qc)
    assert len(res.generators) == 5
    assert len(res.unique_generators()) == 3


def test_unsupported_gate_raises():
    t = Parameter("t")
    qc = QuantumCircuit(2)
    qc.crx(t, 0, 1)
    try:
        extract_generators(qc)
    except NotImplementedError:
        return
    raise AssertionError("expected NotImplementedError")


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in tests:
        fn()
        print(f"PASS  {fn.__name__}")
    print(f"\nAll {len(tests)} tests passed.")
