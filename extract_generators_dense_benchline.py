"""
extract_generators_dense_benchline.py

Extract the generators of a parametrized Qiskit circuit as SparsePauliOps,
in the form assumed by Lie-algebraic (DLA) analyses of VQAs:

    U(theta) = F_total * prod_k exp(-i * SCALE * angle_k * G_k)

where G_k are the *effective* generators returned here and F_total is a fixed
unitary that gets absorbed into the observable (O -> F_total^dag O F_total).

Why "effective": a fixed gate F (H, CNOT, ...) that acts before a rotation
exp(-i a t P) can be pushed to the end of the circuit using
    exp(-i a t P) F = F exp(-i a t F^dag P F),
so the rotation's generator becomes F^dag P F, where F is the product of all
fixed gates applied earlier in the circuit.

Notes
-----
* Supported parametrized gates: rx, ry, rz, p, u1, rxx, ryy, rzz
  (each is exp(-i * angle/2 * Pauli), up to a global phase).
  Other parametrized gates raise NotImplementedError.
* Gates with all-numeric parameters are treated as fixed gates.
* The angle can be any ParameterExpression (e.g. 2*theta); the scale factor
  does not change the DLA, but it is stored so the loss can be reproduced.
* Uses dense 2^n x 2^n matrices, so it is meant for small n (roughly n <= 10).
 (later implements will use different representations for larger n)
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import ParameterExpression
from qiskit.quantum_info import Operator, SparsePauliOp

__all__ = ["extract_generators", "unique_generators", "ExtractionResult",
           "PARAMETRIC_GATES", "SCALE"]

# Pauli generator of each supported parametrized gate: gate = exp(-i * SCALE * angle * P)
PARAMETRIC_GATES = {
    "rx": "X", "ry": "Y", "rz": "Z", "p": "Z", "u1": "Z",
    "rxx": "XX", "ryy": "YY", "rzz": "ZZ",
}
SCALE = 0.5


@dataclass
class ExtractionResult:
    generators: list                      # effective generator per parametrized gate, in circuit order
    angles: list                          # angle (ParameterExpression) of each parametrized gate
    final_unitary: Operator               # product of all fixed gates (F_total)
    observable: Optional[SparsePauliOp]   # F_total^dag O F_total, or None if no observable given
    scale: float = SCALE                  # gate k = exp(-i * scale * angle_k * generators[k])

    def unique_generators(self, atol: float = 1e-9) -> list:
        """Distinct generators up to scalar multiples (what you feed into a DLA computation)."""
        return unique_generators(self.generators, atol)


def _is_parametrized(gate) -> bool:
    return any(isinstance(p, ParameterExpression) and len(p.parameters) > 0
               for p in gate.params)


def _to_pauli_op(matrix: np.ndarray, atol: float) -> SparsePauliOp:
    """Hermitian matrix -> SparsePauliOp with real coefficients."""
    op = SparsePauliOp.from_operator(Operator(matrix)).simplify(atol=atol)
    if np.max(np.abs(op.coeffs.imag)) > 1e-8:
        raise ValueError("Operator is not Hermitian (imaginary Pauli coefficients).")
    return SparsePauliOp(op.paulis, op.coeffs.real).simplify(atol=atol)


def extract_generators(circuit: QuantumCircuit,
                       observable=None,
                       atol: float = 1e-10) -> ExtractionResult:
    """
    Extract effective Pauli generators from `circuit`.

    Parameters
    ----------
    circuit    : QuantumCircuit made of parametrized rotations and fixed unitary gates.
    observable : optional SparsePauliOp / Operator / matrix. If given, the returned
                 `observable` is F_total^dag O F_total.
    atol       : coefficients below this are dropped.
    """
    n = circuit.num_qubits
    F = Operator(np.eye(2 ** n))          # product of fixed gates applied so far
    generators, angles = [], []

    for inst in circuit.data:
        gate = inst.operation
        name = gate.name
        if name == "barrier":
            continue
        if name in ("measure", "reset"):
            raise ValueError(f"Non-unitary instruction '{name}' is not supported.")
        qubits = [circuit.find_bit(q).index for q in inst.qubits]

        if _is_parametrized(gate):
            if name not in PARAMETRIC_GATES or len(gate.params) != 1:
                raise NotImplementedError(
                    f"Parametrized gate '{name}' is not supported. "
                    f"Supported: {sorted(PARAMETRIC_GATES)}")
            P = SparsePauliOp.from_sparse_list(
                [(PARAMETRIC_GATES[name], qubits, 1.0)], num_qubits=n)
            # effective generator: F^dag P F
            P_eff = _to_pauli_op(F.data.conj().T @ P.to_matrix() @ F.data, atol)
            generators.append(P_eff)
            angles.append(gate.params[0])
        else:
            # fixed gate: new accumulated unitary is gate @ F  (gate applied after F)
            F = F.compose(Operator(gate), qargs=qubits)

    O_eff = None
    if observable is not None:
        O = (observable.to_matrix() if isinstance(observable, SparsePauliOp)
             else Operator(observable).data)
        if O.shape != (2 ** n, 2 ** n):
            raise ValueError("Observable dimension does not match the circuit.")
        O_eff = _to_pauli_op(F.data.conj().T @ O @ F.data, atol)

    return ExtractionResult(generators, angles, F, O_eff)


def unique_generators(generators, atol: float = 1e-9) -> list:
    """Remove duplicates up to a nonzero scalar factor (keeps the first one seen)."""
    seen, out = {}, []
    for g in generators:
        labels = g.paulis.to_labels()
        coeffs = g.coeffs.real
        keep = [i for i in range(len(labels)) if abs(coeffs[i]) > atol]
        if not keep:
            continue
        keep.sort(key=lambda i: labels[i])
        c0 = coeffs[keep[0]]
        key = tuple((labels[i], round(float(coeffs[i] / c0), 8) + 0.0) for i in keep)
        if key not in seen:
            seen[key] = True
            out.append(g)
    return out
