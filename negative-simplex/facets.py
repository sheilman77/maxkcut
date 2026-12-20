"""A Nyström check of the intrinsic tetrahedral operator in Section 2.

Use six oriented facets, without the symmetry decomposition in the proof.
All computations use floating point. Changing the quadrature order and
the size of the integration box tests convergence empirically.
"""

from itertools import combinations

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse.linalg import eigsh


def discretize(rho, order, cutoff):
    """Return the symmetric matrix for L and the rotation and offset modes.

    rho is the actual (negative) correlation. Each of the six gap quadrants
    is truncated at cutoff in both coordinates. Each square has order**2
    product Gauss-Legendre nodes. The matrix has size 6 * order**2.
    """
    if not -1 < rho < 0:
        raise ValueError("expected -1 < rho < 0")
    if order < 2 or not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("expected order >= 2 and a positive, finite cutoff")

    nodes, weights = leggauss(order)
    nodes = (nodes + 1) * (cutoff / 2)
    weights = weights * (cutoff / 2)
    gaps = np.array(np.meshgrid(nodes, nodes, indexing="ij")).reshape(2, -1).T
    w = np.tile(np.outer(weights, weights).ravel(), 6)
    z = np.zeros((len(w), 4))
    directions = np.zeros_like(z)
    faces = list(combinations(range(4), 2))
    for f, (i, j) in enumerate(faces):
        block = slice(f * len(gaps), (f + 1) * len(gaps))
        z[block, [t for t in range(4) if t not in (i, j)]] = gaps
        directions[block, i] = 1
        directions[block, j] = -1

    # Project to the mean-zero hyperplane. The common surface factor
    # cancels in D^{-1}T. With rho = -r the cross term in log(K) is -r Pz.Pw.
    x = z - z.mean(axis=1, keepdims=True)
    half_norm = np.einsum("ij,ij->i", x, x) / 2
    matrix = x @ x.T
    matrix *= rho
    matrix -= half_norm[:, None]
    matrix -= half_norm[None, :]
    np.exp(matrix, out=matrix)

    # Write c for the inner product of two direction vectors e_i - e_j.
    # T uses c and D uses c^2/2 (2 on the same facet, 1/2 on neighbors).
    # Compute D before turning each kernel block into the kernel of T.
    D = np.zeros_like(w)
    blocks = [slice(i * len(gaps), (i + 1) * len(gaps)) for i in range(6)]
    for a in blocks:
        for b in blocks:
            c = directions[a.start] @ directions[b.start]
            kernel = matrix[a, b]
            if c:
                D[a] += (c * c / 2) * (kernel @ w[b])
            kernel *= c
    if np.any(D <= 0) or not np.isfinite(D).all():
        raise FloatingPointError("invalid facet weights, check the cutoff")

    # Conjugation by diag(sqrt(w*D)) makes the discretization self-adjoint
    # in ordinary Euclidean coordinates. Apply the same map to test fields.
    factors = np.sqrt(w / D)
    matrix *= factors[:, None]
    matrix *= factors[None, :]
    scale = np.sqrt(w * D)[:, None]

    # Three generators of rotations of the mean-zero hyperplane. We omit
    # the common factor sqrt((1-rho**2)/2) in the physical normal velocity.
    basis = np.eye(4)[:3] - np.eye(4)[3]
    fields = []
    for u, v in combinations(basis, 2):
        A = np.outer(u, v) - np.outer(v, u)
        fields.append(np.einsum("ij,ij->i", directions, x @ A.T))
    rotations = np.linalg.qr(scale * np.column_stack(fields))[0]
    offsets = np.linalg.qr(scale * directions[:, :3])[0]
    return matrix, rotations, offsets


def diagnose(rho, order=18, cutoff=10.0):
    """Estimate the extreme eigenvalues and directly test both eigenspaces.

    For the intrinsic Hessian, the expected rotational eigenvalue of L is
    rho. Hence lambda_4 - rho estimates the first positive eigenvalue of
    the normalized Hessian after removing the three rotations.
    """
    matrix, rotations, offsets = discretize(rho, order, cutoff)
    # Fixed starting vector for Lanczos. Ask for more than
    # four eigenvalues so that the triply repeated extremes can be resolved.
    start = np.random.default_rng(217).standard_normal(len(matrix))
    eigenvalues = np.sort(eigsh(
        matrix, k=12, which="BE", v0=start, return_eigenvectors=False,
        tol=1e-13, ncv=min(len(matrix), 48),
    ))
    # Lanczos may miss part of a repeated eigenvalue. If the expected
    # endpoint multiplicities are absent, compute the whole spectrum.
    if eigenvalues[2] - eigenvalues[0] > 1e-10 or eigenvalues[-1] - eigenvalues[-3] > 1e-10:
        eigenvalues = np.linalg.eigvalsh(matrix)
    return {
        "rho": float(rho),
        "order": order,
        "cutoff": cutoff,
        "lambda_min": float(eigenvalues[0]),
        "lambda_max": float(eigenvalues[-1]),
        "fourth_minus_rho": float(eigenvalues[3] - rho),
        "rotation_residual": float(
            np.linalg.norm(matrix @ rotations - rho * rotations, 2)
        ),
        "offset_residual": float(np.linalg.norm(matrix @ offsets - offsets, 2)),
    }


def rows():
    """Return one record for each correlation and quadrature setting."""
    return [
        diagnose(rho, order, cutoff)
        for rho in (-1 / 3, -0.5, -2 / np.sqrt(7), -0.9, -0.99)
        for order, cutoff in ((14, 8.0), (18, 10.0))
    ]


if __name__ == "__main__":
    import csv
    import sys

    records = rows()
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0].keys())
    writer.writeheader()
    writer.writerows(records)
