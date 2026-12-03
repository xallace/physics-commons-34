"""Numerical discovery only. Proof does not rely on numerical convergence.
Requires Python 3, NumPy, SciPy. Default deterministic seed: 3408.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.spatial.distance import pdist

BODIES = 8
FREE = np.array([0, *range(2, 16)])
EYE = np.eye(2)
IDS = np.arange(BODIES)


def unpack(vector):
    coords = np.zeros(2 * BODIES)
    coords[FREE] = vector
    return coords.reshape(BODIES, 2)


def displacements(vector):
    coords = unpack(vector)
    delta = coords[:, None, :] - coords[None, :, :]
    squared = np.einsum('ijk,ijk->ij', delta, delta)
    np.fill_diagonal(squared, np.inf)
    return coords, delta, squared


def equations(vector):
    coords, delta, squared = displacements(vector)
    force = coords - np.einsum('ij,ijk->ik', squared**(-1.5), delta)
    return force.ravel()[FREE]


def jacobian(vector):
    coords, delta, squared = displacements(vector)
    outer = np.einsum('ijk,ijl->ijkl', delta, delta)
    blocks = squared[:, :, None, None]**(-1.5) * (
        EYE - 3 * outer / squared[:, :, None, None]
    )
    blocks[IDS, IDS] = EYE - blocks.sum(axis=1)
    full = blocks.transpose(0, 2, 1, 3).reshape(16, 16)
    return full[np.ix_(FREE, FREE)]


def canonical_gauge(coords):
    coords = coords - coords.mean(axis=0)
    first = np.argmax(np.sum(coords * coords, axis=1))
    coords = np.roll(coords, -first, axis=0)
    cos_theta, sin_theta = coords[0] / np.linalg.norm(coords[0])
    rotation = np.array([[cos_theta, -sin_theta], [sin_theta, cos_theta]])
    coords = coords @ rotation
    coords[0, 1] = 0.0
    angles = np.arctan2(coords[1:, 1], coords[1:, 0])
    coords[1:] = coords[1:][np.argsort(angles)]
    return coords.ravel()[FREE]


def polygon(count, radius=1.0, twist=0.0):
    angles = np.arange(count) * (2 * np.pi / count) + twist
    return radius * np.column_stack((np.cos(angles), np.sin(angles)))


def normalize_shape(coords):
    coords = coords - coords.mean(axis=0)
    distances = pdist(coords)
    potential = np.sum(1 / distances)
    inertia = np.sum(coords * coords)
    return coords * (potential / inertia)**(1 / 3)


def first_shapes():
    return [
        polygon(8),
        np.vstack((polygon(7), [0.0, 0.0])),
        np.vstack((polygon(4), polygon(4, 0.445))),
        np.vstack((polygon(4), polygon(4, 0.586, np.pi / 4))),
        np.column_stack((np.arange(8) - 3.5, np.zeros(8))),
    ]


def random_shape(rng, iteration):
    if iteration % 4 == 1:
        coords = rng.normal(size=(4, 2))
        return np.vstack((coords, -coords))
    if iteration % 4 == 2:
        pairs = rng.integers(1, 5)
        coords = rng.normal(size=(pairs, 2))
        axis_coords = np.column_stack((rng.normal(size=8 - 2 * pairs), np.zeros(8 - 2 * pairs)))
        return np.vstack((coords, coords * [1, -1], axis_coords))
    return rng.normal(size=(8, 2))


def refine_shape(coords):
    start = canonical_gauge(normalize_shape(coords))
    result = root(equations, start, jac=jacobian, method='hybr', options={'xtol': 1e-10, 'maxfev': 300})
    if np.linalg.norm(equations(result.x), ord=np.inf) > 1e-8:
        return None
    recovered = unpack(result.x)
    full_residual = np.max(np.abs(recovered.mean(axis=0)))
    if full_residual > 1e-6 or np.min(pdist(recovered)) < 1e-6:
        return None
    refined = canonical_gauge(recovered)
    for step in range(4):
        refined -= np.linalg.solve(jacobian(refined), equations(refined))
    if np.linalg.norm(equations(refined), ord=np.inf) > 1e-12:
        return None
    return refined


def collect(trials=1200, seed=3408, target=20):
    candidates = []
    moments = []
    rng = np.random.default_rng(seed)
    starts = first_shapes()
    failures = 0
    for iteration in range(len(starts) + trials):
        coords = starts[iteration] if iteration < len(starts) else random_shape(rng, iteration - len(starts))
        try:
            refined = refine_shape(coords)
        except (np.linalg.LinAlgError, FloatingPointError):
            refined = None
        if refined is None:
            failures += 1
            continue
        inertia = float(np.dot(refined, refined))
        if all(abs(inertia - seen) > 1e-7 for seen in moments):
            moments.append(inertia)
            candidates.append(refined.tolist())
        if target and len(candidates) == target:
            break
    ranked = [candidates[index] for index in np.argsort(moments)]
    return ranked, {'attempted': iteration + 1, 'accepted_unique_candidates': len(ranked), 'failed_refinements': failures, 'seed': seed}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1200)
    parser.add_argument('--seed', type=int, default=3408)
    parser.add_argument('--target', type=int, default=20)
    parser.add_argument('--output', type=Path, help='Optional new JSON file; existing files are never overwritten.')
    options = parser.parse_args()
    vectors, stats = collect(options.trials, options.seed, options.target)
    package = {'normalization': 'G=m=lambda=1; y[0]=0 omitted from variables and equations',
               'radius': '0.000000001', 'centers': [[format(value, '.16f') for value in row] for row in vectors]}
    print(json.dumps(stats, indent=2))
    if options.output is None:
        print(json.dumps(package, indent=2))
    else:
        with options.output.open('x', encoding='utf-8') as stream:
            json.dump(package, stream, indent=2)
            stream.write('\n')
        print('Wrote', options.output.resolve())
