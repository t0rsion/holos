"""Learn channel weights from a noisy periodic signal without phase labels.

Each recording contains a cosine, a sine, and a drifting channel. Shuffling
the drift preserves its values but removes its time order. Each run replaces
the .hsph proofs and .npz data files for drift and shuffled.
"""

from math import inf, pi, tau
from pathlib import Path

import numpy as np
import torch

import holos_tda.torch as ht


def recordings(seed, count, shuffle):
    """Standardize each channel over a full recording. Save clean phase for scoring."""
    rng = torch.Generator().manual_seed(seed)
    t = torch.arange(54, dtype=torch.float64) / 54
    start, speed, direction = torch.rand(3, count, 1, generator=rng, dtype=t.dtype)
    phase = tau * (start + (2.75 + 0.5 * speed) * t)
    clean = torch.stack((phase.cos(), phase.sin()), dim=-1)
    drift = (direction - 0.5).sign() * (2 * t - 1)
    x = torch.cat((clean, drift.unsqueeze(-1)), dim=-1)
    x += 0.06 * torch.randn(x.shape, generator=rng, dtype=x.dtype)
    x -= x.mean(dim=1, keepdim=True)
    x /= x.square().mean(dim=1, keepdim=True).sqrt()
    if shuffle:
        rng = torch.Generator().manual_seed(170000 + seed)
        order = torch.rand(x.shape[:2], generator=rng, dtype=t.dtype).argsort(dim=1)
        x[:, :, 2] = x[:, :, 2].gather(1, order)
    return x, clean


def fit(train, trend, objective):
    """Fit squared channel gains with a fixed number of Adam steps."""
    logits = train.new_zeros((3,), requires_grad=True)
    optimizer = torch.optim.Adam([logits], lr=0.08)
    for x, slopes in zip(train.split(8), trend.split(8)):
        # Unit channel variance and weights summing to one fix the RMS radius.
        weights = logits.softmax(dim=0)
        z = x * weights.sqrt()
        movement = z.diff(dim=1).square().sum(dim=-1).mean()
        loss = movement + 0.25 * (weights - 1 / 3).square().sum()
        if objective == "smooth+time":
            loss = loss + 0.5 * (weights * slopes).sum(dim=1).mean()
        elif objective == "smooth+H1":
            loss = loss - 0.5 * ht.rips_points_batch(z, modulus=47).lifetimes(1).mean()
        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
    return logits.detach().softmax(dim=0)


def models(train):
    ramp = torch.linspace(-1, 1, train.size(1), dtype=train.dtype)
    ramp /= ramp.square().mean().sqrt()
    # The direction of drift can change between recordings.
    trend = (train * ramp[:, None]).mean(dim=1).square()
    yield "equal", train.new_full((3,), 1 / 3)
    # Only this reference knows which channel carries drift.
    yield "oracle", train.new_tensor([0.5, 0.5, 0.0])
    for objective in ("smooth", "smooth+time", "smooth+H1"):
        yield objective, fit(train, trend, objective)


def neighbor_error(z, clean):
    """Exclude nearby times. Ten steps span more than half a turn at every speed."""
    distances = torch.cdist(z, z)
    t = torch.arange(z.size(1))
    distances.masked_fill_((t[:, None] - t).abs() < 10, torch.inf)
    nearest = distances.argmin(dim=2)
    neighbor = clean[torch.arange(len(z))[:, None], nearest]
    return (clean * neighbor).sum(-1).clamp(-1, 1).acos().rad2deg().mean()


def phase_at_birth(checked, points, theta):
    """Compare the reference angles on one cycle and on the full birth graph."""
    # This graph contains every birth edge. Gaps below a third of a turn
    # prevent any triangle boundary from winding around the phase circle.
    points = points.double()
    upper = torch.cdist(points, points, p=inf) <= checked.interval[0]
    theta = theta.double().remainder(tau)
    gaps = theta[None, :] - theta[:, None]
    if not (gaps[upper].cos() > -0.5 + 1e-12).all():
        raise ValueError("The phase gaps are too large to check winding at birth.")
    # Add this many turns to take the shorter arc from u to v.
    wrap = (gaps < -pi).long() - (gaps > pi).long()
    winding = sum(k * int(wrap[u, v]) for u, v, k in checked.cycle)
    rows = [(u, v, int(wrap[u, v])) for u, v in wrap.triu(1).nonzero().tolist()]
    factor = checked.restricted_cochain_factor(
        rows, scale=checked.interval[0], modulus=checked.modulus
    )
    return winding % checked.modulus, factor


def alignment(turns, theta):
    """Compare phases with reference angles up to a shift and a reversal."""
    phase = tau * torch.tensor(turns, dtype=theta.dtype)
    return max((1j * (phase + sign * theta)).exp().mean().abs() for sign in (-1, 1))


def check_phase(z, clean, path):
    """Check the longest H1 bar of the first held-out recording."""
    diagram = ht.rips_points(z[0], modulus=47, keep_source=True)
    row = diagram.lifetime_rows(1)[0]
    if row < 0:
        raise ValueError("The first recording has no finite H1 bar.")
    coordinate = diagram.h1_coordinate(row)
    path.write_bytes(coordinate.artifact)
    checked = diagram.h1_coordinate(row, artifact=path.read_bytes())
    if len(set(checked.component_roots)) != 1:
        raise ValueError("The recording has several phase origins.")
    if checked.divisibility != 1:
        raise ValueError("The phase comparison requires a primitive lift.")

    # The simulator supplies the angles. The checker only sees the weighted graph.
    theta = torch.atan2(clean[0, :, 1], clean[0, :, 0])
    np.savez(path.with_suffix(".npz"), points=z[0].numpy(), theta=theta.numpy())
    score = alignment(checked.phase, theta)
    winding, factor = phase_at_birth(checked, z[0], theta)
    print(f"Checked H1 row {row} in {path}, phase alignment {score:.4f}")
    print(f"Modulo {checked.modulus}, cycle winding = {winding}, class factor at birth = {factor}")


def main():
    for name, shuffle in (("drift", False), ("shuffled", True)):
        train, _ = recordings(2701, 72 * 8, shuffle)
        test, clean = recordings(28121, 128, shuffle)
        floor = neighbor_error(clean, clean)
        print(name)
        print("model        squared gains        neighbor error   excess (degrees)")
        for model, weights in models(train):
            z = test * weights.sqrt()
            error = neighbor_error(z, clean)
            gains = " ".join(f"{w:.3f}" for w in weights)
            print(f"{model:12} {gains} {error:12.3f} {error - floor:15.3f}")
            if model == "smooth+H1":
                check_phase(z, clean, Path(f"{name}.hsph"))


if __name__ == "__main__":
    torch.set_num_threads(1)
    main()
