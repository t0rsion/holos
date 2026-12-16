"""Trace a tied H1 lifetime in an eager PyTorch loss on the CPU.

Each run replaces loss.hspc. The proof checks one basis class on the
saved graph. It does not certify the gradient.
"""

from pathlib import Path

import torch

import holos_tda.torch as ht


def main():
    square = torch.tensor([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=torch.float64)
    points = torch.cat((square, square + square.new_tensor([10, 0])))
    # Swapping two labels preserves the diagram but changes the labeled graph.
    relabeled = points[[1, 0, 2, 3, 4, 5, 6, 7]]
    clouds = torch.stack((relabeled, points)).requires_grad_()
    batch = ht.rips_points_batch(
        clouds, modulus=47, threshold=2, ties="ordered", keep_source=True
    )
    loss = -batch.lifetimes(1).mean()
    loss.backward()

    sample = 1
    row = batch.lifetime_rows(1)[sample, 0]
    interval = batch.h1_interval(sample, row)
    birth, death = batch[sample].edges[row].tolist()
    print(f"Loss {loss.item()}, sample {sample}, row {row} in the full diagram")
    print(f"Backward uses birth edge {birth} and death edge {death}.")
    print(f"Gradient for sample {sample}\n{clouds.grad[sample]}")
    print(interval)

    # Both rows share this interval. The endpoint edges do not select a basis class.
    proof = batch.h1_witness(sample, row, basis_index=1)
    path = Path("loss.hspc")
    path.write_bytes(proof.artifact)
    print(f"Wrote basis index {proof.basis_index} to {path}. Class ID {proof.class_id}")
    print(f"holos-check {path} --emit class-json")
    return clouds, batch


if __name__ == "__main__":
    main()
