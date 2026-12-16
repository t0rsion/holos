"""Compare digit classifiers and trace one feature to a checked H1 cycle.

This exploratory split holds out images. Writers can overlap, and the two
tasks share zeros. Each run replaces digit.svg and digit.hspc.
"""

from pathlib import Path

import numpy as np
from sklearn.datasets import load_digits
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
from sklearn.model_selection import train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import holos_tda as h


def draw_cycle(image, points, cycle):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 8 8" width="400" height="400">',
        "<title>One checked H1 cycle through foreground pixel centers</title>",
    ]
    for (y, x), value in np.ndenumerate(image):
        gray = round(255 * value / 16)
        svg.append(
            f'<rect x="{x}" y="{y}" width="1" height="1" fill="rgb({gray},{gray},{gray})"/>'
        )
    # The edges form a chain over Z/2. They can appear in any order.
    for u, v, _ in cycle:
        (y1, x1), (y2, x2) = points[[u, v]] + 0.5
        svg.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" '
            'stroke="#db174d" stroke-width=".14" stroke-linecap="round"/>'
        )
    Path("digit.svg").write_text("\n".join([*svg, "</svg>"]), encoding="utf-8")


def compare(y, train, test, features, other):
    print(f"0 versus {other}")
    train = train[np.isin(y[train], [0, other])]
    test = test[np.isin(y[test], [0, other])]
    models = {}
    for name, x in features.items():
        model = make_pipeline(StandardScaler(), LogisticRegression())
        model.fit(x[train], y[train])
        correct = np.count_nonzero(model.predict(x[test]) == y[test])
        loss = log_loss(y[test], model.predict_proba(x[test]))
        print(f"  {name:<18} {correct}/{len(test)} correct, log loss {loss:.4f}")
        models[name] = model
    return models


def explain(model, sample, x, lengths):
    # Omit one bar from the feature calculation. Keep the pixels and model fixed.
    pair = np.repeat(x[[sample]], 2, axis=0)
    pair[1, 1] = lengths[sample, 1]
    full, reduced = model.decision_function(pair)
    print(f"Omitting the longest bar changes the H1 feature from {pair[0, 1]:.4f} to {pair[1, 1]:.4f}")
    print(f"The log odds of 1 change from {full:.4f} to {reduced:.4f}")


def check_cycle(image, points, batch, sample, lifetime):
    row = batch.lifetime_rows(1)[sample, 0]
    witness = batch.h1_witness(sample, row)
    path = Path("digit.hspc")
    path.write_bytes(witness.artifact)
    checked = h.verify_persistent_class(path.read_bytes(), points=points)
    if checked.interval[1] - checked.interval[0] != lifetime:
        raise ValueError("The checked lifetime differs from the classifier input.")
    draw_cycle(image, points, checked.cycle)
    print(f"Checked H1 row {row}, interval {checked.interval}. Wrote digit.hspc and digit.svg.")


def main():
    digits = load_digits()
    indices = np.flatnonzero(np.isin(digits.target, [0, 1, 6]))
    y = digits.target[indices]
    train, test = train_test_split(
        np.arange(len(y)), test_size=0.25, stratify=y, random_state=42
    )
    mask = digits.images[indices] > 8
    batch = h.rips_points_batch(map(np.argwhere, mask), keep_source=True)
    lengths = batch.lifetimes(2)
    count = mask.sum(axis=(1, 2))[:, None]
    pixels = mask.reshape(len(y), -1)
    joint = np.column_stack((count, lengths[:, 0]))
    features = {
        "count": count,
        "longest H1": lengths[:, :1],
        "count and H1": joint,
        "binary pixels": pixels,
        "pixels and H1": np.column_stack((pixels, lengths[:, 0])),
    }
    compare(y, train, test, features, other=6)
    models = compare(y, train, test, features, other=1)

    # The first held-out zero with a unique longest bar has an unambiguous row.
    eligible = (y == 0) & (lengths[:, 0] > lengths[:, 1])
    sample = test[eligible[test]][0]
    index = indices[sample]
    print(f"Count and H1 for 0 versus 1, image {index}, label {y[sample]}")
    explain(models["count and H1"], sample, joint, lengths)
    check_cycle(
        digits.images[index], np.argwhere(mask[sample]), batch, sample, joint[sample, 1]
    )
    return index


if __name__ == "__main__":
    main()
