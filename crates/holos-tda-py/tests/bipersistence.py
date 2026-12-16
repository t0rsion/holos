"""Focused smoke tests for the finite bipersistence Python API."""

import pytest

from holos_tda.bipersistence import (
    degree_rips_bipersistence,
    load_bipersistence_artifact,
    reopen_bipersistence_artifact,
)

_CYCLE = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (0, 3, 1.0)]


def test_cycle_module_and_artifact():
    module = degree_rips_bipersistence(4, _CYCLE, modulus=47)

    _assert_cycle_module(module)
    _assert_cycle_atlas(module)
    _assert_cycle_artifact(module)


def test_grid_queries_reject_boolean_grade_indices():
    module = degree_rips_bipersistence(4, _CYCLE)
    with pytest.raises(ValueError, match="grade"):
        module.map_rank((True, 1), (1, 3))
    with pytest.raises(ValueError, match="grade"):
        module.record_region([(1, 1), (1, True)])


def _assert_cycle_module(module):
    assert module.scales == [0.0, 1.0]
    assert module.minimum_degrees == [3, 2, 1, 0]
    assert len(module.node_ranks) == 8
    assert module.map_rank((1, 1), (1, 3)) == 1
    assert module.rectangle_rank((1, 1), (1, 3)) == 1


def _assert_cycle_atlas(module):
    atlas = module.class_atlas((1, 1), [(0, 1)])
    assert atlas["base"] == (1, 1)
    assert atlas["base_class"] == [{"basis_index": 0, "coefficient": 1}]

    family = module.circular_family((1, 1), [(0, 1)])
    assert family["base"] == (1, 1)
    assert any(
        entry["status"] == "success" and entry["coordinate"] is not None
        for entry in family["entries"]
    )
    assert all(
        entry["coordinate"] is None or entry["status"] == "success"
        for entry in family["entries"]
    )


def _assert_cycle_artifact(module):
    module.record_rectangle((1, 1), (1, 3))
    module.record_class_atlas((1, 1), [(0, 1)])
    family = module.record_circular_family((1, 1), [(0, 1)])
    artifact = module.artifact
    assert artifact.startswith(b"HOLOSBP\0")

    loaded = load_bipersistence_artifact(artifact)
    loaded.verify()
    assert loaded.summary["rectangles"] == 1
    assert loaded.summary["class_atlases"] == 1
    assert loaded.summary["circular_families"] == 1
    assert loaded.circular_families == [family]
    loaded.circular_families[0]["entries"].clear()
    assert loaded.circular_families == [family]
    assert loaded.node_ranks == module.node_ranks
    assert loaded.cover_maps == module.cover_maps
    assert loaded.bytes == artifact


def test_loaded_artifact_preserves_grid_and_modulus():
    module = degree_rips_bipersistence(
        4, _CYCLE, modulus=5, scales=[0.5, 1.0, 1.25], minimum_degrees=[2, 0]
    )
    data = module.artifact
    loaded = load_bipersistence_artifact(data)
    assert loaded.circular_families == []
    assert loaded.scales == [0.5, 1.0, 1.25]
    assert loaded.minimum_degrees == [2, 0]
    assert loaded.modulus == 5
    with pytest.raises(AttributeError):
        loaded.modulus = 7
    loaded.scales.clear()
    loaded.minimum_degrees.clear()
    assert loaded.scales == module.scales
    assert loaded.minimum_degrees == module.minimum_degrees
    assert loaded.bytes == data


def test_loaded_source_preserves_isolates_and_edges_above_the_grid():
    edges = _CYCLE + [(2, 0, 2.125), (1, 0, 1.0)]
    module = degree_rips_bipersistence(5, edges, scales=[1.0], minimum_degrees=[2, 0])
    data = module.artifact
    loaded = load_bipersistence_artifact(data)
    n, triplets = loaded.source
    assert n == 5
    assert triplets == sorted(_CYCLE + [(0, 2, 2.125)])
    triplets.clear()
    rebuilt = degree_rips_bipersistence(
        *loaded.source,
        modulus=loaded.modulus,
        scales=loaded.scales,
        minimum_degrees=loaded.minimum_degrees,
    )
    assert rebuilt.artifact == data


def test_reopen_for_new_queries_preserves_stored_claims():
    edges = _CYCLE + [(0, 4, 1.25), (4, 5, 1.5), (0, 2, 2.125)]
    module = degree_rips_bipersistence(
        7, edges, modulus=5, scales=[0.5, 1.0, 1.25, 1.5], minimum_degrees=[2, 0]
    )
    atlas = module.record_class_atlas((1, 0), [(0, 1)])
    family = module.record_circular_family((1, 0), [(0, 1)], tolerance=1e-9)
    saved = bytearray(module.artifact)

    reopened = reopen_bipersistence_artifact(saved)
    _assert_reopened_grid(module, reopened)
    region = [(0, 1), (1, 0), (1, 1), (2, 0)]
    assert reopened.region_rank(region) == module.region_rank(region) == 0
    assert reopened.artifact_summary["regions"] == 0
    assert reopened.artifact == saved

    reopened.record_region(reversed(region))
    reopened.record_region(region)
    updated = load_bipersistence_artifact(reopened.artifact)
    assert updated.regions == [{"grades": region, "rank": 0}]
    assert updated.source == (7, sorted(edges))
    assert updated.class_atlases == [atlas]
    assert updated.circular_families == [family]
    assert module.artifact == saved


def _assert_reopened_grid(module, reopened):
    assert reopened.modulus == module.modulus
    assert reopened.scales == module.scales
    assert reopened.minimum_degrees == module.minimum_degrees
    assert reopened.map((1, 1), (3, 1)) == module.map((1, 1), (3, 1))


def test_reopen_rejects_changed_digest():
    data = bytearray(degree_rips_bipersistence(4, _CYCLE).artifact)
    data[-1] ^= 1
    with pytest.raises(ValueError, match="digest"):
        reopen_bipersistence_artifact(data)


def test_reuse_class_terms():
    module = degree_rips_bipersistence(4, _CYCLE, scales=[1.0], minimum_degrees=[2, 0])
    atlas = module.record_class_atlas((0, 0), [(0, 1)])
    family = module.record_circular_family(atlas["base"], atlas["base_class"])
    assert family["base_class"] == atlas["base_class"]

    restriction = module.map((0, 0), (0, 1))
    image = restriction["columns"][0]["image"]
    assert module.class_atlas(restriction["lower"], image) == atlas
    stored = load_bipersistence_artifact(module.artifact).class_atlases[0]
    assert module.circular_family(stored["base"], stored["base_class"]) == family


@pytest.mark.parametrize(
    ("term", "message"),
    [
        ({"basis_index": 0}, "coefficient"),
        ({"coefficient": 1}, "basis_index"),
        ({"basis_index": 0.5, "coefficient": 1}, "basis index must be an integer"),
        ({"basis_index": 0, "coefficient": True}, "class coefficient must be an integer"),
    ],
)
def test_invalid_class_term_records(term, message):
    module = degree_rips_bipersistence(4, _CYCLE)
    with pytest.raises(ValueError, match=message):
        module.class_atlas((1, 1), [term])


def test_declared_grid_is_exact_and_checked():
    edges = _CYCLE + [(0, 2, 2.0), (1, 3, 2.0)]
    module = degree_rips_bipersistence(
        4,
        edges,
        scales=[1.0, 2.0],
        minimum_degrees=[2, 0],
    )

    assert module.scales == [1.0, 2.0]
    assert module.minimum_degrees == [2, 0]
    assert len(module.node_ranks) == 4
    module.record_rectangle((0, 0), (1, 1))
    region = [(0, 1), (1, 1), (1, 0)]
    assert module.region_rank(region) == 0
    module.record_region(region)
    loaded = load_bipersistence_artifact(module.artifact)
    loaded.verify()
    assert loaded.summary["nodes"] == 4
    assert loaded.summary["regions"] == 1
    assert loaded.regions[0]["grades"] == [(0, 1), (1, 0), (1, 1)]
