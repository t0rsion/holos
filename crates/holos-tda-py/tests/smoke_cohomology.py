"""Smoke tests for fixed-scale cohomology."""

import holos_tda

from smoke_utils import octahedron_boundary


def run():
    # The octahedron boundary is an H2 sphere.
    octahedron = octahedron_boundary()
    _check_fixed_cohomology(octahedron)
    _check_invalid_integer_options(octahedron)
    try:
        import numpy as np
    except ImportError:
        return
    _check_fixed_cohomology(octahedron, integer=np.int64)


def _check_fixed_cohomology(octahedron, integer=int):
    n, dimension, modulus = integer(6), integer(2), integer(5)
    cohomology = holos_tda.cohomology_space(
        n, octahedron, dimension=dimension, scale=2.0, modulus=modulus
    )
    assert cohomology["rank"] == 1
    assert type(cohomology["dimension"]) is int and cohomology["dimension"] == 2
    assert type(cohomology["modulus"]) is int and cohomology["modulus"] == 5
    assert len(cohomology["basis"][0]["terms"]) > 0
    identity = holos_tda.cohomology_relation(
        n, octahedron, octahedron, dimension=dimension, scale=2.0, modulus=modulus
    )
    _check_identity(identity, cohomology["basis"][0]["id"])


def _check_identity(identity, class_id):
    assert identity["isomorphism"] and identity["relation_rank"] == 1
    assert identity["old_rank"] == identity["new_rank"] == 1
    assert identity["old_image_rank"] == identity["new_image_rank"] == 1
    assert identity["old_kernel_rank"] == identity["new_kernel_rank"] == 0
    terms = [(class_id, 1)]
    assert identity["basis"] == [{"old": terms, "new": terms}]


def _check_invalid_integer_options(octahedron):
    calls = (
        (holos_tda.cohomology_space, {"triplets": octahedron}),
        (
            holos_tda.cohomology_relation,
            {"old_triplets": octahedron, "new_triplets": octahedron},
        ),
    )
    defaults = {"n": 6, "dimension": 2, "scale": 2.0, "modulus": 5}
    invalid_options = (
        ("n", 6.5),
        ("dimension", 2.5),
        ("modulus", 5.5),
        ("dimension", True),
    )
    for function, triplets in calls:
        for field, invalid in invalid_options:
            options = {**defaults, field: invalid}
            try:
                function(**triplets, **options)
            except ValueError as error:
                assert f"{field} must be an integer" in str(error), error
            else:
                raise AssertionError(
                    f"{function.__name__} accepted {field}={invalid!r}"
                )
