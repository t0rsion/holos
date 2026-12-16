_CLASS_SOURCE_SCHEMA = "holos-persistent-class-source-v1"


def _class_result(raw):
    bars, records = raw
    return bars, [_class_record(record) for record in records]


def _class_record(record):
    (
        group_id,
        class_id,
        basis_index,
        birth,
        death,
        modulus,
        scale,
        terms,
        active_graph_digest,
        class_digest,
    ) = record
    return {
        "group_id": group_id,
        "id": class_id,
        "basis_index": basis_index,
        "birth": birth,
        "death": death,
        "essential": death is None,
        "modulus": modulus,
        "scale": scale,
        "terms": terms,
        "provenance": {
            "schema": _CLASS_SOURCE_SCHEMA,
            "active_graph_digest": active_graph_digest,
            "class_digest": class_digest,
            "interval": (1, birth, death),
            "birth": birth,
            "death": death,
            "modulus": modulus,
            "scale": scale,
        },
    }
