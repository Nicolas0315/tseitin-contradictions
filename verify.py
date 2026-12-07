"""Exhaustively verify the search algorithm and binary-rank formula on small graphs."""

from itertools import combinations


def parity(bits: int) -> int:
    return bits.bit_count() % 2


def connected(vertex_count: int, edges: tuple[int, ...]) -> bool:
    reached = 1
    while True:
        expanded = reached
        for endpoints in edges:
            if endpoints & reached:
                expanded |= endpoints
        if expanded == reached:
            return reached == (1 << vertex_count) - 1
        reached = expanded


def vertex_syndromes(vertex_count: int, edges: tuple[int, ...]) -> list[int]:
    incident = [
        sum(1 << edge for edge, endpoints in enumerate(edges) if endpoints & (1 << v))
        for v in range(vertex_count)
    ]
    return [
        sum(parity(assignment & mask) << v for v, mask in enumerate(incident))
        for assignment in range(1 << len(edges))
    ]


def find_violation(
    vertex_count: int, edges: tuple[int, ...], charge: int, assignment: int
) -> tuple[int, int]:
    """Return the violating vertex and the number of cut parity queries."""
    candidates = list(range(vertex_count))
    queries = 0
    while len(candidates) > 1:
        middle = len(candidates) // 2
        left = sum(1 << v for v in candidates[:middle])
        cut = sum(
            1 << edge
            for edge, endpoints in enumerate(edges)
            if parity(endpoints & left)
        )
        left_violation_parity = parity(charge & left) ^ parity(assignment & cut)
        candidates = candidates[:middle] if left_violation_parity else candidates[middle:]
        queries += 1
    return candidates[0], queries


def gf2_rank(vectors: list[int]) -> int:
    basis: dict[int, int] = {}
    for vector in vectors:
        while vector:
            pivot = vector.bit_length()
            if pivot not in basis:
                basis[pivot] = vector
                break
            vector ^= basis[pivot]
    return len(basis)


def check_matrix(
    subset: int,
    charge: int,
    left_columns: list[int],
    right_columns: list[int],
    left_assignments: list[int],
    right_assignments: list[int],
    syndromes: list[int],
) -> None:
    target = charge & subset
    columns = left_columns + right_columns
    total_rank = gf2_rank(columns)
    predicted = 0
    if gf2_rank(columns + [target]) == total_rank:
        intersection_dim = gf2_rank(left_columns) + gf2_rank(right_columns) - total_rank
        predicted = 1 << intersection_dim

    # Construct each row from global syndromes of actual assignments.
    rows = [
        sum(
            1 << j
            for j, right in enumerate(right_assignments)
            if syndromes[left | right] & subset == target
        )
        for left in left_assignments
    ]
    supports = set(rows) - {0}
    used = 0
    for support in supports:
        assert not (used & support), "Distinct nonempty row supports overlap"
        used |= support
    # Each disjoint support class gives one rectangle and one identity-submatrix entry.
    assert len(supports) == predicted, "Rectangle partition count disagrees with prediction"
    assert gf2_rank(rows) == predicted, "Matrix rank disagrees with prediction"


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run without Python optimization so assertions remain enabled.")

    graph_count = search_count = matrix_count = 0
    for vertex_count in range(2, 5):
        possible_edges = [
            (1 << u) | (1 << v) for u, v in combinations(range(vertex_count), 2)
        ]
        vertex_masks = range(1 << vertex_count)
        odd_charges = [charge for charge in vertex_masks if parity(charge)]
        for graph_mask in range(1 << len(possible_edges)):
            edges = tuple(
                endpoints
                for i, endpoints in enumerate(possible_edges)
                if graph_mask & (1 << i)
            )
            if not connected(vertex_count, edges):
                continue
            graph_count += 1
            syndromes = vertex_syndromes(vertex_count, edges)
            assignments = range(1 << len(edges))

            for charge in odd_charges:
                for assignment, syndrome in enumerate(syndromes):
                    residual = charge ^ syndrome
                    assert parity(residual) == 1, "Expected odd global violation parity"
                    vertex, queries = find_violation(vertex_count, edges, charge, assignment)
                    assert residual & (1 << vertex), "Returned vertex satisfies its constraint"
                    assert queries <= (vertex_count - 1).bit_length(), "Too many queries"
                    search_count += 1

            for split in assignments:
                left_assignments = [x for x in assignments if x & split == x]
                right_assignments = [x for x in assignments if x & split == 0]
                for subset in vertex_masks:
                    left_columns = []
                    right_columns = []
                    for i, endpoints in enumerate(edges):
                        columns = left_columns if split & (1 << i) else right_columns
                        columns.append(endpoints & subset)
                    for charge in odd_charges:
                        check_matrix(
                            subset, charge, left_columns, right_columns,
                            left_assignments, right_assignments, syndromes,
                        )
                        matrix_count += 1

    print(f"Verified {graph_count} graphs, {search_count:,} searches, and {matrix_count:,} matrices.")


if __name__ == "__main__":
    main()
