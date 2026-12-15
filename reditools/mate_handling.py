"""Class to store compiled information for a specific genomic position."""
from __future__ import annotations

from collections import Counter
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from reditools.compiled_position import CompiledPosition

def find_overlapping_mates(cp: CompiledPosition) -> list[int] | None:
    """Find mates that overlap and list those that should be removed.

    Parameters
    ----------
    cp : CompiledPosition
        CompiledPosition to search for mates within.

    Returns
    -------
    list[int]
        List if indices for reads/mates that should be removed.
    """
    if len(set(cp.qnames)) == len(cp.qnames):
        return None
    drop_list, undecided_list = _basic_mate_tie_breaker(
        _find_mates(cp.qnames),
        cp.bases,
        cp.qualities,
        cp.ref,
    )

    if undecided_list:
        most_common_edit = _most_common_base(
            cp.bases,
            undecided_list,
            drop_list,
            cp.ref,
        )
        if most_common_edit is None:
            for mates in undecided_list:
                drop_list.extend(mates)
        else:
            drop_list.extend(_final_mate_tie_breaker(
                undecided_list,
                cp.bases,
                most_common_edit,
            ))

    if drop_list:
        drop_list.sort(reverse=True)
        return drop_list

    return None

def _adjusted_base_counts(
    bases: list[str],
    undecided_list: list[list[int]],
    drop_list: list[int],
    ref_base: str,
) -> Counter:
        base_counts = Counter(bases)
        base_counts.pop(ref_base, None)
        for first_idx, second_idx in undecided_list:
            base_counts[bases[first_idx]] -= 1
            base_counts[bases[second_idx]] -= 1
        for idx in drop_list:
            if bases[idx] != ref_base:
                base_counts[bases[idx]] -= 1
        return base_counts

def _most_common_base(
    bases: list[str],
    undecided_list: list[list[int]],
    drop_list: list[int],
    ref_base: str,
) -> str | None:
    counter = _adjusted_base_counts(
        bases,
        undecided_list,
        drop_list,
        ref_base,
    )
    top_count = 0
    top_base = None
    tie = False
    for base, count in counter.items():
        if count > top_count:
            top_count, top_base, tie = count, base, False
        elif count > 0 and count == top_count:
            tie = True
    return None if tie else top_base

def _find_mates(read_names: list[str]) -> list[list[int]]:
    seen: dict[str, int] = {}
    mates: dict[str, list[int]] = {}
    for idx, qname in enumerate(read_names):
        mate_idx = seen.get(qname)
        if mate_idx is None:
            seen[qname] = idx
        elif qname in mates:
            mates[qname].append(idx)
        else:
            mates[qname] = [mate_idx, idx]
    return list(mates.values())

def _basic_mate_tie_breaker(
    mates: list[list[int]],
    bases: list[str],
    phreds: list[int],
    ref_base: str,
) -> tuple[list[int], list[list[int]]]:
    drop_list = []
    undecided_list = []
    for mate_list in mates:
        if len(mate_list) != 2:  # noqa: PLR2004
            continue
        first_idx, second_idx = mate_list
        if phreds[first_idx] != phreds[second_idx]:  # noqa: WPS504
            if phreds[first_idx] > phreds[second_idx]:
                drop_list.append(second_idx)
            else:
                drop_list.append(first_idx)
        elif (
            bases[first_idx] == bases[second_idx]
            or bases[first_idx] == ref_base
        ):
            drop_list.append(second_idx)
        elif bases[second_idx] == ref_base:
            drop_list.append(first_idx)
        else:
            undecided_list.append(mate_list)
    return drop_list, undecided_list

def _final_mate_tie_breaker(
    undecided_list: list[list[int]],
    bases: list[str],
    most_common_edit: str,
) -> list[int]:
    drop_list = []
    for first_idx, second_idx in undecided_list:
        first_matches = bases[first_idx] == most_common_edit
        second_matches = bases[second_idx] == most_common_edit
        if first_matches == second_matches:
            drop_list.append(first_idx)
            drop_list.append(second_idx)
        else:
            drop_list.append(second_idx if first_matches else first_idx)
    return drop_list


