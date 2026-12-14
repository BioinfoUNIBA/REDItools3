"""Class to store compiled information for a specific genomic position."""
from __future__ import annotations

from dataclasses import dataclass, field
from collections import Counter
from itertools import compress
from reditools.constants import bases as base_order
from reditools.constants import (
    comp_map,
    empty_field,
    forward_strand_number,
    forward_strand_symbol,
    reverse_strand_number,
    reverse_strand_symbol,
    undetermined_strand_number,
    undetermined_strand_symbol,
)


class ReadNameError(Exception):
    """More than 2 reads have the same name."""

    def __init__(self, read_name: str) -> None:
        self.message = f"More than two reads have the same name: {read_name}."
        super().__init__(self.message)

def _calc_edit_ratio(counter: dict[str, int], ref: str) -> float:
    """
    Caclulate the edit ratio.

    Parameters
    ----------
    counter : dict[str, int]
        Base counts
    ref : str
        Base from genomic reference

    Returns
    -------
    float
        Edit ratio, or zero if no edits detected.
    """
    max_edits = 0
    for base, count in counter.items():
        if base != ref and count > max_edits:
            max_edits = count
    try:
        return max_edits  / (counter[ref] + max_edits)
    except ZeroDivisionError:
        return 0

def _most_common_base(counter: Counter) -> str | None:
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
        first_phred = phreds[first_idx]
        second_phred = phreds[second_idx]
        if first_phred != second_phred:
            if first_phred > second_phred:
                drop_list.append(second_idx)
            else:
                drop_list.append(first_idx)
            continue
        first_base = bases[first_idx]
        second_base = bases[second_idx]
        if first_base == second_base or first_base == ref_base:
            drop_list.append(second_idx)
        elif second_base == ref_base:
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
        if first_matches != second_matches:
            drop_list.append(second_idx if first_matches else first_idx)
        else:
            drop_list.append(first_idx)
            drop_list.append(second_idx)
    return drop_list


def _remove_overlapping_mates(
    qnames: list[str],
    bases: list[str],
    phreds: list[int],
    strands: list[str],
    ref_base: str,
) -> None:
    if len(set(qnames)) == len(qnames):
        return
    drop_list, undecided_list = _basic_mate_tie_breaker(
        _find_mates(qnames),
        bases,
        phreds,
        ref_base,
    )

    if undecided_list:
        base_counts = Counter(bases)
        base_counts.pop(ref_base, None)
        for first_idx, second_idx in undecided_list:
            base_counts[bases[first_idx]] -= 1
            base_counts[bases[second_idx]] -= 1
        for idx in drop_list:
            if bases[idx] != ref_base:
                base_counts[bases[idx]] -= 1
        most_common_edit = _most_common_base(base_counts)
        if most_common_edit is None:
            for mates in undecided_list:
                drop_list.extend(mates)
        else:
            drop_list.extend(_final_mate_tie_breaker(
                undecided_list,
                bases,
                most_common_edit,
            ))

    if not drop_list:
        return
    drop_list.sort(reverse=True)
    for idx in drop_list:
        del phreds[idx]
        del strands[idx]
        del bases[idx]
        del qnames[idx]

def _strand_from_string(strand_value: str) -> str:
    """
    Get the strand symbol from string input.

    Depending on the parameters used from the analyze tool, the strand may
    be represented as a number ("0", "1", or "2") or as a string
    ("+", "-", "*"). This function converts the former to the latter, or just
    reports the number if that was used instead.

    Parameters
    ----------
    strand_value : str
        Value from the Strand column in analyze output

    Returns
    -------
    str
        Strand number (as a string)
    """
    if strand_value == forward_strand_number:
        return forward_strand_symbol
    if strand_value == reverse_strand_number:
        return reverse_strand_symbol
    if strand_value == undetermined_strand_number:
        return undetermined_strand_symbol
    return strand_value

@dataclass
class CompiledPosition:
    """Class to store compiled information for a specific genomic position.

    Attributes
    ----------
    ref : str
        The reference nucleotide at this position.
    position : int
        The genomic position (0-based).
    contig : str
        The name of the contig/chromosome.
    qualities : list[int]
        List of Phred quality scores for each base at this position.
    strands : list[str]
        List of strand orientations ('+', '-', or '*') for each base.
    bases : list[str]
        List of nucleotides observed at this position.
    qnames : list[str]
        Read names.
    """

    ref: str
    position: int
    contig: str
    qualities: list[int] = field(default_factory=list)
    strands: list[str] = field(default_factory=list)
    bases: list[str] = field(default_factory=list)
    qnames: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        """Return the number of bases at this position.

        Returns
        -------
        int
            Number of bases.
        """
        return len(self.bases)

    def add_base(
        self,
        qname: str,
        quality: int,
        strand: str,
        base: str,
    ) -> None:
        """Add a base observation to this position.

        Parameters
        ----------
        qname : str
            Read name
        quality : int
            Phred quality score of the base.
        strand : str
            Strand orientation of the read containing the base
            ('+', '-', or '*').
        base : str
            The observed nucleotide.
        """
        self.qnames.append(qname)
        self.bases.append(base)
        self.strands.append(strand)
        self.qualities.append(quality)

    def calculate_strand(self, threshold: float = 0) -> str:
        """Calculate the consensus strand based on observations.

        Parameters
        ----------
        threshold : float, default 0
            The fraction of observations required to assign a strand.

        Returns
        -------
        str
            The calculated strand ('+', '-', or '*').
        """
        pos_count = 0
        neg_count = 0
        for strand in self.strands:
            if strand == forward_strand_symbol:
                pos_count += 1
            elif strand == reverse_strand_symbol:
                neg_count += 1
        if pos_count == neg_count:
            return undetermined_strand_symbol
        if pos_count / (pos_count + neg_count) >= threshold:
            return forward_strand_symbol
        if neg_count / (pos_count + neg_count) >= threshold:
            return reverse_strand_symbol
        return undetermined_strand_symbol

    def split_by_strand(self) -> tuple[CompiledPosition, ...]:
        """Split the CompiledPosition into new objects for each strand.

        Returns
        -------
        tuple[CompiledPosition]
            CompiledPositions for each strand.

        """
        strands = self.strands
        if not strands:
            return ()

        if strands.count(strands[0]) == len(strands):
            return (self,)

        idx_by_strand: dict[str, list[int]] = {
            "+": [],
            "-": [],
            "*": [],
        }
        for idx in range(len(self.bases)):  # noqa: WPS518
            idx_by_strand[self.strands[idx]].append(idx)

        return tuple(
            CompiledPosition(
                self.ref,
                self.position,
                self.contig,
                [self.qualities[_] for _ in strand_sublist],
                [self.strands[_] for _ in strand_sublist],
                [self.bases[_] for _ in strand_sublist],
                [self.qnames[_] for _ in strand_sublist],
            )
            for strand_sublist in idx_by_strand.values()
            if len(strand_sublist) > 0
        )

    def complement(self) -> None:
        """Replace all bases and the reference with their complements."""
        self.bases = [comp_map[base] for base in self.bases]
        self.ref = comp_map[self.ref]

    def filter(self, strand: str) -> None:
        """Remove double counts for overlapping mates and filter by strand.

        Parameters
        ----------
        strand : str
            Strand to filter by (or "*" if not filtering)
        """
        _remove_overlapping_mates(
            self.qnames,
            self.bases,
            self.qualities,
            self.strands,
            self.ref,
        )

        if strand == undetermined_strand_symbol:
            return
        mask = [_ == strand for _ in self.strands]
        self.qualities = list(compress(self.qualities, mask))
        self.strands = list(compress(self.strands, mask))
        self.bases = list(compress(self.bases, mask))
        self.qnames = list(compress(self.qnames, mask))

    def _handle_mate_overlap(
        self,
        mate1_idx: int,
        mate2_idx: int,
    ) -> int | None:
        if self.qualities[mate1_idx] != self.qualities[mate2_idx]:
            return max(
                (mate1_idx, mate2_idx),
                key=lambda _: self.qualities[_],
            )
        if self.bases[mate1_idx] == self.bases[mate2_idx] or \
                self.bases[mate1_idx] == self.ref:
            return mate1_idx
        if self.bases[mate2_idx] == self.ref:
            return mate2_idx
        return None


@dataclass(slots=True)
class RTResult:
    """Class to represent the results of REDItools analysis at a position.

    Attributes
    ----------
    cp : CompiledPosition
        The compiled position data.
    strand : str
        The strand assigned to this position.
    reference : str
        The reference nucleotide.
    position : int
        The genomic position.
    contig : str
        The contig name.
    counter : dict
        A dictionary counting occurrences of each nucleotide.
    variants : list
        A list of observed alternate bases ('A', 'C', 'G', and/or 'T').
    """

    strand: str
    reference: str
    position: int
    contig: str
    base_counts: dict[str, int]
    variants: list[str]
    depth: int
    edit_ratio: float
    mean_quality: float
    dna: RTResult | None = None

    def complement(self) -> None:
        """Compute base complement.

        Updates the reference, variants, and base_counts properties.
        """
        self.reference = comp_map[self.reference]
        self.base_counts = {
            base: self.base_counts[comp_map[base]]
            for base in self.base_counts
        }
        self.variants = [comp_map[_] for _ in self.variants]

    def output_list(self, strand_as_numbers: bool = False) -> list[str]:
        """Generate list for Analayze tool output.

        Parameters
        ----------
        strand_as_numbers : bool
            If True, uses numbers for the Strand field. Otherwise uses symbols.

        Returns
        -------
        list[str]
            Output fields for the Analyze tool.
        """
        if strand_as_numbers:
            if self.strand == reverse_strand_symbol:
                strand = reverse_strand_number
            elif self.strand == forward_strand_symbol:
                strand = forward_strand_number
            else:
                strand = undetermined_strand_number
        else:
            strand = self.strand
        if self.variants:
            variants = " ".join([
                f"{self.reference}{_}" for _ in self.variants
            ])
        else:
            variants = empty_field
        output_list = [
            self.contig,
            str(self.position + 1),
            self.reference,
            strand,
            str(self.depth),
            f"{self.mean_quality:.2f}",
            str(list(self.base_counts.values())),
            variants,
            f"{self.edit_ratio:.2f}",
        ]
        if self.dna is None:
            output_list.extend([empty_field for _ in range(5)])
        else:
            output_list.extend(self.dna.output_list()[4:9])
        return output_list

def rtresult_from_dict(src_dict: dict[str, str]) -> RTResult:
    """Create an RTResult object from a dictionary.

    This will NOT fill in annotation column values.

    Parameters
    ----------
    src_dict : dict[str, str]
        Dictionary data from a REDItools analyze file.

    Returns
    -------
    RTResult
    """
    strand = _strand_from_string(src_dict["Strand"])
    if "Coverage" in src_dict:
        depth = src_dict["Coverage"]  # noqa: WPS529
    else:
        depth = src_dict["Coverage-q30"]
    counter = {
        base: int(count)
        for base, count in zip(
            base_order,
            src_dict["BaseCount[A,C,G,T]"][1:-1].split(", "),
        )
    }
    if src_dict["AllSubs"] == "-":
        variants = []
    else:
        variants=[_[1] for _ in src_dict["AllSubs"].split(" ")]
    return RTResult(
        strand=strand,
        reference=src_dict["Reference"],
        position=int(src_dict["Position"]) - 1,
        contig=src_dict["Region"],
        base_counts=counter,
        variants=variants,
        depth=int(depth),
        edit_ratio=float(src_dict["Frequency"]),
        mean_quality=float(src_dict["MeanQ"]),
    )


def rtresult_from_compiled_position(
    cp: CompiledPosition,
    strand: str,
    noise_threshold: float = 0,
) -> RTResult:
    """Initialize RTResult.

    Parameters
    ----------
    compiled_position : CompiledPosition
        The compiled position data.
    strand : str
        The strand assigned to this position.
    noise_threshold : float
        Noise threshold for populating variants list.
    """
    counter = dict.fromkeys(base_order, 0)
    for base in cp.bases:
        counter[base] += 1

    edit_ratio = _calc_edit_ratio(counter, cp.ref)

    mean_quality = (
        sum(cp.qualities) / len(cp)
        if len(cp) else 0
    )

    ref_reads = counter[cp.ref]
    variants = [
        _ for _ in sorted(
            base_order,
            key=counter.__getitem__,
            reverse=True,
        )
        if counter[_] and \
            counter[_] / (counter[_] + ref_reads) > noise_threshold and \
            _ != cp.ref
    ]

    return RTResult(
        strand=strand,
        reference=cp.ref,
        position=cp.position,
        contig=cp.contig,
        base_counts=counter,
        variants=variants,
        depth=len(cp),
        edit_ratio=edit_ratio,
        mean_quality=mean_quality,
    )

