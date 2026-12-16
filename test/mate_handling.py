"""Test cases for CompiledPosition class."""
from __future__ import annotations

import unittest

from reditools.compiled_position import CompiledPosition
from reditools.mate_handling import find_overlapping_mates


class TestMateHandling(unittest.TestCase):
    """Test cases for overlapping mates."""

    def setUp(self) -> None:
        """Pre-flight setup."""
        self.cp = CompiledPosition(ref="C", contig="chr1", position=100)

    def test_overlap_same_phred_same_base(self) -> None:
        """Check that identical mates are reported once."""
        self._add_pair("r1", (30, "C"), (30, "C"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [1])

    def test_overlap_higher_phred(self) -> None:
        """Check that high phred value is reported."""
        self._add_pair("r1", (30, "C"), (50, "C"))
        self._add_pair("r2", (50, "C"), (30, "C"))
        self._add_pair("r3", (50, "A"), (30, "G"))
        self._add_pair("r4", (30, "A"), (50, "G"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [0, 3, 5, 6])

    def test_overlap_matches_reference(self) -> None:
        """Check that the read matching the reference is reported."""
        self._add_pair("r2", (30, "C"), (30, "G"))
        self._add_pair("r3", (30, "G"), (30, "C"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [1, 2])

    def test_overlap_most_common_non_reference(self) -> None:
        """Check that read matching most common non-reference is reported."""
        self.cp.add_base("r1", 30, "+", "G")
        self.cp.add_base("r2", 30, "+", "G")
        self.cp.add_base("r3", 30, "+", "A")
        self._add_pair("r4", (30, "A"), (30, "G"))
        self._add_pair("r5", (30, "G"), (30, "A"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [3, 6])

    def test_ignore_unresolved_pairs(self) -> None:
        """Check reads not matching most common edit are discarded."""
        self.cp.add_base("r1", 30, "+", "G")
        self.cp.add_base("r2", 30, "+", "G")
        self.cp.add_base("r3", 30, "+", "A")
        self._add_pair("r4", (30, "A"), (30, "T"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [3, 4])

    def test_ignore_unresolved_no_other_reads(self) -> None:
        """Check that unresolved reads are discarded without other reads."""
        self._add_pair("r1", (30, "A"), (30, "T"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [0, 1])

    def test_ignore_unresolved_on_tie(self) -> None:
        """Check unresolved reads discarded no top edit."""
        self.cp.add_base("r1", 30, "+", "A")
        self.cp.add_base("r2", 30, "+", "G")
        self._add_pair("r3", (30, "A"), (30, "G"))
        drop_list = self._filter()
        self.assertEqual(sorted(drop_list), [2, 3])

    def _add_pair(
        self,
        name: str,
        mate1: tuple[int, str],
        mate2: tuple[int, str],
    ) -> None:
        self.cp.add_base(name, mate1[0], "+", mate1[1])
        self.cp.add_base(name, mate2[0], "+", mate2[1])

    def _filter(self) -> list[int]:
        drop_list = find_overlapping_mates(self.cp)
        if drop_list is None:
            return []
        return sorted(drop_list)
