"""Test cases for REDItools class."""
from __future__ import annotations

import unittest
from pathlib import Path
from test.sam_gen import SAM, Genome, Sequence, ntf

from reditools import reditools
from reditools.alignment_manager import AlignmentManager
from reditools.compiled_position import CompiledPosition
from reditools.constants import comp_map
from reditools.region import Region


class TestREDItools(unittest.TestCase):
    """Test cases for REDItools class."""

    def setUp(self) -> None:
        """Pre-flight setup."""
        self.rtools = reditools.REDItools()

        self.bam_file = ntf(suffix=".bam")
        self.fa_file = ntf(suffix=".fa")

        self.sam_obj = SAM()
        self.sam_obj.add_contig("chr1", length=10)
        self.sam_obj.add_read("chr1", Sequence(self.sam_obj.genome["chr1"], 0))

        self.sam_obj.genome.save_to_fasta(self.fa_file)
        self.sam_obj.save_to_sam(self.bam_file, self.fa_file)

        self.rtam = AlignmentManager()
        self.rtam.add_file(self.bam_file)

        self.cp = CompiledPosition(ref="A", position=1, contig="chr1")
        self.cp.add_base("read1", 30, "-", "A")
        self.cp.add_base("read2", 30, "-", "A")
        self.cp.add_base("read3", 30, "-", "A")
        self.cp.add_base("read4", 30, "-", "T")
        self.cp.add_base("read5", 30, "+", "G")
        self.cp.add_base("read6", 30, "+", "G")

    def tearDown(self) -> None:
        """Post-checks cleanup."""
        Path(self.bam_file).unlink()
        Path(f"{self.bam_file}.bai").unlink()
        Path(self.fa_file).unlink()
        Path(f"{self.fa_file}.fai").unlink()

    def test_process_bases(self) -> None:
        """Check _process_bases() function."""
        rtresult = self.rtools._process_bases(self.cp)[0]
        self.assertEqual(rtresult.reference, "A")
        self.assertEqual(rtresult.strand, "*")
        self.assertEqual(rtresult.variants, ["G", "T"])

    def test_strand_filter(self) -> None:
        """Check strand modes."""
        self.rtools.strand = reditools.FORWARD_STRAND_MODE
        self.rtools.strand_confidence_threshold = 0.5
        rtresult = self.rtools._process_bases(self.cp)[0]
        self.assertEqual(rtresult.strand, "-")
        self.assertEqual(rtresult.reference, "A")
        self.assertEqual(rtresult.variants, ["T"])

    def test_strand_correction(self) -> None:
        """Check strand correction mode."""
        self.rtools.strand = reditools.FORWARD_STRAND_MODE
        self.rtools.strand_confidence_threshold = 0.5
        self.rtools.use_strand_correction()
        rtresult = self.rtools._process_bases(self.cp)[0]
        self.assertEqual(rtresult.strand, "-")
        self.assertEqual(rtresult.reference, "T")
        self.assertEqual(rtresult.variants, ["A"])

    def test_add_reference(self) -> None:
        """Check using MD tags and FASTA files as references."""
        rtresult = next(
            self.rtools.analyze(
                self.rtam,
                Region.from_string("chr1", self.bam_file),
            ),
        )
        self.assertEqual(rtresult.reference, self.sam_obj.genome["chr1"][0])

        new_genome = Genome()
        new_genome.add_contig(
            "chr1",
            sequence="".join(
                comp_map[_] for _ in self.sam_obj.genome["chr1"]
            ),
        )
        new_genome.save_to_fasta(self.fa_file)

        rtresult = next(
            self.rtools.analyze(
                self.rtam,
                Region.from_string("chr1", self.bam_file),
            ),
        )
        self.assertEqual(rtresult.reference, self.sam_obj.genome["chr1"][0])

    def test_analyze(self) -> None:
        """Check the analyze function."""
        rtresults = list(self.rtools.analyze(
            self.rtam,
            Region.from_string("chr1:3-7", self.bam_file),
        ))
        self.assertEqual(len(rtresults), 5)

        rtresults = list(self.rtools.analyze(
            self.rtam,
            Region.from_string("chr1:8-20", self.bam_file),
        ))
        self.assertEqual(len(rtresults), 3)

    def test_noise_threshold(self) -> None:
        """Check noise threshold feature."""
        self.rtools.noise_threshold = 0.1
        self.assertEqual(
            self.rtools._process_bases(self.cp)[0].variants,
            ["G", "T"],
        )
        self.rtools.noise_threshold = 0.3
        self.assertEqual(
            self.rtools._process_bases(self.cp)[0].variants,
            ["G"],
        )
        self.rtools.noise_threshold = 0.5
        self.assertEqual(
            self.rtools._process_bases(self.cp)[0].variants,
            [],
        )
