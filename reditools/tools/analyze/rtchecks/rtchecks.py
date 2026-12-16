"""Manage and execute a suites of checks and filters on RNA editing results."""
from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Generator, Iterable

from reditools.logger import Logger
from reditools.tools.analyze import rtchecks

if TYPE_CHECKING:
    import argparse

    from reditools.compiled_position import RTResult

all_checks = (
    rtchecks.CheckColumnEditFrequency,
    rtchecks.CheckColumnMinEdits,
    rtchecks.CheckMinReadDepth,
    rtchecks.CheckExclusions,
    rtchecks.CheckMaxEditingNucleotides,
    rtchecks.CheckTargetPositions,
    rtchecks.CheckVariants,
)

class RTChecks:
    """Manage and execute a suite of checks on RNA editing results.

    Parameters
    ----------
    options : argparse.Namespace
        Command-line options that determine which checks are enabled.
    """

    def __init__(self, options: argparse.Namespace) -> None:
        """Initialize RTChecks with enabled check instances.

        Parameters
        ----------
        options : argparse.Namespace
            Command-line options used to filter and configure checks.
        """
        self.check_list = [
            check(options) for check in all_checks if check.is_needed(options)
        ]

    def check(self, rtresult: RTResult) -> tuple | None:
        """Run all enabled checks against a set of base results.

        Parameters
        ----------
        rtresult : RTResult
            The REDItools analysis result for a position.

        Returns
        -------
        Optional[tuple]
            The result of the first failing check, or None if all checks pass.
        """
        generator = (_.run_check(rtresult) for _ in self.check_list)
        return next((_ for _ in generator if _ is not None), None)

    def filter(
        self,
        rtresults: Iterable[RTResult],
        logger: Callable,
    ) -> Generator[RTResult]:
        """Run check() on all elements of the provided iterable.

        Parameters
        ----------
        rtresults : Iterable[RTResult]
            RTResults to check.
        logger : Callable
            For writing messages when results fail QC checks.

        Yields
        ------
        RTResult
            Any RTresult that passes all checks.
        """
        for rtr in rtresults:
            msg = next(
                (_.run_check(rtr) for _ in self.check_list if _ is not None),
                None,
            )
            if msg is None:
                yield rtr
            else:
                logger(Logger.debug_level, *msg)
