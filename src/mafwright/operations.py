"""Streaming transformations: each takes blocks and yields blocks.

``stats`` is an optional Counter that collects what happened, for reporting.
"""

from __future__ import annotations

from bisect import bisect_left
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, replace

from .bed import Interval, IntervalIndex
from .blocks import GAP, Block, Row, column_of_base
from .metrics import Encoded, mean_gap_fraction, pairwise_identity, reference_identities


# --- select -----------------------------------------------------------------

def reference_columns(row: Row, start: int, end: int) -> tuple[int, int]:
    """Columns covering bases ``start:end`` (the row's strand) of a row.

    Insertions relative to the row belong to the base before them, and those at
    the very start of a block to its first base, so that adjacent intervals
    partition the columns of a block.
    """
    first = 0 if start <= row.start else column_of_base(row.text, start - row.start)
    if end >= row.end:
        return first, len(row.text)
    return first, column_of_base(row.text, end - row.start)


def widen(intervals: Iterable[Interval], left: int, right: int) -> list[Interval]:
    """Add flanks on the plus strand."""
    return [iv._replace(start=max(0, iv.start - left), end=iv.end + right) for iv in intervals]


def select_blocks(
    blocks: Iterable[Block],
    intervals: Iterable[Interval],
    left: int = 0,
    right: int = 0,
    stats: Counter | None = None,
    stranded: bool = False,
) -> Iterator[Block]:
    """Extract the parts of blocks that overlap intervals on the reference.

    With ``stranded``, the reference is written on the strand of the interval.
    Flanks always refer to the plus strand.
    """
    stats = Counter() if stats is None else stats
    widened = widen(intervals, left, right)
    index = IntervalIndex(widened)
    matched: set[int] = set()
    stats["intervals"] = len(widened)
    for block in blocks:
        ref = block.reference
        for order, start, end in index.overlapping(ref.src, *ref.plus_interval()):
            first, last = reference_columns(ref, *ref.to_strand(start, end))
            part = block.sliced(first, last)
            if part is not None:
                strand = widened[order].strand
                if stranded and strand in ("+", "-") and part.reference.strand != strand:
                    part = part.reverse_complement()
                matched.add(order)
                stats["matched"] = len(matched)
                yield part


# --- filter -----------------------------------------------------------------

@dataclass(frozen=True)
class FilterCriteria:
    max_gaps: float = 0.25
    min_similarity: float = 0.5
    max_similarity: float = 1.0
    min_length: int = 40
    min_seqs: int = 3

    def accepts(self, block: Block) -> bool:
        """Every row must lie within the similarity bounds, not just the mean."""
        return (
            len(block.rows) >= self.min_seqs
            and block.columns >= self.min_length
            and mean_gap_fraction(block) <= self.max_gaps
            and all(
                self.min_similarity <= identity <= self.max_similarity
                for identity in reference_identities(block)
            )
        )


def filter_blocks(
    blocks: Iterable[Block], criteria: FilterCriteria, stats: Counter | None = None
) -> Iterator[Block]:
    stats = Counter() if stats is None else stats
    for block in blocks:
        stats["read"] += 1
        if criteria.accepts(block):
            stats["kept"] += 1
            yield block


# --- species ----------------------------------------------------------------

@dataclass(frozen=True)
class SpeciesOptions:
    """Names are species (``hg38``) or full sequence names (``hg38.chr1``)."""

    names: tuple[str, ...]
    exclude: bool = False
    require_all: bool = False
    reorder: bool = False  # rows in the order of names; the first is the reference
    min_seqs: int = 1

    def matches(self, row: Row) -> tuple[int, ...]:
        """Positions of all names that match a row, in order."""
        return tuple(i for i, name in enumerate(self.names) if name in (row.species, row.src))

    def rank(self, row: Row) -> int | None:
        """Position of the first name that matches a row."""
        matched = self.matches(row)
        return matched[0] if matched else None


def species_blocks(
    blocks: Iterable[Block],
    options: SpeciesOptions,
    stats: Counter | None = None,
    seen: set[str] | None = None,
) -> Iterator[Block]:
    """Keep, drop or reorder rows. Columns left without any base are removed.

    With ``reorder``, the first name becomes the reference: blocks without it are
    dropped and blocks with it on the minus strand are reverse-complemented.
    ``seen`` collects the names that matched any row.
    """
    stats = Counter() if stats is None else stats
    seen = set() if seen is None else seen
    for block in blocks:
        stats["read"] += 1
        matched = [options.matches(row) for row in block.rows]
        ranks = [m[0] if m else None for m in matched]
        found = {rank for m in matched for rank in m}
        seen.update(options.names[rank] for rank in found)
        if options.require_all and len(found) < len(options.names):
            continue
        if options.reorder and 0 not in found:
            continue
        kept = [i for i, rank in enumerate(ranks) if (rank is None) == options.exclude]
        if options.reorder:
            kept.sort(key=lambda i: ranks[i])
        if not kept or len(kept) < options.min_seqs:
            continue
        if kept != list(range(len(ranks))):
            stats["changed_reference"] += kept[0] != 0
            block = block.derived([block.rows[i] for i in kept]).without_gap_columns()
        if options.reorder and block.reference.strand == "-":
            block = block.reverse_complement()
        if block.reference.size:
            stats["kept"] += 1
            yield block


# --- dedup ------------------------------------------------------------------

KEEP_BEST, KEEP_FIRST, KEEP_NONE = "best", "first", "none"


def _copies_to_keep(block: Block, copies: list[int], keep: str) -> list[int]:
    """Which of several rows of one species stay. The reference always wins."""
    if keep == KEEP_NONE:
        return []
    if keep == KEEP_FIRST or copies[0] == 0:
        return copies[:1]
    ref = block.reference.text
    # max() returns the first of equally good copies
    return [max(copies, key=lambda i: pairwise_identity(ref, block.rows[i].text))]


def dedup_blocks(
    blocks: Iterable[Block],
    keep: str = KEEP_BEST,
    min_seqs: int = 1,
    stats: Counter | None = None,
) -> Iterator[Block]:
    """Reduce blocks to at most one row per species.

    ``best`` keeps the copy most similar to the reference, ``first`` the first one,
    and ``none`` drops all copies. With ``none``, blocks in which the species of the
    reference is duplicated are dropped. Columns left without any base are removed.
    """
    if keep not in (KEEP_BEST, KEEP_FIRST, KEEP_NONE):
        raise ValueError(f"unknown value for keep: {keep!r}")
    stats = Counter() if stats is None else stats
    for block in blocks:
        stats["read"] += 1
        species: dict[str, list[int]] = {}
        for i, row in enumerate(block.rows):
            species.setdefault(row.species, []).append(i)
        kept: list[int] = []
        for copies in species.values():
            kept += copies if len(copies) == 1 else _copies_to_keep(block, copies, keep)
        kept.sort()
        removed = len(block.rows) - len(kept)
        stats["affected"] += removed > 0
        if 0 not in kept or len(kept) < min_seqs:
            stats["dropped"] += 1
            continue
        if removed:
            block = block.derived([block.rows[i] for i in kept]).without_gap_columns()
            if not block.columns:
                stats["dropped"] += 1
                continue
            stats["removed"] += removed
        elif not block.columns:
            stats["dropped"] += 1
            continue
        stats["kept"] += 1
        yield block


# --- thin -------------------------------------------------------------------

@dataclass(frozen=True)
class ThinOptions:
    max_seqs: int = 6
    target_identity: float = 0.8
    max_identity: float = 0.99


def thin_rows(rows: list[Row], options: ThinOptions) -> list[int]:
    """Indices of the rows to keep, in order. The first row is always kept.

    First, rows that are more similar than ``max_identity`` to an earlier kept row
    are removed. Then rows are added one by one to the first one, each time the row
    that brings the pairwise identities of the selection closest to the target, by
    mean squared deviation. Of equally good rows, the first one is taken.
    """
    texts = [Encoded(row.text) for row in rows]
    candidates: list[int] = []
    for i, text in enumerate(texts):
        if i == 0 or all(
            texts[j].identity(text) <= options.max_identity for j in candidates
        ):
            candidates.append(i)
    if len(candidates) <= options.max_seqs:
        return candidates

    selected = [candidates.pop(0)]
    # Sum of squared deviations between each candidate and the selected rows. All
    # candidates add the same number of pairs, so the smallest sum is the best mean.
    costs = dict.fromkeys(candidates, 0.0)
    while len(selected) < options.max_seqs:
        latest = texts[selected[-1]]
        for i in costs:
            costs[i] += (latest.identity(texts[i]) - options.target_identity) ** 2
        best = min(costs, key=costs.__getitem__)
        del costs[best]
        selected.append(best)
    return sorted(selected)


def thin_blocks(
    blocks: Iterable[Block], options: ThinOptions, stats: Counter | None = None
) -> Iterator[Block]:
    """Reduce blocks to a limited number of rows of suitable similarity."""
    stats = Counter() if stats is None else stats
    for block in blocks:
        stats["read"] += 1
        kept = thin_rows(block.rows, options)
        removed = len(block.rows) - len(kept)
        if removed:
            block = block.derived([block.rows[i] for i in kept]).without_gap_columns()
            if not block.columns:
                stats["dropped"] += 1
                continue
            stats["thinned"] += 1
            stats["removed"] += removed
        elif not block.columns:
            stats["dropped"] += 1
            continue
        yield block


# --- window -----------------------------------------------------------------

def window_starts(columns: int, length: int, step: int) -> list[int]:
    """Window starts covering all columns; the last window is shifted to fit."""
    if columns <= length:
        return [0]
    starts = list(range(0, columns - length + 1, step))
    if starts[-1] + length < columns:
        starts.append(columns - length)
    return starts


def window_blocks(
    blocks: Iterable[Block], length: int, step: int, stats: Counter | None = None
) -> Iterator[Block]:
    """Cut blocks into overlapping windows of ``length`` columns.

    Windows in which the reference has no base are skipped.
    """
    if not 0 < step <= length:
        raise ValueError("step must be positive and not exceed the window length")
    stats = Counter() if stats is None else stats
    for block in blocks:
        stats["read"] += 1
        for start in window_starts(block.columns, length, step):
            window = block.sliced(start, start + length)
            if window is None:
                stats["skipped"] += 1
            else:
                stats["windows"] += 1
                yield window


# --- merge ------------------------------------------------------------------

@dataclass(frozen=True)
class MergeOptions:
    species_consensus: float = 0.75
    max_distance: int = 0
    max_length: int = 1000
    max_gaps: float = 0.5
    min_seqs: int = 2
    keep_reference: bool = True  # exempt the first row from max_gaps


def _distance(left: Row, right: Row) -> int:
    return right.start - left.end


def _joinable(left: Row, right: Row, max_distance: int) -> bool:
    return (
        left.src == right.src
        and left.strand == right.strand
        and 0 <= _distance(left, right) <= max_distance
    )


def _pair_rows(a: Block, b: Block, max_distance: int) -> list[tuple[Row, Row]]:
    """Match rows by name and position, never by their order in the block.

    The references always form the first pair. If a source occurs more than once,
    the closest copies are paired first. No row is used twice.
    """
    candidates = sorted(
        (_distance(left, right), i, j)
        for i, left in enumerate(a.rows[1:], 1)
        for j, right in enumerate(b.rows[1:], 1)
        if _joinable(left, right, max_distance)
    )
    partner = {0: 0}
    used = {0}
    for _, i, j in candidates:
        if i not in partner and j not in used:
            partner[i] = j
            used.add(j)
    return [(a.rows[i], b.rows[j]) for i, j in sorted(partner.items())]


_IS_GAP = bytes(char == ord(GAP) for char in range(256))


def _gap_columns(texts: list[str]) -> list[int]:
    """Columns in which every text has a gap."""
    if not texts or any(GAP not in text for text in texts):
        return []
    common = -1
    for text in texts:
        common &= int.from_bytes(text.encode("latin-1", "replace").translate(_IS_GAP), "little")
        if not common:
            return []
    flags = common.to_bytes(len(texts[0]), "little")
    columns, i = [], flags.find(1)
    while i != -1:
        columns.append(i)
        i = flags.find(1, i + 1)
    return columns


def _empty_columns(rows: list[Row]) -> list[int]:
    return _gap_columns([row.text for row in rows])


def _squeeze(text: str, empty: list[int]) -> str:
    if not empty:
        return text
    edges = [-1, *empty, len(text)]
    return "".join(text[a + 1 : b] for a, b in zip(edges, edges[1:]))


def _merge_pair(
    a: Block, b: Block, options: MergeOptions
) -> tuple[Block, list[int], tuple[int, int]] | None:
    if not _joinable(a.reference, b.reference, options.max_distance):
        return None
    pairs = _pair_rows(a, b, options.max_distance)
    if 2 * len(pairs) / (len(a.rows) + len(b.rows)) < options.species_consensus:
        return None
    if len(pairs) < options.min_seqs:
        return None
    empty_a = _empty_columns([left for left, _ in pairs])
    empty_b = _empty_columns([right for _, right in pairs])
    left_cols = a.columns - len(empty_a)
    right_cols = b.columns - len(empty_b)
    bridge = max(_distance(left, right) for left, right in pairs)
    if left_cols + bridge + right_cols > options.max_length:
        return None
    rows = []
    for left, right in pairs:
        gap = _distance(left, right)
        rows.append(
            replace(
                left,
                size=left.size + gap + right.size,
                text=(
                    _squeeze(left.text, empty_a)
                    + "N" * gap
                    + GAP * (bridge - gap)
                    + _squeeze(right.text, empty_b)
                ),
                quality=None,
            )
        )
    return a.derived(rows), empty_a, (left_cols, left_cols + bridge)


def merge_pair(a: Block, b: Block, options: MergeOptions) -> Block | None:
    """Join two consecutive blocks, or return None if they must stay apart.

    Rows that cannot be joined are dropped, so ``species_consensus`` is the
    minimum share of rows of both blocks that must be joined. Unaligned bases
    between the blocks become ``N``, padded with gaps to equal length.
    """
    result = _merge_pair(a, b, options)
    return None if result is None else result[0]


def _aligned_gap_fractions(block: Block, bridges: list[tuple[int, int]]) -> list[float]:
    """Gap fraction of every row, outside of the columns between merged blocks.

    The padding of those columns says nothing about the alignment of a row.
    Columns in which all rows have a gap are not counted either.
    """
    edges = [0, *(edge for bridge in bridges for edge in bridge), block.columns]
    aligned = list(zip(edges[::2], edges[1::2]))
    texts = ["".join(row.text[a:b] for a, b in aligned) for row in block.rows]
    empty = len(_gap_columns(texts))
    columns = len(texts[0]) - empty
    if not columns:
        return [1.0] * len(texts)
    return [(text.count(GAP) - empty) / columns for text in texts]


def _finish(block: Block, bridges: list[tuple[int, int]], options: MergeOptions) -> Block | None:
    """Drop gappy rows and gap-only columns before a block is written.

    ``bridges`` are the column ranges of unaligned bases between merged blocks.
    """
    fractions = _aligned_gap_fractions(block, bridges)
    rows = [
        row
        for i, (row, fraction) in enumerate(zip(block.rows, fractions))
        if (i == 0 and options.keep_reference) or (row.size and fraction <= options.max_gaps)
    ]
    if len(rows) < options.min_seqs or not rows:
        return None
    if len(rows) < len(block.rows):
        block = block.derived(rows)
    block = block.without_gap_columns()
    return block if block.columns else None


def merge_blocks(
    blocks: Iterable[Block], options: MergeOptions, stats: Counter | None = None
) -> Iterator[Block]:
    """Merge runs of consecutive blocks.

    ``stats["rows_lost"]`` counts the rows that could not be joined in merges.
    """
    stats = Counter() if stats is None else stats
    bridges: list[tuple[int, int]] = []

    def finish(block: Block) -> Iterator[Block]:
        done = _finish(block, bridges, options)
        if done is None:
            stats["dropped"] += 1
        else:
            stats["written"] += 1
            yield done

    current: Block | None = None
    for block in blocks:
        stats["read"] += 1
        if current is None:
            current = block
            continue
        result = _merge_pair(current, block, options)
        if result is None:
            yield from finish(current)
            current, bridges = block, []
        else:
            merged, empty_a, new_bridge = result
            stats["merges"] += 1
            stats["rows_lost"] += len(current.rows) + len(block.rows) - 2 * len(merged.rows)
            if empty_a:
                bridges = [
                    (lo - bisect_left(empty_a, lo), hi - bisect_left(empty_a, hi))
                    for lo, hi in bridges
                ]
            bridges.append(new_bridge)
            current = merged
    if current is not None:
        yield from finish(current)
