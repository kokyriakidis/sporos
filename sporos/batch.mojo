"""Seeds of many short sequences (reads), one read per SIMD lane.

Splitting a short read across lanes wastes most of each lane on warm-up
(k + w - 2 bases), so batches give every lane its own read instead: groups of
`LANES` reads are copied into one `N`-padded scratch buffer (reused across
groups) and scanned together. Results are flat, with per-read offsets.
"""

from std.os import abort

from std.memory import unsafe_memcpy

from sporos.minimizers import minimizer_positions
from sporos.syncmers import open_offset_mask, syncmer_mode, syncmer_params, syncmer_positions
from sporos.parallel import ParallelTask, parallel_for
from sporos.window import (
    LANES,
    MINIMIZERS,
    PADDING,
    ScanParams,
    scan_reads,
)

comptime _GROUPS_PER_TASK = 64
"""At most this many lane groups of reads per task."""
comptime _TASK_BASES = 1 << 18
"""Fewest bases per task, unless the reads run out."""
comptime _LONG = 1 << 13
"""Reads at least this long are scanned alone, split across all lanes."""
comptime _SCALAR_GROUP = LANES // 4
"""Groups of at most this many reads are scanned one read at a time."""


struct SeedBatch(Movable, Sized):
    """Seed positions of a batch of reads: read `i`'s are
    `positions[offsets[i] : offsets[i + 1]]`, relative to the read."""

    var positions: List[UInt32]
    var offsets: List[Int]

    def __init__(out self, var positions: List[UInt32], var offsets: List[Int]):
        self.positions = positions^
        self.offsets = offsets^

    def __len__(self) -> Int:
        return len(self.offsets) - 1

    def seeds(ref self, i: Int) -> Span[UInt32, origin_of(self.positions)]:
        return Span(self.positions)[self.offsets[i] : self.offsets[i + 1]]


@fieldwise_init
struct _Config(ImplicitlyCopyable, TrivialRegisterPassable):
    var mode: Int
    var canonical: Bool
    var params: ScanParams


def _windows(cfg: _Config, length: Int) -> Int:
    """Lane windows of a read (minimizer reads with fewer than w k-mers have
    one partial window, handled outside the lanes: -1)."""
    var kmers = length - cfg.params.k + 1 if cfg.mode == MINIMIZERS else length - (cfg.params.span) + 1
    if kmers <= 0:
        return 0
    if cfg.mode == MINIMIZERS:
        return kmers - cfg.params.w + 1 if kmers >= cfg.params.w else -1
    return kmers


struct _BatchTask[mut: Bool, //, origin: Origin[mut=mut]](ParallelTask):
    """Scans the reads `bounds[t] ..< bounds[t + 1]` into `results[t]`."""

    var reads: ImmPointer[Span[UInt8, Self.origin], ImmUntrackedOrigin]
    var bounds: List[Int]
    var cfg: _Config
    var results: MutPointer[List[UInt32], MutUntrackedOrigin]
    var counts: MutPointer[Int, MutUntrackedOrigin]

    def __init__(
        out self,
        reads: ImmPointer[Span[UInt8, Self.origin], ImmUntrackedOrigin],
        var bounds: List[Int],
        cfg: _Config,
        results: MutPointer[List[UInt32], MutUntrackedOrigin],
        counts: MutPointer[Int, MutUntrackedOrigin],
    ):
        self.reads = reads
        self.bounds = bounds^
        self.cfg = cfg
        self.results = results
        self.counts = counts

    def run(self, index: Int):
        var first = self.bounds[index]
        var last = self.bounds[index + 1]
        ref out = self.results[unsafe_offset=index]
        var scratch = List[UInt8]()
        var lane_outs = List[List[UInt32]](length=LANES, fill=List[UInt32]())
        var group = List[Int](capacity=LANES)
        for r in range(first, last):
            if len(self.reads[unsafe_offset=r]) >= _LONG:
                # Long reads scan faster split across all lanes.
                self._group(group, scratch, lane_outs, out)
                group.clear()
                var positions = self._single(r)
                out.extend(Span(positions))
                self.counts[unsafe_offset=r] = len(positions)
                continue
            group.append(r)
            if len(group) == LANES:
                self._group(group, scratch, lane_outs, out)
                group.clear()
        self._group(group, scratch, lane_outs, out)

    def _single(self, r: Int) -> List[UInt32]:
        var read = self.reads[unsafe_offset=r]
        var params = self.cfg.params
        try:
            if self.cfg.mode == MINIMIZERS:
                return minimizer_positions(read, params.k, params.w, self.cfg.canonical)
            var opened = List[Int]()
            for t in range(64):
                if (params.offsets >> UInt64(t)) & 1 != 0:
                    opened.append(t)
            return syncmer_positions(read, params.span, params.k, self.cfg.canonical, open_offsets=opened)
        except e:
            # Parameters are validated before batches start: never reached.
            abort(String(t"seed batch: {e}"))

    def _group(
        self,
        group: List[Int],
        mut scratch: List[UInt8],
        mut lane_outs: List[List[UInt32]],
        mut out: List[UInt32],
    ):
        """Scans up to `LANES` reads, one per lane, through a padded copy."""
        var n = len(group)
        if n == 0:
            return
        if n <= _SCALAR_GROUP:
            # Too few reads to fill the lanes: each alone, scalar, is faster.
            for l in range(n):
                var positions = self._single(group[l])
                out.extend(Span(positions))
                self.counts[unsafe_offset=group[l]] = len(positions)
            return
        var max_len = 0
        for l in range(n):
            max_len = max(max_len, len(self.reads[unsafe_offset=group[l]]))
        var stride = max_len + PADDING
        if len(scratch) < LANES * stride:
            scratch.resize(LANES * stride, UInt8(ord("N")))
        var windows = SIMD[DType.uint32, LANES](0)
        var chunk = 0
        for l in range(LANES):
            var dst = scratch.unsafe_ptr().unsafe_offset(l * stride)
            var length = 0
            if l < n:
                var read = self.reads[unsafe_offset=group[l]]
                length = len(read)
                unsafe_memcpy(dest=dst, src=read.unsafe_ptr(), count=length)
                var lw = _windows(self.cfg, length)
                windows[l] = UInt32(max(0, lw))
                chunk = max(chunk, lw)
            # N padding after the read: only up to what the lanes can read.
            for i in range(length, min(stride, length + PADDING + chunk + 16)):
                dst[unsafe_offset=i] = UInt8(ord("N"))
            lane_outs[l].clear()
        if chunk > 0:
            scan_reads(
                self.cfg.mode,
                self.cfg.canonical,
                scratch.unsafe_ptr(),
                stride,
                windows,
                chunk,
                self.cfg.params,
                lane_outs,
            )
        for l in range(n):
            var r = group[l]
            if _windows(self.cfg, len(self.reads[unsafe_offset=r])) < 0:
                # Fewer than w k-mers: one partial window, scalar.
                lane_outs[l] = self._single(r)
            out.extend(Span(lane_outs[l]))
            self.counts[unsafe_offset=r] = len(lane_outs[l])


def _batch[
    mut: Bool, //, origin: Origin[mut=mut]
](reads: List[Span[UInt8, origin]], cfg: _Config, threads: Int) -> SeedBatch:
    # Tasks end at read boundaries, about eight per thread by bases (so long reads spread over the threads too),
    # at most _GROUPS_PER_TASK lane groups each.
    var total = 0
    for r in reads:
        total += len(r)
    var target = max(_TASK_BASES, total // (8 * max(1, threads)))
    var bounds: List[Int] = [0]
    var bases = 0
    for i in range(len(reads)):
        bases += len(reads[i])
        if bases >= target or i + 1 - bounds[len(bounds) - 1] >= _GROUPS_PER_TASK * LANES:
            bounds.append(i + 1)
            bases = 0
    if bounds[len(bounds) - 1] != len(reads) or len(bounds) == 1:
        bounds.append(len(reads))
    var tasks = len(bounds) - 1
    var results = List[List[UInt32]](length=tasks, fill=List[UInt32]())
    var counts = List[Int](length=len(reads), fill=0)
    var task = _BatchTask[origin](
        reads.unsafe_ptr().unsafe_origin_cast[ImmUntrackedOrigin](),
        bounds.copy(),
        cfg,
        results.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
        counts.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
    )
    parallel_for(task, tasks, threads)
    var offsets = List[Int](capacity=len(reads) + 1)
    offsets.append(0)
    for c in counts:
        offsets.append(offsets[len(offsets) - 1] + c)
    var positions = List[UInt32](unsafe_uninit_length=offsets[len(offsets) - 1])
    var copy = _CopyTask(Pointer(to=results), Pointer(to=bounds), Pointer(to=offsets), positions.unsafe_ptr())
    parallel_for(copy, tasks, threads)
    return SeedBatch(positions^, offsets^)


struct _CopyTask[results_origin: ImmOrigin, bounds_origin: ImmOrigin, offsets_origin: ImmOrigin, out_origin: MutOrigin](
    ParallelTask
):
    """Copies task `t`'s positions to where its first read's start."""

    var results: ImmPointer[List[List[UInt32]], Self.results_origin]
    var bounds: ImmPointer[List[Int], Self.bounds_origin]
    var offsets: ImmPointer[List[Int], Self.offsets_origin]
    var out: MutPointer[UInt32, Self.out_origin]

    def __init__(
        out self,
        results: ImmPointer[List[List[UInt32]], Self.results_origin],
        bounds: ImmPointer[List[Int], Self.bounds_origin],
        offsets: ImmPointer[List[Int], Self.offsets_origin],
        out_positions: MutPointer[UInt32, Self.out_origin],
    ):
        self.results = results
        self.bounds = bounds
        self.offsets = offsets
        self.out = out_positions

    def run(self, t: Int):
        ref part = self.results[][t]
        unsafe_memcpy(
            dest=self.out.unsafe_offset(self.offsets[][self.bounds[][t]]), src=part.unsafe_ptr(), count=len(part)
        )


def minimizers_batch[
    mut: Bool, //, origin: Origin[mut=mut]
](reads: List[Span[UInt8, origin]], k: Int, w: Int, canonical: Bool = True, threads: Int = 1) raises -> SeedBatch:
    """The (w, k)-minimizer positions of every read (as `minimizer_positions`)."""
    if k < 1 or k > 64 or w < 1:
        raise Error(t"need 1 <= k <= 64 and w >= 1, got k={k} w={w}")
    return _batch(reads, _Config(MINIMIZERS, canonical, ScanParams(k=k, w=w, span=k, offsets=0)), threads)


def syncmers_batch[
    mut: Bool, //, origin: Origin[mut=mut]
](
    reads: List[Span[UInt8, origin]],
    k: Int,
    s: Int,
    canonical: Bool = True,
    open_offset: Optional[Int] = None,
    threads: Int = 1,
    *,
    open_offsets: List[Int] = List[Int](),
) raises -> SeedBatch:
    """The syncmer positions of every read (as `syncmer_positions`)."""
    if s < 1 or s > k:
        raise Error(t"need 1 <= s <= k, got k={k} s={s}")
    var mask = open_offset_mask(k, s, open_offset, open_offsets)
    return _batch(reads, _Config(syncmer_mode(mask), canonical, syncmer_params(k, s, mask)), threads)
