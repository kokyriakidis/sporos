"""The `sporos.yak` kernels against oracles: yak's hash against values its C code computes, compressed k-mers and their counts
against brute force, the minimizer sketch against digests of hifiasm's own sketch (the hifiasmCandidates fork's
`hifiasm_sketch_minimizers`, unfiltered) on generated sequences, the position table against a brute-force map.
hifiasm's filtered sketch with its re-seeding is held to the C code on real reads by hifiasmCandidatesMojo."""

from std.testing import assert_equal, assert_true, TestSuite

from sporos.packed import PackedReads
from sporos.yak import (
    BloomFilters,
    FilterTable,
    KmerCounts,
    PositionTable,
    Sketch,
    SketchScratch,
    analyze_count,
    hpc_kmer_hashes,
    nt4,
    position_pos,
    position_rid,
    sketch_all,
    sketch_read,
    yak_hash64_64,
    yak_hash64_64_lanes,
)
from sporos.yak.hash import HASH_LANES, hpc_run_starts
from reference import naive_hpc_kmer_planes, yak_test_sequence


def _records(seqs: List[List[UInt8]]) -> PackedReads:
    var records = PackedReads()
    for i in range(len(seqs)):
        records.append(String(t"r{i}"), Span(seqs[i]))
    return records^


def _naive_hashes(seq: List[UInt8], k: Int) -> List[UInt64]:
    var out = List[UInt64]()
    for p in naive_hpc_kmer_planes(seq, k):
        if p[1] < p[3]:
            out.append(yak_hash64_64(p[0]) + yak_hash64_64(p[1]))
        else:
            out.append(yak_hash64_64(p[2]) + yak_hash64_64(p[3]))
    return out^


def test_yak_hash_matches_c() raises:
    assert_equal(yak_hash64_64(0), UInt64(8633297058295171728))
    assert_equal(yak_hash64_64(1), UInt64(6614235796240398542))
    assert_equal(yak_hash64_64(123456789), UInt64(16581954974024456952))
    assert_equal(yak_hash64_64(UInt64.MAX), UInt64(2272383144869939092))
    var samples: List[UInt64] = [0, 1, 123456789, UInt64.MAX, 5, 6, 7, 8]
    var keys = SIMD[DType.uint64, HASH_LANES]()
    for i in range(HASH_LANES):
        keys[i] = samples[i % len(samples)]
    var lanes = yak_hash64_64_lanes(keys)
    for i in range(HASH_LANES):
        assert_equal(lanes[i], yak_hash64_64(keys[i]))


def test_nt4() raises:
    var expected: List[UInt8] = [0, 0, 1, 1, 2, 2, 3, 3, 3, 3, 4, 4, 4]
    var letters = "AaCcGgTtUuNn-"
    for i in range(len(expected)):
        assert_equal(nt4(letters.as_bytes()[i]), expected[i])
    for c in range(256):
        var code = nt4(UInt8(c))
        assert_true(code <= 4)


def test_hpc_run_starts() raises:
    """The vector run finder against a scalar model, on bytes of every kind (lowercase, U, N, junk) in runs, at
    lengths on both sides of the vector width."""
    var alphabet = "ACGTacgtUuNn-*R".as_bytes()
    var codes = List[UInt8]()
    var starts = List[UInt32]()
    var state: UInt64 = 7
    for n in range(0, 200):
        var seq = List[UInt8](capacity=n)
        while len(seq) < n:
            state = state * 6364136223846793005 + 1442695040888963407
            var c = alphabet[Int((state >> 33) % UInt64(len(alphabet)))]
            var run = 1 + Int((state >> 20) % 6)
            for _ in range(run):
                if len(seq) < n:
                    seq.append(c)
        for hpc in range(2):
            var is_hpc = hpc == 1
            var runs = hpc_run_starts(Span(seq), codes, starts, is_hpc)
            var expected = List[Int]()
            for i in range(n):
                var c = nt4(seq[i])
                if not is_hpc or i == 0 or c == 4 or c != nt4(seq[i - 1]):
                    expected.append(i)
            assert_equal(runs, len(expected))
            for r in range(runs):
                assert_equal(Int(starts[r]), expected[r])
                assert_equal(codes[1 + Int(starts[r])], nt4(seq[expected[r]]))
            assert_equal(Int(starts[runs]), n)


def test_hpc_kmer_hashes_against_brute_force() raises:
    var ks: List[Int] = [15, 21, 31, 51]
    for index in range(4):
        var seq = yak_test_sequence(3000 + 700 * index, 11 + index)
        var k = ks[index]
        var got = List[UInt64]()
        hpc_kmer_hashes(Span(seq), k, got)
        var expected = _naive_hashes(seq, k)
        assert_equal(len(got), len(expected))
        for i in range(len(got)):
            assert_equal(got[i], expected[i])


def test_counts_against_brute_force() raises:
    var base = yak_test_sequence(3000, 21)
    var seqs = List[List[UInt8]]()
    for _ in range(3):
        seqs.append(base.copy())
    seqs.append(yak_test_sequence(2000, 22))
    var records = _records(seqs)
    var expected = Dict[UInt64, Int]()
    for s in seqs:
        for h in _naive_hashes(s, 21):
            expected[h] = expected.get(h, 0) + 1
    # Exact (two blocks), then through Bloom filters: these count from the second sighting, so a k-mer seen once
    # is absent and the rest count the same (the filters are large enough for no false positive here).
    var exact = KmerCounts(records, 21, 3, 6000, 0)
    var bloomed = KmerCounts(records, 21, 3, 6000, 26)
    assert_equal(exact.distinct(), len(expected))
    var repeated = 0
    for entry in expected.items():
        assert_equal(exact.count(entry.key), entry.value)
        assert_equal(bloomed.count(entry.key), entry.value if entry.value >= 2 else 0)
        if entry.value >= 2:
            repeated += 1
    assert_equal(bloomed.distinct(), repeated)
    # Shifts too small for a Bloom filter (hifiasm's -f 13 to 20) count exactly, as yak_bf_init makes none.
    for bf_shift in [13, 16, 20]:
        var small = KmerCounts(records, 21, 3, 6000, bf_shift)
        assert_equal(small.distinct(), exact.distinct())
        for entry in expected.items():
            assert_equal(small.count(entry.key), entry.value)
    var hist = exact.histogram()
    var threes = 0
    for entry in expected.items():
        if entry.value == 3:
            threes += 1
    assert_equal(hist[3], threes)


def test_bloom_insert() raises:
    var bf = BloomFilters(2, 16)
    assert_equal(bf.insert(0, 12345), 0)
    assert_equal(bf.insert(0, 12345), 4)
    assert_equal(bf.insert(1, 12345), 0)


def test_analyze_count_peaks() raises:
    var cnt = List[Int](length=4096, fill=0)
    cnt[1] = 100000
    cnt[2] = 20000
    cnt[3] = 3000
    cnt[4] = 600
    for i in range(5, 200):
        cnt[i] = 100
    cnt[14] = 2500
    cnt[15] = 3000
    cnt[16] = 2600
    cnt[29] = 8000
    cnt[30] = 9000
    cnt[31] = 8500
    var peaks = analyze_count(cnt, 5)
    assert_equal(peaks.hom, 30)
    assert_equal(peaks.het, 15)
    var flat = List[Int](length=4096, fill=0)
    flat[1] = 10
    assert_equal(analyze_count(flat, 5).hom, -1)


def test_filter_table() raises:
    var base = yak_test_sequence(500, 31)
    var seqs = List[List[UInt8]]()
    for _ in range(7):
        seqs.append(base.copy())
    seqs.append(yak_test_sequence(400, 32))
    var counts = KmerCounts(_records(seqs), 15, 2, 100000, 0)
    var hashes = _naive_hashes(base, 15)
    assert_equal(FilterTable(counts, 5).count(hashes[0]), 7)
    assert_equal(FilterTable(counts, 5).count(_naive_hashes(seqs[7], 15)[0]), 0)
    assert_equal(FilterTable(counts, 5, 6).count(hashes[0]), 2147483647)
    assert_equal(FilterTable().count(hashes[0]), 0)


def _digest(sketch: Sketch) -> Tuple[Int, UInt64]:
    """As the C program digests `hifiasm_sketch_minimizers`: START positions, sorted and deduplicated, each
    `(start, span, rev, hash)` folded into FNV-1a."""
    var keyed = List[Tuple[Int, Int]]()
    for i in range(len(sketch.mz)):
        keyed.append((sketch.mz[i].start(), i))

    def less(a: Tuple[Int, Int], b: Tuple[Int, Int]) -> Bool:
        return a[0] < b[0] or (a[0] == b[0] and a[1] < b[1])

    sort(Span(keyed), less)
    var h: UInt64 = 1469598103934665603
    var count = 0
    var last = -1
    for entry in keyed:
        if entry[0] == last:
            continue
        last = entry[0]
        var m = sketch.mz[entry[1]]
        var values = [UInt64(entry[0]), UInt64(m.span), UInt64(m.rev), m.x]
        for v in values:
            h ^= v
            h *= 1099511628211
        count += 1
    return (count, h)


def test_sketch_matches_hifiasm() raises:
    # (length, seed, k, w, hpc, count, digest), from hifiasm's `hifiasm_sketch_minimizers` on the same sequences.
    var cases: List[Tuple[Int, Int, Int, Int, Bool, Int, UInt64]] = [
        (5000, 1, 15, 10, True, 543, UInt64(8472492873556547778)),
        (20000, 2, 51, 51, True, 359, UInt64(10156247427611996938)),
        (20000, 3, 31, 19, False, 1843, UInt64(6277190111758445410)),
        (3000, 4, 63, 5, True, 524, UInt64(9299979190830843069)),
        (12000, 5, 21, 11, True, 1211, UInt64(9410452428482244271)),
    ]
    var none = FilterTable()
    for c in cases:
        var seq = yak_test_sequence(c[0], c[1])
        var out = Sketch()
        sketch_read(Span(seq), c[3], c[2], c[4], none, 0, 1000, out)
        var d = _digest(out)
        assert_equal(d[0], c[5])
        assert_equal(d[1], c[6])
        # The same read packed two bits per base and decoded straight to codes.
        var packed = PackedReads()
        packed.append("r", Span(seq))
        var scratch = SketchScratch()
        sketch_read(packed, 0, c[3], c[2], c[4], none, 0, 1000, out, scratch)
        var p = _digest(out)
        assert_equal(p[0], c[5])
        assert_equal(p[1], c[6])


def test_packed_reads_round_trip() raises:
    """Every byte value, in runs, at lengths around the word size: decoding gives `nt4`'s code of each letter."""
    var reads = PackedReads()
    var seqs = List[List[UInt8]]()
    var state: UInt64 = 3
    for n in range(0, 140):
        var seq = List[UInt8](capacity=n)
        while len(seq) < n:
            state = state * 6364136223846793005 + 1442695040888963407
            var c = UInt8((state >> 33) & 255)
            if (state >> 20) & 3 != 0:
                c = "ACGTacgtNU".as_bytes()[Int((state >> 41) % 10)]
            for _ in range(1 + Int((state >> 50) % 4)):
                if len(seq) < n:
                    seq.append(c)
        reads.append(String(t"r{n}"), Span(seq))
        seqs.append(seq^)
    var buf = List[UInt8](length=256, fill=0)
    for r in range(len(reads)):
        assert_equal(reads.lengths[r], len(seqs[r]))
        reads.decode(r, buf.unsafe_ptr())
        for i in range(len(seqs[r])):
            assert_equal(buf[i], nt4(seqs[r][i]))


def test_packed_reads_extend() raises:
    """Two stores appended one after the other decode as one store built in one go."""
    var one = PackedReads()
    var first = PackedReads()
    var second = PackedReads()
    for r in range(20):
        var seq = yak_test_sequence(50 + 37 * r, 70 + r)
        one.append(String(t"r{r}"), Span(seq))
        if r < 7:
            first.append(String(t"r{r}"), Span(seq))
        else:
            second.append(String(t"r{r}"), Span(seq))
    first.extend(second^)
    assert_equal(len(first), len(one))
    var a = List[UInt8](length=1024, fill=0)
    var b = List[UInt8](length=1024, fill=0)
    for r in range(len(one)):
        assert_true(first.names[r] == one.names[r])
        assert_equal(first.lengths[r], one.lengths[r])
        one.decode(r, a.unsafe_ptr())
        first.decode(r, b.unsafe_ptr())
        for i in range(one.lengths[r]):
            assert_equal(a[i], b[i])


def test_packed_reads_decode_range() raises:
    """Every range of a few reads decodes as the same slice of the whole read."""
    var reads = PackedReads()
    for r in range(4):
        var seq = yak_test_sequence(70 + 61 * r, 90 + r)
        reads.append(String(t"r{r}"), Span(seq))
    var whole = List[UInt8](length=512, fill=0)
    var part = List[UInt8](length=512, fill=0)
    for r in range(len(reads)):
        reads.decode(r, whole.unsafe_ptr())
        var n = reads.lengths[r]
        for start in range(n):
            for length in range(0, min(n - start, 80) + 1, 7):
                reads.decode_range(r, start, length, part.unsafe_ptr())
                for i in range(length):
                    assert_equal(part[i], whole[start + i])


def _table_reads() -> PackedReads:
    var seqs = List[List[UInt8]]()
    var shared = yak_test_sequence(4000, 41)
    for r in range(6):
        var s = shared.copy()
        s.extend(Span(yak_test_sequence(1000, 50 + r)))
        seqs.append(s^)
    return _records(seqs)


def test_position_table_against_brute_force() raises:
    """The two-pass table against the stored sketches: every hash seen 2 to 4094 times, its occurrences in read
    order; and batches of a few reads give the same table as one batch."""
    var reads = _table_reads()
    var sketches = sketch_all(reads, FilterTable(), 11, 15, 2, 0, 1000)
    var table = PositionTable(reads, FilterTable(), 11, 15, 2, 0, 1000)
    var batched = PositionTable(reads, FilterTable(), 11, 15, 3, 0, 1000, batch=9000)
    var occurrences = Dict[UInt64, List[Tuple[Int, Int]]]()
    var collected = 0
    for r in range(len(sketches)):
        collected += len(sketches[r].mz)
        for m in sketches[r].mz:
            if m.x not in occurrences:
                occurrences[m.x] = List[Tuple[Int, Int]]()
            occurrences[m.x].append((Int(m.rid), Int(m.pos)))
    var kept = 0
    var positions = 0
    for entry in occurrences.items():
        var found = table.get(entry.key)
        var again = batched.get(entry.key)
        assert_equal(again[1], found[1])
        var n = len(entry.value)
        if n < 2 or n > 4094:
            assert_equal(found[1], 0)
            continue
        kept += 1
        positions += n
        assert_equal(found[1], n)
        for i in range(n):
            var p = table.position(entry.key, found[0] + i)
            assert_equal(position_rid(p), entry.value[i][0])
            assert_equal(position_pos(p), entry.value[i][1])
            assert_equal(batched.position(entry.key, again[0] + i), p)
    assert_true(kept > 100)
    assert_equal(table.collected, collected)
    assert_equal(table.distinct, kept)
    assert_equal(table.indexed, positions)
    assert_equal(batched.indexed, positions)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
