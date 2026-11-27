from std.testing import assert_equal, assert_true, TestSuite
from std.ffi import external_call

from sporos.fasta import FastaRecords, parse_sequences, read_fasta, read_file
from sporos.output import OutputBuffer
from sporos.stream import RAPIDGZIP_LIBRARY, ByteStream, load_rapidgzip


def _is(records: FastaRecords, i: Int, expected: StringSlice) -> Bool:
    """Whether record i's sequence is `expected` (compared byte by byte: building a
    String from the span here trips a compiler bug in TestSuite files)."""
    var seq = records.seq(i)
    var want = expected.as_bytes()
    if len(seq) != len(want):
        return False
    for j in range(len(seq)):
        if seq[j] != want[j]:
            return False
    return True


def test_fasta_multiline_crlf_blank_lines() raises:
    var text = String(">a desc\r\nACGT\r\nTT\r\n\r\n>b\nGG\nCC\n>c\n")
    var r = parse_sequences(text.as_bytes())
    assert_equal(len(r), 3)
    assert_true(r.names[0] == "a")
    assert_true(_is(r, 0, "ACGTTT"))
    assert_true(_is(r, 1, "GGCC"))
    assert_true(r.names[2] == "c")
    assert_true(_is(r, 2, ""))


def test_fastq() raises:
    var text = String("@r1 x\nACGTN\n+\nIIIII\n@r2\r\nGG\r\n+r2\r\n##\r\n")
    var r = parse_sequences(text.as_bytes())
    assert_equal(len(r), 2)
    assert_true(r.names[0] == "r1")
    assert_true(_is(r, 0, "ACGTN"))
    assert_true(r.names[1] == "r2")
    assert_true(_is(r, 1, "GG"))


def test_gzip_round_trip() raises:
    var path = String("build/test_io_reads.fq")
    with open(path, "w") as f:
        f.write("@q\nACGTACGT\n+\nIIIIIIII\n")
    var command = List[UInt8]((String("gzip -kf ") + path).as_bytes())
    command.append(0)
    assert_equal(external_call["system", Int32](command.unsafe_ptr()), 0)
    var plain = read_fasta(path)
    var packed = read_fasta(path + ".gz")
    assert_equal(len(packed), 1)
    assert_true(_is(packed, 0, "ACGTACGT") and _is(plain, 0, "ACGTACGT"))


def _system(command: String) -> Int32:
    var bytes = List[UInt8](command.as_bytes())
    bytes.append(0)
    return external_call["system", Int32](bytes.unsafe_ptr())


def test_fastq_header_at_end() raises:
    var r = parse_sequences(String("@r1\nACGT\n+\nIIII\n@r2").as_bytes())
    assert_equal(len(r), 2)
    assert_true(_is(r, 0, "ACGT") and _is(r, 1, ""))
    assert_true(r.names[1] == "r2")
    assert_equal(len(parse_sequences(String("@r").as_bytes())), 1)
    assert_equal(len(parse_sequences(String("@r\nACG\n+\nIII").as_bytes())), 1)


def test_fastq_malformed_records_raise() raises:
    # No '+' line, a last record cut short, a quality line shorter or longer than its sequence.
    for text in [
        "@r1\nACGT\nGGGG\nIIII\n",
        "@r1\nACGT\n+\nIIII\n@r2\nGG",
        "@r1\nACGT\n+\nIIII\n@r2\nGG\n+\n",
        "@r1\nACGT\n+\nII\n",
        "@r1\r\nACGT\r\n+\r\nIIIII\r\n",
    ]:
        var raised = False
        try:
            _ = parse_sequences(text.as_bytes())
        except:
            raised = True
        assert_true(raised)


def test_pipe_input() raises:
    # A FIFO reports size 0: reading must still run to end of file.
    var fifo = String("build/test_io_fifo")
    assert_equal(_system("rm -f " + fifo + " && mkfifo " + fifo), 0)
    assert_equal(_system("(printf '>a\\nACGTACGT\\n>b\\nGG\\n' > " + fifo + " &)"), 0)
    var r = read_fasta(fifo)
    assert_equal(len(r), 2)
    assert_true(_is(r, 0, "ACGTACGT") and _is(r, 1, "GG"))


def test_bgzf_then_gzip_members() raises:
    if _system("command -v bgzip > /dev/null") != 0:
        return  # needs htslib's bgzip
    assert_equal(_system("printf '>a\\nACGT\\n' > build/test_io_a.fa && printf '>b\\nGGCC\\n' > build/test_io_b.fa"), 0)
    assert_equal(_system("(bgzip -c build/test_io_a.fa; gzip -c build/test_io_b.fa) > build/test_io_mixed.fa.gz"), 0)
    assert_equal(_system("(gzip -c build/test_io_a.fa; bgzip -c build/test_io_b.fa) > build/test_io_mixed2.fa.gz"), 0)
    for path in ["build/test_io_mixed.fa.gz", "build/test_io_mixed2.fa.gz"]:
        var r = read_fasta(path)
        assert_equal(len(r), 2)
        assert_true(_is(r, 0, "ACGT") and _is(r, 1, "GGCC"))


def test_parallel_parse_matches_serial() raises:
    # Over 16 MB, so read_fasta parses (and reads) on several threads.
    var path = String("build/test_io_big.fa")
    with open(path, "w") as f:
        var line = String("ACGTNacgtRYACGTACGTTTGACCAGTAGGCATACGATCGATCCGATAGCTAGCTTAGCAGT")
        for r in range(400):
            f.write(">seq", r, " description ", r * 7, "\n" if r % 3 != 0 else "\r\n")
            if r % 50 == 7:
                continue  # an empty record
            for i in range(800 + (r * 37) % 500):
                f.write(line, "\r\n" if (r + i) % 5 == 0 else "\n")
                if i % 97 == 0:
                    f.write("\n")  # a blank line
    var serial = read_fasta(path, 1)
    var parallel = read_fasta(path, 4)
    assert_true(len(serial.data) > 1 << 24)
    assert_equal(len(parallel), len(serial))
    assert_equal(len(parallel.data), len(serial.data))
    for r in range(len(serial)):
        assert_true(parallel.names[r] == serial.names[r])
        assert_equal(parallel.starts[r], serial.starts[r])
        assert_equal(parallel.lengths[r], serial.lengths[r])
    for i in range(len(serial.data)):
        if parallel.data[i] != serial.data[i]:
            raise Error(String(t"byte {i} differs"))


def _streamed(path: String, chunk: Int, whole_limit: Int, rapidgzip: Bool) raises -> Tuple[List[UInt8], Int]:
    """Every chunk of `path` streamed, joined, and how many chunks there were."""
    var stream = ByteStream(path, 2, chunk, whole_limit, rapidgzip)
    var out = List[UInt8]()
    var chunks = 0
    while stream.next(out):
        chunks += 1
    return (out^, chunks)


def test_rapidgzip_found_when_built() raises:
    """Where `pixi run build-rapidgzip` has run, the library loads (so the stream test covers it)."""
    var built = _system("test -f build/" + String(RAPIDGZIP_LIBRARY)) == 0
    if built:
        assert_true(Bool(load_rapidgzip()))


def test_byte_stream_matches_read_file() raises:
    """Plain, gzip (inflated whole, and streamed through zlib and, where libsporos_rapidgzip is found, rapidgzip),
    BGZF, and BGZF followed by a plain gzip member: the chunks join to exactly what `read_file` reads, at chunk
    sizes that split blocks and lines."""
    var base = String("build/test_io_stream.fq")
    with open(base, "w") as f:
        for r in range(3000):
            f.write("@read", r, " some description\n")
            var length = 100 + (r * 131) % 700
            var seq = String()
            for i in range(length):
                seq += "ACGTN"[byte=(r * 7 + i * i) % 5 if i % 9 != 0 else 0]
            f.write(seq, "\n+\n")
            var qual = String()
            for _ in range(length):
                qual += "I"
            f.write(qual, "\n")
    assert_equal(_system("gzip -kfc " + base + " > " + base + ".gz"), 0)
    var paths: List[String] = [base, base + ".gz"]
    if _system("command -v bgzip > /dev/null") == 0:
        assert_equal(_system("bgzip -c " + base + " > " + base + ".bgz"), 0)
        assert_equal(_system("(bgzip -c " + base + "; gzip -c " + base + ") > " + base + ".mixed.gz"), 0)
        paths.append(base + ".bgz")
        paths.append(base + ".mixed.gz")
    for path in paths:
        var expected = read_file(path, 2)
        assert_true(len(expected) > 1000000)
        for chunk in [4096, 100000, 1 << 26]:
            for whole_limit in [0, 1 << 30]:
                for rapidgzip in [False, True]:
                    if rapidgzip and (whole_limit != 0 or not load_rapidgzip()):
                        continue
                    var got = _streamed(path, chunk, whole_limit, rapidgzip)
                    assert_equal(len(got[0]), len(expected))
                    for i in range(len(expected)):
                        if got[0][i] != expected[i]:
                            assert_equal(i, -1)
                    if chunk == 4096 and whole_limit == 0:
                        assert_true(got[1] > 10)


def _stream_raises(path: String, whole_limit: Int) -> Bool:
    try:
        _ = _streamed(path, 4096, whole_limit, False)
    except:
        return True
    return False


def test_byte_stream_rejects_damaged_files() raises:
    """A gzip file cut short raises through zlib (it used to end early, silently), a BGZF block whose size field
    is too small raises instead of reading before the buffer, and an empty file streams no chunk."""
    var base = String("build/test_io_damaged.fq")
    with open(base, "w") as f:
        for r in range(20000):
            f.write("@r", r, "\nACGTACGTTGCAAGCT", r, "\n+\nIIIIIIIIIIIIIIIIIIII\n")
    assert_equal(_system("gzip -c " + base + " | head -c 60000 > " + base + ".cut.gz"), 0)
    assert_true(_stream_raises(base + ".cut.gz", 0))
    assert_true(_stream_raises(base + ".cut.gz", 1 << 30))
    if _system("command -v bgzip > /dev/null") == 0:
        # BSIZE is bytes 16-17 of a BGZF block: set the first block's to 0.
        assert_equal(
            _system(
                "bgzip -c "
                + base
                + " | python3 -c 'import sys;d=bytearray(sys.stdin.buffer.read());"
                + "d[16]=d[17]=0;sys.stdout.buffer.write(d)' > "
                + base
                + ".bs0.gz"
            ),
            0,
        )
        assert_true(_stream_raises(base + ".bs0.gz", 0))
    assert_equal(_system(": > " + base + ".empty"), 0)
    for whole_limit in [0, 1 << 30]:
        assert_equal(_streamed(base + ".empty", 4096, whole_limit, False)[1], 0)


def test_write_int_extremes() raises:
    # Int.MIN used to loop forever (its negation overflows); padding on both sides.
    var out = OutputBuffer(-1)
    out.write_int(Int.MIN)
    out.write_byte(ord(" "))
    out.write_int(Int.MAX)
    out.write_byte(ord(" "))
    out.write_int(-7, 4)
    out.write_int(-12, 5, left=True)
    out.write_int(0)
    var want = "-9223372036854775808 9223372036854775807   -7-12  0".as_bytes()
    var got = out.take()
    assert_equal(len(got), len(want))
    for i in range(len(want)):
        assert_equal(got[i], want[i])


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
