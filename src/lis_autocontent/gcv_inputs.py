"""Write the redis_loader inputs the Data Store doesn't publish.

Runs inside the redis_loader container, on the standard library alone:

    gcv_inputs.py begin <inputs.expected> <record>
    gcv_inputs.py chromosomes <genome .fai> <out.gff3> [--rename OLD NEW]
        [--record FILE]
    gcv_inputs.py genes <gene_models_main.gff3.gz> <out.gff3>
        [--families <family .gfa.tsv.gz> <out.tsv>] [--rename OLD NEW] [--record FILE]

Sources are local paths or URLs, gunzipped when their names end in .gz. --families also
copies a family file with each mRNA in its first column replaced by the mRNA's gene:
redis_loader matches that column to gene IDs, and some family files list mRNAs. --rename
replaces the first ``.OLD.`` in every sequence name, so that two annotations of one
assembly load onto distinct chromosomes.

A record lists the files a load reads. populate-gcv writes the one it expects as
inputs.expected: header lines describing how the source is built, then
``<md5> <source>`` for each file, ordered by source, the md5 from its CHECKSUM. ``begin``
starts a load's record with that header, and --record adds the md5 of each source read,
as served, so a load of the files the CHECKSUMs describe records exactly what was
expected. A record never fails a load: a file unlike its CHECKSUM is recorded as read.
"""

import argparse
import gzip
import hashlib
import io
import re
import sys
import urllib.parse
import urllib.request
from contextlib import contextmanager

USER_AGENT = "lis-autocontent gcv_inputs"
GFF3_HEADER = "##gff-version 3\n"
# Characters GFF3 reserves in column 9.
ATTRIBUTE_ESCAPES = str.maketrans({c: f"%{ord(c):02X}" for c in "%;=&,\t"})
ID_ATTRIBUTE = re.compile(r"(?:^|;)ID=(?P<id>[^;]*)")
PARENT_ATTRIBUTE = re.compile(r"(?:^|;)Parent=(?P<parent>[^;]*)")
# A record's line for one file; any other line is its header.
RECORD_LINE = re.compile(r"(?P<md5>[0-9a-f]{32}) (?P<source>\S+)")


class Digest(io.RawIOBase):
    """A binary stream that keeps the md5 of every byte read from it."""

    def __init__(self, stream):
        super().__init__()
        self.stream = stream
        self.md5 = hashlib.md5(usedforsecurity=False)

    def readable(self):
        return True

    def readinto(self, buffer):
        data = self.stream.read(len(buffer))
        self.md5.update(data)
        buffer[: len(data)] = data
        return len(data)

    def finish(self):
        """The md5 of the whole stream, reading whatever its reader left."""
        for chunk in iter(lambda: self.stream.read(1 << 20), b""):
            self.md5.update(chunk)
        return self.md5.hexdigest()


@contextmanager
def open_text(source, read=None):
    """A local path or URL as lines of text.

    Once the lines are done with, (md5, source) is appended to ``read``: the md5 of the
    file as served, compressed or not.
    """
    if urllib.parse.urlparse(source).scheme:
        request = urllib.request.Request(source, headers={"User-Agent": USER_AGENT})
        handle = urllib.request.urlopen(request)  # pylint: disable=consider-using-with
    else:
        handle = open(source, "rb")  # pylint: disable=consider-using-with
    with handle:
        digest = Digest(handle)
        buffered = io.BufferedReader(digest)
        raw = gzip.GzipFile(fileobj=buffered) if source.endswith(".gz") else buffered
        yield io.TextIOWrapper(raw, encoding="utf-8")
        if read is not None:
            read.append((digest.finish(), source))


def record_text(header, files):
    """A record: its header lines, then ``<md5> <source>`` per file, by source."""
    lines = list(header) + [
        f"{md5} {source}"
        for md5, source in sorted(set(files), key=lambda f: (f[1], f[0]))
    ]
    return "".join(f"{line}\n" for line in lines)


def parse_record(text):
    """(header lines, {(md5, source)}) from a record's text."""
    header, files = [], set()
    for line in text.splitlines():
        found = RECORD_LINE.fullmatch(line)
        if found:
            files.add((found["md5"], found["source"]))
        else:
            header.append(line)
    return header, files


def begin_record(expected, record):
    """Start ``record`` with the expected record's header; a warning if it can't."""
    try:
        with open(expected, encoding="utf-8") as handle:
            header, _ = parse_record(handle.read())
    except OSError as err:
        print(f"warning: {expected}: {err}; the record has no header", file=sys.stderr)
        header = []
    write_record(record, header, [])


def add_to_record(record, read):
    """Add the (md5, source) pairs in ``read`` to ``record``; a warning if it can't."""
    try:
        with open(record, encoding="utf-8") as handle:
            header, files = parse_record(handle.read())
    except FileNotFoundError:
        header, files = [], set()
    except OSError as err:
        print(f"warning: {record}: {err}; nothing recorded", file=sys.stderr)
        return
    write_record(record, header, files | set(read))


def write_record(record, header, files):
    """Write a record; a warning, never a failure, if it can't be written."""
    try:
        with open(record, "w", encoding="utf-8") as handle:
            handle.write(record_text(header, files))
    except OSError as err:
        print(f"warning: {record}: {err}; nothing recorded", file=sys.stderr)


def renamer(rename):
    """A seqid transform for an (old, new) token pair, or the identity for None."""
    if rename is None:
        return lambda seqid: seqid
    old, new = (f".{token}." for token in rename)

    def rename_seqid(seqid):
        if old not in seqid:
            raise ValueError(f"sequence {seqid} has no {old} to rename")
        return seqid.replace(old, new, 1)

    return rename_seqid


def chromosome_rows(lines, rename=None):
    """GFF3 lines with one chromosome per .fai sequence, from 1 to its length.

    redis_loader stores chromosome and supercontig features alike, so all are chromosomes.
    """
    rename_seqid = renamer(rename)
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 2:
            continue
        seqid = rename_seqid(fields[0])
        name = seqid.translate(ATTRIBUTE_ESCAPES)
        row = [seqid, ".", "chromosome", "1", fields[1], ".", ".", "."]
        yield "\t".join(row + [f"ID={name};Name={name}"]) + "\n"


def transcript_gene(attributes):
    """(mRNA ID, gene ID) from an mRNA's attributes, decoded as redis_loader decodes IDs.

    None unless the mRNA has an ID and a single Parent.
    """
    found, parent = ID_ATTRIBUTE.search(attributes), PARENT_ATTRIBUTE.search(attributes)
    if not found or not parent or "," in parent.group("parent"):
        return None
    return urllib.parse.unquote(found.group("id")), urllib.parse.unquote(
        parent.group("parent")
    )


def gene_rows(lines, rename=None, transcripts=None):
    """The GFF3's gene lines, up to any ##FASTA, with their sequences renamed.

    Each mRNA's gene is recorded in ``transcripts``, by the mRNA's ID.
    """
    rename_seqid = renamer(rename)
    transcripts = {} if transcripts is None else transcripts
    for line in lines:
        if line.startswith("##FASTA"):
            break
        fields = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(fields) != 9:
            continue
        if fields[2] == "mRNA":
            pair = transcript_gene(fields[8])
            if pair:
                transcripts[pair[0]] = pair[1]
            continue
        if fields[2] != "gene":
            continue
        fields[0] = rename_seqid(fields[0])
        yield "\t".join(fields) + "\n"


def family_rows(lines, transcripts):
    """The family file's lines, with each mRNA in their first column replaced by its gene."""
    for line in lines:
        first, tab, rest = line.partition("\t")
        if line.startswith("#") or not tab:
            yield line
        else:
            yield transcripts.get(first, first) + tab + rest


def read_rows(kind, source, rename, transcripts=None, read=None):
    """The GFF3 text for ``kind``; ValueError names the source."""
    rows = [GFF3_HEADER]
    try:
        with open_text(source, read) as lines:
            if kind == "chromosomes":
                rows.extend(chromosome_rows(lines, rename))
            else:
                rows.extend(gene_rows(lines, rename, transcripts))
    except ValueError as err:
        raise ValueError(f"{source}: {err}") from err
    return "".join(rows)


def read_families(source, transcripts, read=None):
    """The family file's text keyed by gene; ValueError names the source."""
    try:
        with open_text(source, read) as lines:
            return "".join(family_rows(lines, transcripts))
    except ValueError as err:
        raise ValueError(f"{source}: {err}") from err


def main(argv=None):
    """Command-line entry; exits non-zero, writing nothing, on a sequence it can't rename."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("kind", choices=("begin", "chromosomes", "genes"))
    parser.add_argument("source")
    parser.add_argument("out")
    parser.add_argument("--families", nargs=2, metavar=("SOURCE", "OUT"))
    parser.add_argument("--rename", nargs=2, metavar=("OLD", "NEW"))
    parser.add_argument("--record", metavar="FILE")
    args = parser.parse_args(argv)
    if args.kind == "begin":
        if args.families or args.rename or args.record:
            parser.error("begin takes no options")
        begin_record(args.source, args.out)
        return
    if args.kind == "chromosomes" and args.families:
        parser.error("--families goes with genes")
    transcripts, read = {}, []
    try:
        texts = {
            args.out: read_rows(args.kind, args.source, args.rename, transcripts, read)
        }
        if args.families:
            source, out = args.families
            texts[out] = read_families(source, transcripts, read)
    except ValueError as err:
        sys.exit(str(err))
    for out, text in texts.items():
        with open(out, "w", encoding="utf-8") as handle:
            handle.write(text)
    if args.record:
        add_to_record(args.record, read)


if __name__ == "__main__":
    main()
