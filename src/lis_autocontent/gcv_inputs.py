"""Write the redis_loader inputs the Data Store doesn't publish.

Runs inside the redis_loader container, on the standard library alone:

    gcv_inputs.py chromosomes <genome .fai> <out.gff3> [--rename OLD NEW]
    gcv_inputs.py genes <gene_models_main.gff3.gz> [<more.gff3.gz>...] <out.gff3>
        [--families <family .gfa.tsv.gz> <out.tsv>] [--rename OLD NEW]

Sources are local paths or URLs, gunzipped when their names end in .gz. genes merges
its sources in order, keeping the first gene of each ID. --families also copies a family
file with each mRNA in its first column replaced by the mRNA's gene: redis_loader matches
that column to gene IDs, and some family files list mRNAs. --rename replaces the first
``.OLD.`` in every sequence name, so that two annotations of one assembly load onto
distinct chromosomes.
"""

import argparse
import gzip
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


@contextmanager
def open_text(source):
    """A local path or URL as lines of text."""
    if urllib.parse.urlparse(source).scheme:
        request = urllib.request.Request(source, headers={"User-Agent": USER_AGENT})
        handle = urllib.request.urlopen(request)  # pylint: disable=consider-using-with
    else:
        handle = open(source, "rb")  # pylint: disable=consider-using-with
    with handle:
        raw = gzip.GzipFile(fileobj=handle) if source.endswith(".gz") else handle
        yield io.TextIOWrapper(raw, encoding="utf-8")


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


def gene_rows(lines, rename=None, seen=None, transcripts=None):
    """The GFF3's gene lines, up to any ##FASTA, with their sequences renamed.

    A gene whose ID is in ``seen`` is skipped, and each kept ID is added to it, so
    files merged through one set yield each gene once. Each mRNA's gene is recorded in
    ``transcripts``, by the mRNA's ID.
    """
    rename_seqid = renamer(rename)
    seen = set() if seen is None else seen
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
        found = ID_ATTRIBUTE.search(fields[8])
        if found:
            if found.group("id") in seen:
                continue
            seen.add(found.group("id"))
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


def read_rows(kind, sources, rename, transcripts=None):
    """The GFF3 text for ``kind``; ValueError names the source it failed on."""
    rows, seen = [GFF3_HEADER], set()
    for source in sources:
        try:
            with open_text(source) as lines:
                if kind == "chromosomes":
                    rows.extend(chromosome_rows(lines, rename))
                else:
                    rows.extend(gene_rows(lines, rename, seen, transcripts))
        except ValueError as err:
            raise ValueError(f"{source}: {err}") from err
    return "".join(rows)


def read_families(source, transcripts):
    """The family file's text keyed by gene; ValueError names the source."""
    try:
        with open_text(source) as lines:
            return "".join(family_rows(lines, transcripts))
    except ValueError as err:
        raise ValueError(f"{source}: {err}") from err


def main(argv=None):
    """Command-line entry; exits non-zero, writing nothing, on a sequence it can't rename."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("kind", choices=("chromosomes", "genes"))
    parser.add_argument("sources", nargs="+", metavar="source")
    parser.add_argument("out")
    parser.add_argument("--families", nargs=2, metavar=("SOURCE", "OUT"))
    parser.add_argument("--rename", nargs=2, metavar=("OLD", "NEW"))
    args = parser.parse_args(argv)
    if args.kind == "chromosomes" and len(args.sources) != 1:
        parser.error("chromosomes reads one .fai")
    if args.kind == "chromosomes" and args.families:
        parser.error("--families goes with genes")
    transcripts = {}
    try:
        texts = {args.out: read_rows(args.kind, args.sources, args.rename, transcripts)}
        if args.families:
            source, out = args.families
            texts[out] = read_families(source, transcripts)
    except ValueError as err:
        sys.exit(str(err))
    for out, text in texts.items():
        with open(out, "w", encoding="utf-8") as handle:
            handle.write(text)


if __name__ == "__main__":
    main()
